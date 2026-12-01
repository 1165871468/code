#!/usr/bin/env python3
"""由震源、台站的经纬深自动生成穿过模型水平范围的大圆测线。"""
from pathlib import Path

import numpy as np

from read_file import read_inversion_config3d
from spherical_profiles import RADIUS, unit

INPUT = Path("../../Input")
OUTPUT = Path("../../Output/Model/profile2d")
EPS = 1e-12                  # 弧度或单位球向量
COORD_TOL = 1e-10            # 度


def read_locations(path, count):
    rows = np.loadtxt(path, ndmin=2)
    if (rows.shape != (count, 3) or not np.isfinite(rows).all()
            or np.any(abs(rows[:, 1]) >= 90) or np.any(rows[:, 2] < 0)):
        raise ValueError(f"{path}: 需要 {count} 行有效的 lon lat depth 坐标")
    return rows


def build_line(source, receiver, bounds):
    """取包含震源和台站的连续大圆段，端点由经纬度边界确定。"""
    x1, x2, y1, y2 = bounds
    center = (x1 + x2) / 2
    a, b = unit(source[:2]), unit(receiver[:2])
    normal = np.cross(a, b)
    sine = np.linalg.norm(normal)
    angle = np.arctan2(sine, a @ b)
    if sine < EPS:
        if a @ b < 0:
            raise ValueError("震源和台站近对跖，无法唯一确定大圆")
        # 任意重合的水平投影均按正东方位处理，包含同编号组合。
        lon = np.deg2rad(source[0])
        tangent = np.array([-np.sin(lon), np.cos(lon), 0.])
        angle = 0.
    else:
        tangent = np.cross(normal / sine, a)

    def coordinates(t):
        u = np.cos(t)*a + np.sin(t)*tangent
        lon = np.rad2deg(np.arctan2(u[1], u[0]))
        lat = np.rad2deg(np.arctan2(u[2], np.hypot(u[0], u[1])))
        return np.array([center + (lon-center+180) % 360-180, lat])

    def inside(t):
        lon, lat = coordinates(t)
        return (x1-COORD_TOL <= lon <= x2+COORD_TOL
                and y1-COORD_TOL <= lat <= y2+COORD_TOL)

    # 经度边界是过球心的平面，纬度边界是 Z = sin(lat)。
    roots = [-np.pi, np.pi]
    for lon in np.deg2rad([x1, x2]):
        n = np.array([-np.sin(lon), np.cos(lon), 0.])
        p, q = a @ n, tangent @ n
        if np.hypot(p, q) > EPS:
            t = np.arctan2(-p, q)
            roots.extend((t, t + np.pi))
    amplitude = np.hypot(a[2], tangent[2])
    if amplitude > EPS:
        phase = np.arctan2(tangent[2], a[2])
        for z in np.sin(np.deg2rad([y1, y2])):
            if abs(z) <= amplitude + EPS:
                offset = np.arccos(np.clip(z / amplitude, -1, 1))
                roots.extend((phase - offset, phase + offset))

    cuts = np.sort(np.r_[-np.pi, (np.asarray(roots)+np.pi) % (2*np.pi)-np.pi, np.pi])
    cuts = cuts[np.r_[True, np.diff(cuts) > EPS]]
    segments = []
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        if inside((lo+hi)/2):
            if segments and abs(lo-segments[-1][1]) <= EPS:
                segments[-1] = (segments[-1][0], hi)
            else:
                segments.append((lo, hi))
    for lo, hi in segments:
        if lo <= EPS and hi >= angle-EPS and inside(0) and inside(angle):
            if not EPS < hi-lo < np.pi-EPS:
                raise ValueError("无法用唯一短大圆弧表示模型内测线")
            start, end = coordinates(lo), coordinates(hi)
            lower, upper = [x1, y1], [x2, y2]
            start, end = np.clip(start, lower, upper), np.clip(end, lower, upper)
            # 经度从西向东；同经线的非重合组合保持原规则：从北向南。
            if (start[0] > end[0]+COORD_TOL or
                    (abs(start[0]-end[0]) <= COORD_TOL and start[1] < end[1])):
                start, end = end, start
            return start, end, RADIUS*(hi-lo)
    raise ValueError("大圆短弧在模型内没有包含两个点的连续区段")


def main():
    cfg = read_inversion_config3d(INPUT / "parameters_inversion3d.config")
    bounds = cfg.x1, cfg.x2, cfg.y1, cfg.y2
    if not (0 < cfg.x2-cfg.x1 < 180 and -90 < cfg.y1 < cfg.y2 < 90):
        raise ValueError("需要经度跨度小于 180°、不含极点的区域网格")
    sources = read_locations(INPUT / "source_3d.txt", cfg.num_sources)
    receivers = read_locations(INPUT / "receiver_3d.txt", cfg.num_receivers)
    rows = []
    for ns, source in enumerate(sources, 1):
        for nr, receiver in enumerate(receivers, 1):
            try:
                start, end, length = build_line(source, receiver, bounds)
            except ValueError as exc:
                raise ValueError(f"s{ns}_r{nr}: {exc}") from exc
            rows.append([ns, nr, *start, 0, *end, 0, length])
    OUTPUT.mkdir(parents=True, exist_ok=True)
    np.savetxt(OUTPUT / "line.txt", rows, fmt=["%d", "%d"] + ["%.17g"]*7)
    print(f"已生成 {len(rows)} 条大圆测线：{OUTPUT / 'line.txt'}")


if __name__ == "__main__":
    main()
