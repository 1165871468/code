#!/usr/bin/env python3
"""Regional spherical lon/lat/depth profile sampling and transpose scatter."""
import argparse

import numpy as np

RADIUS = 6371000.0  # m; spherical model, geocentric latitude


def unit(lon_lat):
    lon, lat = np.deg2rad(lon_lat)
    return np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])


def profile_points(line, distance, depth):
    """Map reference-surface arc distance and positive-down depth to lon/lat/depth."""
    a, b = map(unit, line)
    normal = np.cross(a, b)
    sine = np.linalg.norm(normal)
    angle = np.arctan2(sine, np.dot(a, b))
    if sine < 1e-12:
        raise ValueError("测线端点重合或近对跖，不能唯一确定短大圆弧")
    length = RADIUS * angle
    distance = np.asarray(distance, float)
    if np.any(distance < -1e-6) or np.any(distance > length + 1e-6):
        raise ValueError("沿线距离超出短大圆弧范围")
    theta = np.clip(distance, 0, length) / RADIUS
    direction = np.cross(normal / sine, a)
    u = np.cos(theta)[:, None]*a + np.sin(theta)[:, None]*direction
    lon = np.rad2deg(np.arctan2(u[:, 1], u[:, 0]))
    lat = np.rad2deg(np.arctan2(u[:, 2], np.hypot(u[:, 0], u[:, 1])))
    return length, np.column_stack((lon, lat, depth))


def read_grid(path, channels):
    a = np.loadtxt(path, ndmin=2)
    if a.shape[1] != 3 + channels or not np.isfinite(a).all():
        raise ValueError(f"{path}: 需要 {3+channels} 列有限数值")
    axes = tuple(np.unique(a[:, j]) for j in range(3))
    shape = tuple(map(len, axes))
    if min(shape) < 2 or np.prod(shape) != len(a):
        raise ValueError(f"{path}: 需要完整的经度×纬度×深度网格")
    lon, lat, dep = axes
    if lon[-1]-lon[0] >= 180 or lat[0] <= -90 or lat[-1] >= 90 or dep[0] < 0 or dep[-1] >= RADIUS:
        raise ValueError(f"{path}: 需要连续经度跨度 <180°、不含极点、0≤深度<R")
    flat = np.ravel_multi_index(tuple(np.searchsorted(x, a[:, j])
                                      for j, x in enumerate(axes)), shape)
    if np.unique(flat).size != len(a):
        raise ValueError(f"{path}: 网格中有重复坐标")
    return axes, a[np.argsort(flat)]


def stencil(axes, points):
    """Trilinear weights in lon/lat/depth parameter coordinates."""
    q = np.array(points, dtype=float, copy=True)
    if not np.isfinite(q).all():
        raise ValueError("剖面采样坐标必须为有限数")
    center = (axes[0][0] + axes[0][-1]) / 2
    q[:, 0] = center + (q[:, 0] - center + 180) % 360 - 180
    bases, fractions = [], []
    for j, axis in enumerate(axes):
        tol = (1e-9, 1e-9, 1e-6)[j]
        if np.any((q[:, j] < axis[0]-tol) | (q[:, j] > axis[-1]+tol)):
            raise ValueError(f"第 {j+1} 个坐标方向有剖面点超出模型范围")
        v = np.clip(q[:, j], axis[0], axis[-1])
        i = np.clip(np.searchsorted(axis, v, side="right")-1, 0, len(axis)-2)
        bases.append(i)
        fractions.append((v-axis[i])/(axis[i+1]-axis[i]))
    offsets = np.indices((2, 2, 2)).reshape(3, 8).T
    base, t = np.array(bases).T, np.array(fractions).T
    indices = np.ravel_multi_index((base[:, None, :] + offsets).transpose(2, 0, 1),
                                   tuple(map(len, axes)))
    weights = np.prod(np.where(offsets, t[:, None, :], 1-t[:, None, :]), axis=2)
    return indices, weights


def sample(values, indices, weights):
    return np.einsum("ij,ij...->i...", weights, values[indices])


def scatter(values, indices, weights, size):
    return np.bincount(indices.ravel(), weights=(weights*values[:, None]).ravel(),
                       minlength=size)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation", choices=("extract", "project"))
    p.add_argument("grid")
    p.add_argument("output")
    p.add_argument("--line", nargs=4, type=float, required=True,
                   metavar=("LON0", "LAT0", "LON1", "LAT1"))
    p.add_argument("--spacing", type=float, default=1000, help="剖面采样间隔上限，m")
    p.add_argument("--kernel", help="已积分核文件：s_m z_m K，z 向下为负")
    a = p.parse_args()
    try:
        line = np.array(a.line).reshape(2, 2)
        if not np.isfinite(line).all() or np.any(abs(line[:, 1]) > 90):
            raise ValueError("测线经纬度无效")
        axes, grid = read_grid(a.grid, 3 if a.operation == "extract" else 0)
        if a.operation == "extract":
            if not np.isfinite(a.spacing) or a.spacing <= 0:
                raise ValueError("采样间隔必须是有限正数")
            length, _ = profile_points(line, [0], [0])
            s, d = np.meshgrid(np.linspace(0, length, int(np.ceil(length/a.spacing))+1),
                               axes[2], indexing="ij")
            s, d = s.ravel(), d.ravel()
        else:
            if not a.kernel:
                raise ValueError("project 需要 --kernel")
            k = np.loadtxt(a.kernel, ndmin=2)
            if k.shape[1] != 3 or not len(k) or not np.isfinite(k).all() or np.any(k[:, 1] > 0):
                raise ValueError("积分核需要三列有限数：s_m z_m K，z≤0")
            s, d = k[:, 0], -k[:, 1]
        length, xyz = profile_points(line, s, d)
        idx, wt = stencil(axes, xyz)
        if a.operation == "extract":
            out = np.column_stack((s, d, sample(grid[:, 3:], idx, wt)))
        else:
            out = np.column_stack((grid, scatter(k[:, 2], idx, wt, len(grid))))
        np.savetxt(a.output, out, fmt="%.15e")
        print(f"arc={length:.6f} m; output rows={len(out)}")
    except (ValueError, OSError) as exc:
        p.exit(1, f"错误：{exc}\n")


if __name__ == "__main__":
    main()
