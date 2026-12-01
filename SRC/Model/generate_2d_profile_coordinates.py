"""保持 Update 的五列输入：ns nr x_m z_cart_m off_profile_m。"""
import numpy as np

from extract_2d_line import INPUT, OUTPUT
from curved_section import read_sections
from spherical_profiles import RADIUS, unit


def project(point, start, end, length):
    a, b, u = map(unit, (start, end, point[:2]))
    n = np.cross(a, b)
    n /= np.linalg.norm(n)
    along = RADIUS * np.arctan2(u @ np.cross(n, a), u @ a)
    off = RADIUS * abs(np.arcsin(np.clip(u @ n, -1, 1)))
    if off > 1 or not -1e-6 <= along <= length + 1e-6 or point[2] < 0:
        raise ValueError(f"震源或台站不在所指定剖面段内：{point}；垂距 {off:.3f} m")
    return np.clip(along, 0, length), point[2], off


def main():
    sources, receivers = [np.loadtxt(INPUT / f"{kind}_3d.txt", ndmin=2)
                          for kind in ("source", "receiver")]
    for table in (sources, receivers):
        if table.shape[1] != 3 or not np.isfinite(table).all() or np.any(abs(table[:, 1]) >= 90):
            raise ValueError("震源、台站需要三列有限数 lon lat depth，且不含极点")
    src, rec = [], []
    lines = np.loadtxt(OUTPUT / "line.txt", ndmin=2)
    if (len(sources), len(receivers)) != (int(lines[:, 0].max()), int(lines[:, 1].max())):
        raise ValueError("震源、台站数量和测线编号不一致")
    sections = read_sections("../../Output/Mesh/mesh_summary.txt")
    for ns, nr, lon0, lat0, _, lon1, lat1, _, length in lines:
        pair = (int(ns), int(nr))
        section = sections[pair]
        if abs(section.length-length) > 1e-7:
            raise ValueError(f"{pair}: line.txt 已变更，请重建网格")
        for table, index, out in ((sources, ns, src), (receivers, nr, rec)):
            s, d, off = project(table[int(index)-1], (lon0, lat0), (lon1, lat1), length)
            if d > section.depth:
                raise ValueError(f"{pair}: 震源或台站深于剖面模型")
            x, z = section.to_cartesian(s, d)
            x = np.clip(x, 0, section.width)
            # 精确圆弧在单元顶边弦线之上；地表接收点落到实际自由边。
            z = max(z, section.surface(x))
            out.append([ns, nr, x, z, off])
    for name, out in (("source", src), ("receiver", rec)):
        np.savetxt(OUTPUT / f"{name}_new_2d.txt", out,
                   fmt=["%d", "%d", "%.17g", "%.17g", "%.16g"])


if __name__ == "__main__":
    main()
