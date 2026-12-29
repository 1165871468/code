"""将球坐标模型采样成现有 Update 使用的二维笛卡尔速度剖面。"""
from pathlib import Path

import numpy as np

from extract_2d_line import OUTPUT
from curved_section import read_sections
from spherical_profiles import read_grid, sample, stencil


def main():
    axes, model = read_grid(Path("../../Output/Model/Forward/vel3d.txt"), 3)
    sections = read_sections("../../Output/Mesh/mesh_summary.txt")
    for ns, nr, lon0, lat0, _, lon1, lat1, _, length in np.loadtxt(OUTPUT / "line.txt", ndmin=2):
        pair = (int(ns), int(nr))
        section = sections[pair]
        if abs(section.length-length) > 1e-7:
            raise ValueError(f"{pair}: line.txt 已变更，请重建网格")
        if section.depth > axes[2][-1] + 1e-6:
            raise ValueError(f"{pair}: 二维径向深度超过三维正演模型")
        # Update 仍要求规则的笛卡尔速度表。其范围外由 Update 延拓到 PML。
        x = np.linspace(0, section.width, max(section.nx, int(np.ceil(section.width/1000))) + 1)
        nz = max(int(np.ceil(section.bottom/1000)), np.count_nonzero(axes[2] < section.depth))
        z = np.linspace(0, section.bottom, nz + 1)
        xx, zz = [a.ravel() for a in np.meshgrid(x, z, indexing="ij")]
        points = section.model_points(((lon0, lat0), (lon1, lat1)), xx, zz)
        ix, w = stencil(axes, points)
        out = np.column_stack((xx, zz, sample(model[:, 3:], ix, w)))
        np.savetxt(OUTPUT / f"profile2d_s{pair[0]}_r{pair[1]}.txt", out, fmt="%.16g")

if __name__ == "__main__":
    main()
