#!/usr/bin/env python3
"""二维核局部积分 → 沿测线映射到三维 → 投影到三维反演网格 """

import numpy as np
import sys
from pathlib import Path
from read_file import read_inversion_config3d
from scipy.signal import convolve2d

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Model"))
from curved_section import read_sections
from spherical_profiles import scatter, stencil


CONFIG_FILE = Path("../../Input/parameters_inversion3d.config")
ERROR_FILE = Path("../../Output/Error/Error.txt")
LINE_FILE = Path("../../Output/Model/Profile2d/line.txt")
SMOOTH_TEMPLATE = "../../Output/Kernel/Kernel_soomth_s{ns}_r{nr}.dat"
INTEGRAL_2D_TEMPLATE = "../../Output/Kernel/Kernel_integral2d_s{ns}_r{nr}.dat"
PROFILE_3D_TEMPLATE = "../../Output/Kernel/Kernel_profile3d_s{ns}_r{nr}.dat"
INVERSION_3D_TEMPLATE = "../../Output/Kernel/Kernel_inversion3d_s{ns}_r{nr}.dat"
OUTPUT_FMT = "%.15e"


def read_array(filename, columns):
    data = np.loadtxt(filename, ndmin=2)
    if data.shape[0] == 0 or data.shape[1] < columns or not np.isfinite(data).all():
        raise ValueError(f"{filename}: 需要至少 {columns} 列有限数值")
    return data


def read_lines(filename):
    """九列: ns nr lon0 lat0 0 lon1 lat1 0 arc_m """
    rows = read_array(filename, 9)
    if rows.shape[1] != 9:
        raise ValueError(f"{filename}: line.txt 必须恰好为九列")
    lines = {}
    for row in rows:
        ns, nr = row[:2]
        if ns < 1 or nr < 1 or ns != int(ns) or nr != int(nr) or row[8] <= 0:
            raise ValueError(f"{filename}: 无效编号或测线长度: {row}")
        pair = (int(ns), int(nr))
        if pair in lines:
            raise ValueError(f"{filename}: 重复的震源–台站对 {pair}")
        lines[pair] = (row[2:5], row[5:8], row[8])
    return lines


def integrate_profile(kernel, section):
    """输入按 x 外层、z 内层排列; 第二列是 -z_cart，向上递增 """
    x, z = np.unique(kernel[:, 0]), np.unique(kernel[:, 1])
    nx, nz = len(x), len(z)
    if nx < 2 or nz < 2 or nx * nz != len(kernel):
        raise ValueError("二维核必须是至少 2×2 的完整规则网格")
    if not (np.allclose(kernel[:, 0].reshape(nx, nz), x[:, None])
            and np.allclose(kernel[:, 1].reshape(nx, nz), z[None, :])):
        raise ValueError("二维核需要按 x 外层、z 内层递增的顺序排列")

    dx, dz = x[1] - x[0], z[1] - z[0]
    if not (np.allclose(np.diff(x), dx) and np.allclose(np.diff(z), dz)):
        raise ValueError("二维核坐标必须等间距")

    mask = section.inside(kernel[:, 0], -kernel[:, 1]).reshape(nx, nz)
    if not mask.any():
        raise ValueError("物理区没有积分采样点")
    weights = np.outer([1., 4., 1.], [1., 4., 1.])
    # 对每个输入位置，将它的 dx*dz 面积分配到有效邻点。
    # 截断在自由面和侧底边界的模板重新归一化，保持离散面积和。
    norm = convolve2d(mask.astype(float), weights, mode="same")
    density = np.zeros((nx, nz))
    density[mask] = kernel[mask.ravel(), 2]*dx*dz / norm[mask]
    values = convolve2d(density, weights, mode="same")
    return np.column_stack((kernel[mask.ravel(), :2], values[mask]))


def profile_to_3d(integral_2d, line, section):
    start, end, length = line
    if abs(length-section.length) > 1e-7:
        raise ValueError("line.txt 已变更，请重建网格")
    x, z = integral_2d[:, 0], -integral_2d[:, 1]
    if not section.inside(x, z, tolerance=1e-7).all():
        raise ValueError("积分核采样点超出弯曲物理区")
    points = section.model_points((start[:2], end[:2]), x, z)
    return np.column_stack((points, integral_2d[:, 2]))


def inversion_grid(config):
    axes = tuple(np.linspace(a, b, n) for a, b, n in (
        (config.x1, config.x2, config.nx_inv),
        (config.y1, config.y2, config.ny_inv),
        (config.z1, config.z2, config.nz_inv)))
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    return axes, grid


def save(filename, array):
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(filename, array, fmt=OUTPUT_FMT)


def main():
    config = read_inversion_config3d(CONFIG_FILE)
    lines = read_lines(LINE_FILE)
    errors = read_array(ERROR_FILE, 4)
    axes, grid = inversion_grid(config)
    sizes = read_sections("../../Output/Mesh/mesh_summary.txt")
    seen = set()

    for row in errors:
        pair = (int(row[0]), int(row[1]))
        if pair in seen or pair not in lines or not np.array_equal(row[:2], pair):
            raise ValueError(f"Error.txt 中的编号重复、无效或 line.txt 缺少该测线: {pair}")
        seen.add(pair)
        ns, nr = pair
        kernel = read_array(SMOOTH_TEMPLATE.format(ns=ns, nr=nr), 3)[:, :3]
        integral_2d = integrate_profile(kernel, sizes[pair])
        profile_3d = profile_to_3d(integral_2d, lines[pair], sizes[pair])
        ix, w = stencil(axes, profile_3d[:, :3])
        projected = np.column_stack((grid, scatter(profile_3d[:, 3], ix, w, len(grid))))

        save(INTEGRAL_2D_TEMPLATE.format(ns=ns, nr=nr), integral_2d)
        save(PROFILE_3D_TEMPLATE.format(ns=ns, nr=nr), profile_3d)
        save(INVERSION_3D_TEMPLATE.format(ns=ns, nr=nr), projected)
        # print(f"s{ns}_r{nr}: {len(kernel)} 个剖面点，已回投到经纬深网格")


if __name__ == "__main__":
    main()
