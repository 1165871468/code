#!/usr/bin/env python3
"""比较两组三维 Vp 模型，并沿 line.txt 中的测线绘制相对速度剖面。"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import time
from pathlib import Path
from colorsys import hsv_to_rgb
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy.interpolate import RegularGridInterpolator
#############################################################
BASE_DIR = Path("../../../Output/Model/Inver")
OUTPUT_DIR = Path("./")

UPDATED_FILE = BASE_DIR / "vel3d.txt"
INITIAL_FILE = BASE_DIR / "vel_ini3d.txt"
OUTPUT_FILE = OUTPUT_DIR / "relative_velocity_3d.txt"

LINE_FILE = BASE_DIR / "upload/line(6).txt"
CPT_FILE = BASE_DIR / "tong2.cpt"
HORIZONTAL_SAMPLES = 301
DEPTH_SAMPLES = 201
SELECTED_PAIRS = None  # None 表示全部；也可设为 [(1, 1), (2, 3)]


def load_relative_vp(updated_file, initial_file):
    updated = np.loadtxt(updated_file, ndmin=2)
    initial = np.loadtxt(initial_file, ndmin=2)

    if updated.shape != initial.shape or updated.shape[1] != 6:
        raise ValueError("两份速度模型必须具有相同的行数，且每行均为 x y z vp vs rho 六列")
    if not np.isfinite(updated).all() or not np.isfinite(initial).all():
        raise ValueError("速度模型包含非有限数值")
    if not np.allclose(updated[:, :3], initial[:, :3], atol=1e-6, rtol=0):
        raise ValueError("两份模型的三维坐标或行顺序不一致")
    if np.any(initial[:, 3] <= 0):
        raise ValueError("初始模型的 Vp 必须全部大于零")

    coords = initial[:, :3]
    axes = [np.unique(coords[:, j]) for j in range(3)]
    nx, ny, nz = (len(axis) for axis in axes)

    if min(nx, ny, nz) < 2 or nx * ny * nz != len(coords):
        raise ValueError("输入必须是完整的三维规则网格")
    shape = nx, ny, nz
    for j, axis in enumerate(axes):
        expected = np.broadcast_to(axis.reshape((1,) * j + (-1,) + (1,) * (2 - j)), shape)
        if not np.allclose(coords[:, j].reshape(shape), expected, atol=1e-6, rtol=0):
            raise ValueError("数据必须按 x 外层、y 中层、z 内层顺序排列")

    percent = (updated[:, 3] - initial[:, 3]) / initial[:, 3] * 100.0
    interpolator = RegularGridInterpolator(axes, percent.reshape(shape),
                                           bounds_error=False, fill_value=np.nan)

    return coords, percent, axes, interpolator

def load_relative_vp2(updated_file, initial_file):
    updated = np.loadtxt(updated_file, ndmin=2)
    initial = np.loadtxt(initial_file, ndmin=2)

    if updated.shape != initial.shape or updated.shape[1] != 6:
        raise ValueError("两份速度模型必须具有相同的行数，且每行均为 x y z vp vs rho 六列")
    if not np.isfinite(updated).all() or not np.isfinite(initial).all():
        raise ValueError("速度模型包含非有限数值")
    if not np.allclose(updated[:, :3], initial[:, :3], atol=1e-6, rtol=0):
        raise ValueError("两份模型的三维坐标或行顺序不一致")
    if np.any(initial[:, 3] <= 0):
        raise ValueError("初始模型的 Vp 必须全部大于零")

    num_vel = initial.shape[0]
    data_vel = np.zeros((num_vel, 4))
    data_vel[:, :3] = initial[:, :3]
    data_vel[:, 3] = (updated[:, 3] - initial[:, 3]) / initial[:, 3] * 100.0

    np.savetxt(OUTPUT_FILE, data_vel, fmt="%.12e")

def read_lines(filename):
    lines = np.loadtxt(filename, ndmin=2)
    if lines.shape[1] != 9 or not np.isfinite(lines).all():
        raise ValueError("line.txt 每行必须为 ns nr xs ys zs xe ye ze length 九列")
    if np.any(lines[:, :2] < 1) or np.any(lines[:, :2] != np.floor(lines[:, :2])):
        raise ValueError("测线编号必须为正整数")
    return lines


def load_cpt(filename, limit_percent):
    """读取 tong2.cpt 的紧凑 HSV 颜色；两侧分别缩放，保持 CPT 的零值颜色。"""
    def rgb(token):
        hue, saturation, value = (float(number) for number in token.split("-"))
        return hsv_to_rgb(hue / 360.0, saturation, value)

    edges, colors, special = [], [], {}
    for line in Path(filename).read_text(encoding="utf-8").splitlines():
        tokens = line.split()
        if not tokens or tokens[0].startswith("#"):
            continue
        if tokens[0] in {"B", "F", "N"}:
            special[tokens[0]] = rgb(tokens[1])
            continue
        if len(tokens) < 4:
            raise ValueError(f"{filename}: 无效的 CPT 颜色行：{line}")
        left, right = float(tokens[0]), float(tokens[2])
        if edges and not np.isclose(left, edges[-1], atol=1e-9, rtol=0):
            raise ValueError(f"{filename}: CPT 颜色区间不连续")
        if right <= left:
            raise ValueError(f"{filename}: CPT 颜色区间宽度必须大于零")
        if not edges:
            edges.append(left)
        colors.append(rgb(tokens[1]))
        edges.append(right)

    if not colors or edges[0] >= 0 or edges[-1] <= 0:
        raise ValueError(f"{filename}: CPT 必须包含零值及其两侧的颜色")
    # CPT 的 [-1, 0] 和 [0, 0.4] 分别映射到相对速度的负、正百分比。
    percent_edges = np.interp(edges, [edges[0], 0, edges[-1]],
                              [-limit_percent, 0, limit_percent])
    cmap = ListedColormap(colors, name="tong2")
    cmap.set_under(special.get("B", colors[0]))
    cmap.set_over(special.get("F", colors[-1]))
    cmap.set_bad(special.get("N", (0.75, 0.75, 0.75)))
    return cmap, BoundaryNorm(percent_edges, cmap.N)


def plot_profiles():
    coords, percent, axes, interpolate = load_relative_vp(UPDATED_FILE, INITIAL_FILE)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    np.savetxt(OUTPUT_DIR / "vp_relative_3d.txt", np.column_stack((coords, percent)),
               fmt="%.12e", header="x_m y_m z_m delta_vp_percent")
    limit = float(np.max(np.abs(percent)))
    if limit == 0.0:
        limit = 1.0
    cmap, norm = load_cpt(CPT_FILE, limit)

    for line in read_lines(LINE_FILE):
        ns, nr = (int(v) for v in line[:2])
        if SELECTED_PAIRS is not None and (ns, nr) not in SELECTED_PAIRS:
            continue
        start, end, length = line[2:5], line[5:8], line[8]
        if length <= 0 or not np.isclose(np.linalg.norm(end[:2] - start[:2]), length,
                                         rtol=1e-6, atol=1e-3):
            raise ValueError(f"s{ns}_r{nr}: 测线长度与起终点水平距离不一致")
        if np.any(start[:2] < [axes[0][0], axes[1][0]]) or np.any(start[:2] > [axes[0][-1], axes[1][-1]]) or \
           np.any(end[:2] < [axes[0][0], axes[1][0]]) or np.any(end[:2] > [axes[0][-1], axes[1][-1]]):
            raise ValueError(f"s{ns}_r{nr}: 测线端点超出模型水平边界")
        max_depth = axes[2][-1] - max(start[2], end[2])
        if max_depth <= 0 or min(start[2], end[2]) < axes[2][0]:
            raise ValueError(f"s{ns}_r{nr}: 测线起终点深度超出模型范围")

        t = np.linspace(0.0, 1.0, HORIZONTAL_SAMPLES)
        distance = t * length
        depth = np.linspace(0.0, max_depth, DEPTH_SAMPLES)
        surface = start[2] + t * (end[2] - start[2])
        xy = start[:2] + t[:, None] * (end[:2] - start[:2])
        points = np.column_stack((np.broadcast_to(xy[:, 0], (DEPTH_SAMPLES, HORIZONTAL_SAMPLES)).ravel(),
                                  np.broadcast_to(xy[:, 1], (DEPTH_SAMPLES, HORIZONTAL_SAMPLES)).ravel(),
                                  (depth[:, None] + surface[None, :]).ravel()))
        values = interpolate(points).reshape(DEPTH_SAMPLES, HORIZONTAL_SAMPLES)
        data = np.column_stack((np.broadcast_to(distance, values.shape).ravel(),
                                np.broadcast_to(depth[:, None], values.shape).ravel(), values.ravel()))
        name = f"vp_relative_s{ns}_r{nr}"
        np.savetxt(OUTPUT_DIR / f"{name}.txt", data, fmt="%.12e",
                   header="distance_m depth_m delta_vp_percent")

        fig, ax = plt.subplots(figsize=(9, 4.8), constrained_layout=True)
        mesh = ax.pcolormesh(distance / 1000, depth / 1000, values, shading="auto",
                             cmap=cmap, norm=norm)
        fig.colorbar(mesh, ax=ax, label="Relative Vp change (%)",
                     ticks=[-limit, -limit / 2, 0, limit / 2, limit])
        ax.set(title=f"Source {ns} - Receiver {nr}", xlabel="Distance along line (km)",
               ylabel="Depth below line (km)")
        ax.invert_yaxis()
        fig.savefig(OUTPUT_DIR / f"{name}.png", dpi=180)
        plt.close(fig)
        print(f"s{ns}_r{nr}: {len(distance)} x {len(depth)} samples -> {name}.png")

if __name__ == "__main__":
    path1 = "../../../Output/Model/Inver/"
    path2 = "../../../Output/Model/Forver/"
    path3 = "../../../Output/Result/"

    file_initial = path1 + "vel_ini3d.txt"
    file_updated = path1 + "vel3d.txt"

    # file_initial = path2 + "vel_ini3d.txt"
    # file_updated = path3 + "vel3d_1.txt"

    load_relative_vp2(file_updated, file_initial)

    # print(UPDATED_FILE)
    # print(INITIAL_FILE)
