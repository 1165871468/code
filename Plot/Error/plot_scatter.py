#!/usr/bin/env python3
"""按文件中的行顺序绘制相对速度散点图。"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

file_name = "Error5"

INPUT_FILE = Path("./relative_velocity_3d.txt")
INPUT_FILE = Path(f"../../Output/Error/{file_name}.txt")
OUTPUT_FILE = Path(f"./{file_name}.png")


def main():
    data = np.loadtxt(INPUT_FILE, ndmin=2)
    if data.shape[0] == 0 or not np.isfinite(data[:, -1]).all():
        raise ValueError(f"{INPUT_FILE}: 最后一列需要包含有限数值")

    point_number = np.arange(1, len(data) + 1)
    relative_velocity = data[:, 0]

    fig, ax = plt.subplots(figsize=(10, 5), constrained_layout=True)
    ax.scatter(point_number, relative_velocity, s=22, color="#2864a0")
    ax.axhline(0, color="0.45", linewidth=0.8)
    ax.set(xlabel="Point number", ylabel="Relative velocity (%)",
           xlim=(0, len(data) + 1), title="Relative velocity by point")
    ax.grid(alpha=0.25)
    fig.savefig(OUTPUT_FILE, dpi=100)
    plt.close(fig)
    print(f"已绘制 {len(data)} 个点：{OUTPUT_FILE}")


if __name__ == "__main__":
    main()
