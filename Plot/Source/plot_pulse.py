"""绘制 Input/pulse.txt 的原始振幅，显示主波段和完整记录。"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
INPUT = HERE.parents[1] / "Input" / "pulse.txt"
OUTPUT = HERE / "pulse.png"


def main():
    data = np.loadtxt(INPUT, ndmin=2)
    if data.shape[1] != 2 or len(data) < 2 or not np.isfinite(data).all():
        raise ValueError(f"{INPUT} 需要至少两行有限的时间、振幅数据")
    t, amplitude = data.T
    if np.any(np.diff(t) <= 0):
        raise ValueError(f"{INPUT} 时间必须严格递增")

    peak = np.argmax(np.abs(amplitude))
    # 以峰值绝对值的 0.1% 确定局部视图范围，保留两侧余量。
    active = t[np.abs(amplitude) >= 0.001 * abs(amplitude[peak])]
    pad = max(0.1 * np.ptp(active), np.median(np.diff(t)))
    left, right = max(t[0], active[0] - pad), min(t[-1], active[-1] + pad)

    fig, (detail, full) = plt.subplots(
        2, 1, figsize=(9, 5.6), height_ratios=[3, 1], layout="constrained"
    )
    for ax in (detail, full):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#e1e8ed", linewidth=0.7)
        ax.axhline(0, color="#8595a3", linewidth=0.8)
        ax.plot(t, amplitude, color="#096a82", linewidth=1.7)
        ax.set_ylabel("Amplitude")
        ax.set_xlabel("Time (s)")
        ax.margins(y=0.13)

    detail.set_title("Source time function", loc="left", weight="bold")
    detail.set_xlim(left, right)
    detail.scatter(t[peak], amplitude[peak], color="#d35428", zorder=3)
    detail.annotate(f"Peak   {t[peak]:.4g} s,  {amplitude[peak]:.4g}",
                    (t[peak], amplitude[peak]), xytext=(10, 0),
                    textcoords="offset points", va="center", color="#a23e17")
    full.set_title("Full record", loc="left", fontsize=10)
    full.set_xlim(t[0], t[-1])
    full.axvspan(left, right, color="#096a82", alpha=0.08)
    fig.savefig(OUTPUT, dpi=300)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    main()
