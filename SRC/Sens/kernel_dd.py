#!/usr/bin/env python3
"""在统一三维反演网格上差分单道核，校验源台编号、配对顺序和残差。"""
from pathlib import Path

import numpy as np

from kernel_tt import inversion_coordinates, read_kernel, OUTPUT_FMT
from read_file import read_inversion_config3d

ROOT = Path(__file__).resolve().parents[2]
CONFIG_FILE = ROOT / "Input/parameters_inversion3d.config"
ERROR_DIR = ROOT / "Output/Error"
KERNEL_DIR = ROOT / "Output/Kernel"
MODEL_DIR = ROOT / "Output/Model/Inversion"


def difference_kernels(pairs, residuals, coordinates, kernel_dir, traces):
    """traces 将一行的三个编号映射为排序键和两条 (s,r) 记录。"""
    previous = (0, 0, 0)
    cache = {}
    for a, b, c, dd in pairs:
        ids = int(a), int(b), int(c)
        key, first, second = traces(*ids)
        if ids != (a, b, c) or key <= previous or not 1 <= key[1] < key[2]:
            raise ValueError(f"双差表编号或排序错误 {a}, {b}, {c}")
        if key[0] != previous[0]:
            cache.clear()
        for pair in (first, second):
            ns, nr = pair
            if pair not in residuals:
                raise ValueError(f"Error.txt 缺少有效记录 s{ns}_r{nr}")
            if pair not in cache:
                path = kernel_dir / f"Kernel_inversion3d_s{ns}_r{nr}.dat"
                cache[pair] = read_kernel(path, coordinates)
        expected = residuals[first] - residuals[second]
        if not np.isclose(dd, expected, rtol=1e-12, atol=1e-14):
            raise ValueError(f"双差与单道残差不一致 {ids}")
        previous = key
        yield cache[first] - cache[second]


def assemble(mode, traces):
    config = read_inversion_config3d(CONFIG_FILE)
    coordinates = inversion_coordinates(config)
    singles = np.loadtxt(ERROR_DIR / "Error.txt", ndmin=2)
    pairs = np.loadtxt(ERROR_DIR / f"Error_dd_{mode}.txt", ndmin=2)
    for table in (singles, pairs):
        if table.shape[1] != 4 or not len(table) or not np.isfinite(table).all():
            raise ValueError("单道和双差记录均需非空、四列且数值有限")
    residuals = {(s, r): dt for s, r, dt, _ in singles}
    if len(residuals) != len(singles) or any(
        not (1 <= s <= config.num_sources and 1 <= r <= config.num_receivers)
        for s, r in residuals
    ):
        raise ValueError("Error.txt 存在重复或越界的源台编号")

    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    target = MODEL_DIR / f"Sensitivity_in_{mode}.dat"
    temp = target.with_suffix(".tmp")
    total = np.zeros(len(coordinates))
    try:
        with temp.open("w", encoding="ascii") as stream:
            for values in difference_kernels(pairs, residuals, coordinates, KERNEL_DIR, traces):
                np.savetxt(stream, values, fmt=OUTPUT_FMT)
                total += values
        temp.replace(target)
    finally:
        temp.unlink(missing_ok=True)
    np.savetxt(MODEL_DIR / f"Sensitivity_sum_{mode}.dat",
               np.column_stack((coordinates, total)), fmt=OUTPUT_FMT)
    print(f"{mode.upper()}-DD matrix: {len(pairs)} x {len(coordinates)} -> {target}")
