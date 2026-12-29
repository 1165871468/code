#!/usr/bin/env python3
"""共震源双差。单道测量、相关系数筛选及 Error.txt 与 TT 共用。"""
from itertools import combinations
import os

import numpy as np

import time_diff_tt as tt
from spherical_profiles import RADIUS, unit

ERROR_DD_FILE = tt.ERROR_FILE.with_name("Error_dd_cs.txt")
RECEIVER_FILE = tt.ROOT / "Input/receiver_3d.txt"


def common_source_pairs(records, receivers, num_sources, max_distance=None):
    """按 (s, r1, r2) 升序配对。可选距离为参考球面上的台站间弧长（米）。"""
    if max_distance is not None and (not np.isfinite(max_distance) or max_distance < 0):
        raise ValueError("CS_MAX_RECEIVER_DISTANCE_M 必须为非负有限数")
    if (receivers.shape[1] != 3 or not np.isfinite(receivers).all()
            or np.any(np.abs(receivers[:, 1]) >= 90)):
        raise ValueError(f"{RECEIVER_FILE}: 需要有效的经度、纬度、深度")
    if records.shape[1] != 4 or not np.isfinite(records).all():
        raise ValueError("Error.txt 必须含四列有限数值")
    groups = {}
    for s, r, residual, _ in records:
        ns, nr = int(s), int(r)
        if (ns, nr) != (s, r) or not (1 <= ns <= num_sources and 1 <= nr <= len(receivers)):
            raise ValueError(f"Error.txt: 无效源台编号 {s}, {r}")
        group = groups.setdefault(ns, {})
        if nr in group:
            raise ValueError(f"Error.txt: 重复记录 s{ns}_r{nr}")
        group[nr] = residual

    vectors = [unit(row[:2]) for row in receivers]
    for ns, group in sorted(groups.items()):
        for r1, r2 in combinations(sorted(group), 2):
            if max_distance is not None:
                a, b = vectors[r1-1], vectors[r2-1]
                distance = RADIUS * np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b)
                if distance > max_distance:
                    continue
            yield ns, r1, r2, group[r1] - group[r2]


def main():
    ERROR_DD_FILE.parent.mkdir(parents=True, exist_ok=True)
    # 避免单道筛选失败后遗留上轮双差。
    ERROR_DD_FILE.write_text("", encoding="ascii")
    tt.main()
    write_double_differences()


def write_double_differences():
    config = tt.read_inversion_config3d(tt.CONFIG_FILE)
    receivers = np.loadtxt(RECEIVER_FILE, ndmin=2)
    if len(receivers) != config.num_receivers:
        raise ValueError(f"{RECEIVER_FILE}: 台站数与配置不一致")
    records = np.loadtxt(tt.ERROR_FILE, ndmin=2)
    limit = os.environ.get("CS_MAX_RECEIVER_DISTANCE_M")
    max_distance = None if limit is None else float(limit)
    count = 0
    with ERROR_DD_FILE.open("w", encoding="ascii") as stream:
        for ns, r1, r2, dd in common_source_pairs(records, receivers, config.num_sources, max_distance):
            stream.write(f"{ns} {r1} {r2} {dd:.16e}\n")
            count += 1
    print(f"CS-DD pairs = {count}, maximum station distance (m) = {max_distance}")
    if count == 0:
        raise SystemExit("CS-DD: 无有效同震源台站对，请检查互相关筛选及台站距离上限")


if __name__ == "__main__":
    main()
