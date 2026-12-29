#!/usr/bin/env python3
"""共台站双差。单道互相关及筛选与 TT 一致，输出 s1 s2 r (dt1-dt2)。"""
from itertools import combinations
import os

import numpy as np

import time_diff_tt as tt
from spherical_profiles import RADIUS, unit

ERROR_DD_FILE = tt.ERROR_FILE.with_name("Error_dd_ct.txt")
SOURCE_FILE = tt.ROOT / "Input/source_3d.txt"


def common_station_pairs(records, sources, num_receivers, max_distance=None):
    """先按台站分组，再按震源编号配对。距离取两个震源的三维直线距离（米）。"""
    if max_distance is not None and (not np.isfinite(max_distance) or max_distance < 0):
        raise ValueError("CT_MAX_SOURCE_DISTANCE_M 必须为非负有限数")
    if (sources.shape[1] != 3 or not np.isfinite(sources).all()
            or np.any(abs(sources[:, 1]) >= 90)
            or np.any((sources[:, 2] < 0) | (sources[:, 2] >= RADIUS))):
        raise ValueError(f"{SOURCE_FILE}: 需要有效的经度、纬度、径向深度")
    if records.shape[1] != 4 or not np.isfinite(records).all():
        raise ValueError("Error.txt 必须含四列有限数值")
    groups = {}
    for s, r, dt, _ in records:
        ns, nr = int(s), int(r)
        if (ns, nr) != (s, r) or not (1 <= ns <= len(sources) and 1 <= nr <= num_receivers):
            raise ValueError(f"Error.txt: 无效源台编号 {s}, {r}")
        group = groups.setdefault(nr, {})
        if ns in group:
            raise ValueError(f"Error.txt: 重复记录 s{ns}_r{nr}")
        group[ns] = dt

    xyz = [(RADIUS - row[2]) * unit(row[:2]) for row in sources]
    for nr, group in sorted(groups.items()):
        for s1, s2 in combinations(sorted(group), 2):
            if max_distance is not None and np.linalg.norm(xyz[s1-1] - xyz[s2-1]) > max_distance:
                continue
            yield s1, s2, nr, group[s1] - group[s2]


def write_double_differences():
    config = tt.read_inversion_config3d(tt.CONFIG_FILE)
    sources = np.loadtxt(SOURCE_FILE, ndmin=2)
    if len(sources) != config.num_sources:
        raise ValueError(f"{SOURCE_FILE}: 震源数与配置不一致")
    records = np.loadtxt(tt.ERROR_FILE, ndmin=2)
    limit = os.environ.get("CT_MAX_SOURCE_DISTANCE_M")
    max_distance = None if limit is None else float(limit)
    count = 0
    with ERROR_DD_FILE.open("w", encoding="ascii") as stream:
        for s1, s2, nr, dd in common_station_pairs(records, sources, config.num_receivers, max_distance):
            stream.write(f"{s1} {s2} {nr} {dd:.16e}\n")
            count += 1
    print(f"CT-DD pairs = {count}, maximum source distance (m) = {max_distance}")
    if count == 0:
        raise SystemExit("CT-DD: 无有效共台站震源对，请检查互相关筛选及震源距离上限")


def main():
    ERROR_DD_FILE.parent.mkdir(parents=True, exist_ok=True)
    ERROR_DD_FILE.write_text("", encoding="ascii")
    tt.main()
    write_double_differences()


if __name__ == "__main__":
    main()
