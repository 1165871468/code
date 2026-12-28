#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
from collections import defaultdict

def main():
    input_file = 'formatted.txt'
    output_file = 'arrival_p.txt'
    dt = 0.01

    # 读取数据
    records = []
    with open(input_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                col1 = int(parts[0])
                col2 = int(parts[1])
                val_str = parts[2]
            except ValueError:
                continue
            records.append((col1, col2, val_str, line))

    # 排序：先按第一列，再按第二列
    records.sort(key=lambda x: (x[0], x[1]))

    # 写入排序后的文件
    with open(output_file, 'w') as fout:
        for col1, col2, val, _ in records:
            new_col1 = col1 + 1
            new_col2 = col2 + 1
            num_sample = int(float(val)/dt)
            val = num_sample * dt
            fout.write(f"{new_col1:.0f} {new_col2:10.0f} {val:15.4f}\n")
    print(f"排序后的数据已保存至: {output_file}")

    # 查找重复的组合 (col1, col2)
    groups = defaultdict(list)
    for rec in records:
        key = (rec[0], rec[1])
        groups[key].append(rec[3])

    duplicates = {k: v for k, v in groups.items() if len(v) > 1}

    if duplicates:
        print("\n第一列和第二列重复的组合如下：")
        # 按组合排序输出（已经是sorted order，但groups无序，需要排序）
        for key in sorted(duplicates.keys()):
            print(f"  重复组合 {key}:")
            for line in duplicates[key]:
                print(f"    {line}")
    else:
        print("\n没有发现第一列和第二列重复的数据。")

if __name__ == '__main__':
    main()