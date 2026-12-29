#!/usr/bin/env python3
import sys
import re
if __name__ == '__main__':


    file_name = f'./phase_traveltime/traveltimes.txt'
    with open(file_name, 'r') as f, open('formatted.txt', 'w') as out:
        for line in f:
            parts = line.split()
            if len(parts) < 3:
                continue
            fname = parts[0]
            # 匹配 _D 后面的数字
            # m = re.search(r'S(\d+)', fname)
            # if m:
            #     ids = int(m.group(1)) - 1
            #     print(f"Source: S{ids}")
            # else:
            #     ids = 0  # 默认值

            # m = re.search(r'_D(\d+)', fname)
            # if m:
            #     idr = int(m.group(1)) - 1
            #     print(f"Receiver: D{idr}")
            # else:
            #     idr = 0  # 默认值

            m = re.search(r'S(\d+)_D(\d+)', fname)
            if m:
                ids = int(m.group(1)) - 1
                idr = int(m.group(2)) - 1
                print(f"Source: S{ids} Receiver: D{idr}")
            else:
                ids = 0  # 默认值
                idr = 0  # 默认值

            out.write(f"{ids} {idr} {parts[2]}\n")