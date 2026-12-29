#!/usr/bin/env python3
"""共台站双差核：按 Error_dd_ct.txt 的 s1 s2 r 顺序逐行构造 K(s1,r)-K(s2,r)。"""
from kernel_dd import assemble


def station_traces(s1, s2, r):
    return (r, s1, s2), (s1, r), (s2, r)


def main():
    assemble("ct", station_traces)


if __name__ == "__main__":
    main()
