#!/usr/bin/env python3
"""共震源双差核：按 Error_dd_cs.txt 的 s r1 r2 顺序逐行构造 K(s,r1)-K(s,r2)。"""
from kernel_dd import assemble


def source_traces(s, r1, r2):
    return (s, r1, r2), (s, r1), (s, r2)


def main():
    assemble("cs", source_traces)


if __name__ == "__main__":
    main()
