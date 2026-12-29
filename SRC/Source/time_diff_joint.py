#!/usr/bin/env python3
"""Measure each trace once, then pair the same accepted records for CS and CT."""
import time_diff_tt as tt
import time_diff_cs as cs
import time_diff_ct as ct


def main():
    tt.ERROR_FILE.parent.mkdir(parents=True, exist_ok=True)
    for branch in (cs, ct):
        branch.ERROR_DD_FILE.write_text("", encoding="ascii")
    tt.main()
    cs.write_double_differences()
    ct.write_double_differences()


if __name__ == "__main__":
    main()
