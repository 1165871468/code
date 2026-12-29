#!/usr/bin/env python3
"""Assemble all three matrices from the same projected single-trace kernels."""
import kernel_tt
import kernel_cs
import kernel_ct


def main():
    kernel_tt.main()
    kernel_cs.main()
    kernel_ct.main()


if __name__ == "__main__":
    main()
