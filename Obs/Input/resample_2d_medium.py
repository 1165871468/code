#!/usr/bin/env python3
"""
Resample an irregular 2-D medium parameter file onto a regular grid.

Input format:
    x  y  value1  value2  value3

Output format:
    x  y  value1  value2  value3

Interpolation:
    1. Use scipy.interpolate.griddata with method="linear".
    2. Fill points outside the linear interpolation coverage with method="nearest".
"""

import sys
import time
import numpy as np
from scipy.interpolate import griddata


# ===================== User parameters =====================

INPUT_FILE = "./vel_obs.dat"
OUTPUT_FILE = "./vel_obs_resampled.dat"

# Output coordinate range.
X1 = -9000.0
X2 = 109000.0
Y1 = 1000.0
Y2 = 49000.0

# Number of samples in each direction.
NX = 110
NY = 50

# Rows to skip if the input file has header lines.
SKIPROWS = 0

# Output numeric format.
OUTPUT_FMT = "%.6f %.6f %.6f %.6f %.6f"

# ===========================================================


def read_medium_file(filename, skiprows=0):
    data = np.loadtxt(filename, skiprows=skiprows)
    if data.ndim == 1:
        data = data.reshape(1, -1)

    if data.shape[1] < 5:
        raise ValueError("input file must contain at least 5 columns: x y value1 value2 value3")

    x = data[:, 0]
    y = data[:, 1]
    values = data[:, 2:5]
    return x, y, values


def build_regular_grid(x1, x2, y1, y2, nx, ny):
    if nx < 1 or ny < 1:
        raise ValueError("NX and NY must be positive integers")

    x_new = np.linspace(x1, x2, nx)
    y_new = np.linspace(y1, y2, ny)
    xx, yy = np.meshgrid(x_new, y_new, indexing="xy")
    return xx, yy


def griddata_linear_with_nearest_fill(x, y, values, xx, yy):
    points = np.column_stack((x, y))

    linear_values = []
    nearest_values = []

    for i in range(values.shape[1]):
        linear_i = griddata(points, values[:, i], (xx, yy), method="linear")
        nearest_i = griddata(points, values[:, i], (xx, yy), method="nearest")

        nan_mask = np.isnan(linear_i)
        if np.any(nan_mask):
            linear_i[nan_mask] = nearest_i[nan_mask]

        linear_values.append(linear_i)
        nearest_values.append(nearest_i)

    return np.stack(linear_values, axis=-1)


def write_medium_file(filename, xx, yy, values, fmt):
    output = np.column_stack(
        (
            xx.ravel(),
            yy.ravel(),
            values[:, :, 0].ravel(),
            values[:, :, 1].ravel(),
            values[:, :, 2].ravel(),
        )
    )
    np.savetxt(filename, output, fmt=fmt)


def main():
    x, y, values = read_medium_file(INPUT_FILE, skiprows=SKIPROWS)
    xx, yy = build_regular_grid(X1, X2, Y1, Y2, NX, NY)
    new_values = griddata_linear_with_nearest_fill(x, y, values, xx, yy)
    write_medium_file(OUTPUT_FILE, xx, yy, new_values, OUTPUT_FMT)

    print("Input file :", INPUT_FILE)
    print("Output file:", OUTPUT_FILE)
    print(f"Input range: x={x.min()} ~ {x.max()}, y={y.min()} ~ {y.max()}")
    print(f"New grid   : x={X1} ~ {X2}, NX={NX}")
    print(f"             y={Y1} ~ {Y2}, NY={NY}")
    print("Method     : scipy.interpolate.griddata linear + nearest fill")
    print(f"Points     : {NX * NY}")


if __name__ == "__main__":

    try:
        main()
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)
