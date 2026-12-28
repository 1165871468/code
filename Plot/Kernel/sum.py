import time
import math
import numpy as np
from pathlib import Path

def read_array(filename, min_cols):
    filename = Path(filename)
    if not filename.exists():
        raise FileNotFoundError(f"cannot open this file -- {filename}")

    data = np.loadtxt(filename)
    if data.ndim == 1:
        data = data.reshape(1, -1)

    if data.shape[1] < min_cols:
        raise ValueError(f"{filename} must contain at least {min_cols} columns")

    return data

if __name__ == "__main__":

    num_ns = 20
    num_nr = 20

    file_path = "../../Output/Kernel/"
    output_path = "./"
    output_filename = "sum.dat"

    st_ns = [4, 6]
    st_nr = [5, 5]

    for i in range(0, 2):
        filename = f"{file_path}Kernel_vel_s{st_ns[i]}_r{st_nr[i]}.dat"

        if not Path(filename).exists():
            print(f"cannot open this file -- {filename}")
            exit(-1)

        data = read_array(filename, 3)

        if i == 0:
            sum = data
        else:
            sum[:, 2] -= data[:, 2]


    np.savetxt(f"{output_path}{output_filename}", sum, fmt="%.15e")

    print(f"save to {output_path}{output_filename}")


