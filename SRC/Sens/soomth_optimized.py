import os
import time
import sys
import numpy as np
from dataclasses import dataclass
from pathlib import Path
from scipy.interpolate import griddata
from scipy.signal import fftconvolve
from concurrent.futures import ProcessPoolExecutor, as_completed

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Model"))
from curved_section import read_sections


# ===================== User parameters =====================
FORWARD_KERNEL_TEMPLATE = "../../Output/Kernel/Kernel_vel_s{Ns}_r{Nr}.dat"
TARGET_KERNEL_TEMPLATE = "../../Output/Kernel/Kernel_soomth_s{Ns}_r{Nr}.dat"


CONFIG_FILE = "../../Input/parameters_inversion3d.config"
MESH_SUMMARY_FILE = "../../Output/Mesh/mesh_summary.txt"
ARRIVAL_FILE = "../../Input/arrival_p.txt"

OUTPUT_FMT = "%.15e %.15e %.15e"

# 并行进程数。None 表示自动使用配置文件中的 num_cores。
N_WORKERS = None

# 只处理前 N 条数据。None 表示全部处理。
MAX_TASKS = None

# 密网格加密倍数。
NUM_DENSE = 20

# 二维剖面基础网格节点数，独立于三维反演网格的 nx_inv、nz_inv。
PROFILE_NX = 5
PROFILE_NZ = 5

# 高斯平滑截断半径。原程序使用 10.0，但数值上通常 3.0 已足够。
THD_GAUSSIAN = 10.0
# ===========================================================

@dataclass
class SmoothingParameters:
    wavelength: float
    num_cores: int


def read_smoothing_parameters(filename):
    """第 19 行为联合权重，前 18 行位置不变。保留旧的 17 行输入。"""
    with Path(filename).open(encoding="utf-8") as file:
        rows = [line.split("c:", 1)[0].split() for line in file]
    rows = [row for row in rows if row]
    if len(rows) == 17:
        parameters = SmoothingParameters(float(rows[7][0]), int(rows[16][0]))
    else:
        from read_file import read_inversion_config3d
        config = read_inversion_config3d(filename)
        parameters = SmoothingParameters(config.wavelength, config.num_cores)
    if parameters.wavelength <= 0 or parameters.num_cores < 1:
        raise ValueError(f"{filename}: 主波长或核数无效")
    return parameters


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


def make_regular_grid(x_min, x_max, z_min, z_max, dx, dz):
    num_x = round((x_max - x_min) / dx)
    num_z = round((z_max - z_min) / dz)

    x = x_min + (np.arange(num_x) + 0.5) * dx
    z = z_min + (np.arange(num_z) + 0.5) * dz
    xx, zz = np.meshgrid(x, z, indexing="ij")

    grid = np.zeros((num_x * num_z, 3), dtype=float)
    grid[:, 0] = xx.ravel()
    grid[:, 1] = zz.ravel()
    return grid, num_x, num_z


def interpolate_kernel_to_target(array_ker_f, array_ker_t):
    source_points = array_ker_f[:, 0:2]
    source_values = array_ker_f[:, 2]
    target_points = array_ker_t[:, 0:2]

    linear_values = griddata(source_points, source_values, target_points, method="linear")

    bad = np.isnan(linear_values)
    if np.any(bad):
        linear_values[bad] = griddata(
            source_points, source_values, target_points[bad], method="nearest"
        )

    array_resampled = array_ker_t.copy()
    array_resampled[:, 2] = linear_values
    return array_resampled


def process_one_task(task):
    task_id, ns, nr, section, dx, dz, dd, thd = task
    x_max, z_min = section.width, -section.bottom
    grid, nx, nz = make_regular_grid(0., x_max, z_min, 0., dx, dz)
    mask = section.inside(grid[:, 0], -grid[:, 1]).reshape(nx, nz)
    raw = read_array(FORWARD_KERNEL_TEMPLATE.format(Ns=ns, Nr=nr), 3)[:, :3]
    if not np.isfinite(raw).all():
        raise ValueError(f"s{ns}_r{nr}: 核含无效数值")
    # C 核文件坐标保留三位小数。排除空气与 PML，只使用物理区采样。
    inside = section.inside(raw[:, 0], -raw[:, 1], tolerance=0.001)
    if inside.sum() < 3 or not mask.any():
        raise ValueError(f"s{ns}_r{nr}: 物理区域核采样不足")
    grid[mask.ravel()] = interpolate_kernel_to_target(raw[inside], grid[mask.ravel()])

    # 在笛卡尔平面按真实米距离平滑；用物理区掩膜做归一化，
    # 避免将被屏蔽的空气/PML 当作有效零值。
    bx, bz = min(nx-1, int(np.ceil(thd*dd/dx))), min(nz-1, int(np.ceil(thd*dd/dz)))
    rx, rz = np.arange(-bx, bx+1)*dx, np.arange(-bz, bz+1)*dz
    weights = np.exp(-4*((rx[:, None]/dd)**2 + (rz[None, :]/dd)**2))
    num = fftconvolve(grid[:, 2].reshape(nx, nz), weights, mode="same")
    den = fftconvolve(mask.astype(float), weights, mode="same")
    grid[mask.ravel(), 2] = num[mask] / den[mask]

    output_file = TARGET_KERNEL_TEMPLATE.format(Ns=ns, Nr=nr)
    Path(output_file).parent.mkdir(parents=True, exist_ok=True)
    # 保留完整规则网格供后续局部积分，区外行写零。
    np.savetxt(output_file, grid, fmt=OUTPUT_FMT)
    return task_id, ns, nr, output_file


def build_tasks(parameters, array_data, mesh_sizes):
    len_gaussian = parameters.wavelength / 1.0
    thd_gaussian = THD_GAUSSIAN

    if PROFILE_NX < 2 or PROFILE_NZ < 2 or NUM_DENSE < 1:
        raise ValueError("PROFILE_NX、PROFILE_NZ 必须至少为 2，NUM_DENSE 必须至少为 1")

    n_task = array_data.shape[0] if MAX_TASKS is None else min(MAX_TASKS, array_data.shape[0])

    tasks = []
    for i in range(n_task):
        id_ns = int(array_data[i, 0])
        id_nr = int(array_data[i, 1])
        pair = (id_ns, id_nr)
        if pair not in mesh_sizes:
            raise ValueError(f"mesh_summary.txt 缺少震源-台站对 {pair}")

        section = mesh_sizes[pair]
        dx = section.width / ((PROFILE_NX - 1)*NUM_DENSE)
        dz = section.bottom / ((PROFILE_NZ - 1)*NUM_DENSE)
        tasks.append((i, id_ns, id_nr, section, dx, dz, len_gaussian, thd_gaussian))
    return tasks


def main():
    t0 = time.time()

    parameters = read_smoothing_parameters(CONFIG_FILE)
    mesh_sizes = read_sections(MESH_SUMMARY_FILE)
    array_data = read_array(ARRIVAL_FILE, 3)
    tasks = build_tasks(parameters, array_data, mesh_sizes)

    n_workers = parameters.num_cores if N_WORKERS is None else N_WORKERS
    n_workers = max(1, min(int(n_workers), os.cpu_count() or 1, len(tasks)))

    print(f"Total tasks - smooth : {len(tasks)}")
    print(f"Workers     - smooth : {n_workers}")

    if n_workers == 1:
        for task in tasks:
            task_id, id_ns, id_nr, output_file = process_one_task(task)
            # print(f"[{task_id + 1}/{len(tasks)}] Ns={id_ns}, Nr={id_nr}, output={output_file}")
    else:
        with ProcessPoolExecutor(max_workers=n_workers) as executor:
            future_to_task = {executor.submit(process_one_task, task): task for task in tasks}
            done = 0
            for future in as_completed(future_to_task):
                done += 1
                task = future_to_task[future]
                try:
                    task_id, id_ns, id_nr, output_file = future.result()
                    # print(f"[{done}/{len(tasks)}] Ns={id_ns}, Nr={id_nr}, output={output_file}")
                except Exception as exc:
                    print(f"[{done}/{len(tasks)}] task_id={task[0]} failed: {exc}")
                    raise

    # print(f"Elapsed time: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
