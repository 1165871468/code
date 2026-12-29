"""生成共用震源时间函数，并从六列球坐标速度模型初始化正演和反演网格。"""
import shutil
import numpy as np
import time
from pathlib import Path
import generate_pulse
from spherical_profiles import read_grid, sample, stencil
from read_file import read_inversion_config3d

# 输入和输出路径
CONFIG_FILE = Path('../../Input/parameters_inversion3d.config')
FORWARD_DIR = Path('../../Output/Model/Forward')
INVERSION_DIR = Path('../../Output/Model/Inversion')
BATCH_SIZE = 10000
OUTPUT_FORMAT = '%.15e'  # 列之间显式留空格, 防止大数值粘连

# File_ini3d = "vel_obs3d.txt"
File_ini3d = "vel_ini3d.txt"
File_vel3d = "vel3d.txt"
File_per_vel3d = "per_vel3d.txt"

def grid_batches(config, batch_size):
    """分批生成 xyz, 内存不随完整反演网格节点数增长;"""
    nx, ny, nz = config.nx_inv, config.ny_inv, config.nz_inv
    lower = np.array([config.x1, config.y1, config.z1])
    step = (np.array([config.x2, config.y2, config.z2]) - lower) / (np.array([nx, ny, nz]) - 1)
    for start in range(0, nx * ny * nz, batch_size):
        ids = np.arange(start, min(start + batch_size, nx * ny * nz), dtype=np.int64)
        indices = np.column_stack((ids // (ny * nz), (ids // nz) % ny, ids % nz))
        yield lower + indices * step


def initialize(config_file, forward_dir, inversion_dir, batch_size=BATCH_SIZE):
    """初始化文件并返回正演、反演节点数; 会覆盖指定目录下同名输出;"""
    if isinstance(batch_size, bool) or not isinstance(batch_size, (int, np.integer)) or batch_size < 1:
        raise ValueError('batch_size must be a positive integer')

    config = read_inversion_config3d(config_file)
    bounds = np.array([config.x1, config.x2, config.y1, config.y2, config.z1, config.z2])

    if not np.isfinite(bounds).all():
        raise ValueError('model bounds must be finite')

    # read_file.py 已校验范围大小、节点数和 num_cores;
    forward_dir, inversion_dir = Path(forward_dir), Path(inversion_dir)

    if forward_dir.resolve() == inversion_dir.resolve():
        raise ValueError('forward and inversion directories must be different')

    source = forward_dir / File_ini3d
    axes, model = read_grid(source, 3)
    for axis, lo, hi, count in zip(axes, bounds[::2], bounds[1::2],
                                    (config.nx_for, config.ny_for, config.nz_for)):
        if len(axis) != count or not np.allclose(axis, np.linspace(lo, hi, count), rtol=0, atol=1e-8):
            raise ValueError(f"{source}: 正演网格范围、间距或节点数与配置不一致")
    coordinates = model[:, :3]
    inversion_dir.mkdir(parents=True, exist_ok=True)

    # 零扰动使用单个批次缓冲区, 避免创建整个模型大小的零数组;
    buffer = np.zeros((batch_size, 6))
    with (forward_dir / File_per_vel3d).open('w', encoding='utf-8') as fp:
        for start in range(0, len(model), batch_size):
            xyz = coordinates[start:start + batch_size]
            block = buffer[:len(xyz)]
            block[:, :3] = xyz
            np.savetxt(fp, block, fmt=OUTPUT_FORMAT)

    with (inversion_dir / File_ini3d).open('w', encoding='utf-8') as model_fp, \
         (inversion_dir / File_per_vel3d).open('w', encoding='utf-8') as perturbation_fp:
        for xyz in grid_batches(config, batch_size):
            block = buffer[:len(xyz)]
            block[:, :3] = xyz
            block[:, 3:] = 0.0
            np.savetxt(perturbation_fp, block, fmt=OUTPUT_FORMAT)
            indices, weights = stencil(axes, xyz)
            block[:, 3:] = sample(model[:, 3:], indices, weights)
            np.savetxt(model_fp, block, fmt=OUTPUT_FORMAT)

    shutil.copyfile(source, forward_dir / File_vel3d)
    shutil.copyfile(inversion_dir / File_ini3d, inversion_dir / File_vel3d)
    count = config.nx_inv * config.ny_inv * config.nz_inv

    print(f'Done: forward model nodes = {len(model)}, inversion nodes = {count}')
    print(f'Inversion grid: {config.nx_inv} x {config.ny_inv} x {config.nz_inv}')
    print(f'Forward output: {forward_dir.resolve()}')
    print(f'Inversion output: {inversion_dir.resolve()}')
    print('--------------------------------\n')
    return len(model), count


if __name__ == '__main__':
    dt, frequency = generate_pulse.main()

    print('\n--------------------------------')
    print(f'Dominant frequency: {frequency} Hz')
    print(f'Forward simulation time step: {dt} s')
    print(f'Initial forward model file: {File_ini3d}')
    initialize(CONFIG_FILE, FORWARD_DIR, INVERSION_DIR)
