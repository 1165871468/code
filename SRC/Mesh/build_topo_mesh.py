"""按大圆测线生成圆弧自由表面、直侧边和直底边的二维谱元网格。"""

import math
import sys
import time
import numpy as np
from pathlib import Path
from curved_section import RADIUS, CurvedSection
from read_file import read_forward_config


### Define the paths for the input and output files ###
CONFIG_FILE = Path('../../Input/parameters_forward.config')
HYBRID_FILE = Path('../../Input/parameters_hybrid.config')
LINE_FILE = Path('../../Output/Model/Profile2d/line.txt')
OUTPUT_DIR = Path('../../Output/Mesh')
### End of the paths for the input and output files ###


def build_mesh(section, nz, pmlx, pmlz, spacing, interface_z=None):
    """保留四节点连接关系和直角坐标 PML 的外边界。"""
    nx = section.nx
    xmax = section.width
    zbottom = section.bottom if interface_z is None else interface_z
    physical_x = np.linspace(0, xmax, nx + 1)
    x = np.r_[-np.arange(pmlx, 0, -1)*spacing, physical_x,
              xmax + np.arange(1, pmlx + 1)*spacing]
    surface = section.surface(x)
    t = np.linspace(0, 1, nz + 1)[:, None]
    z = (1-t)*surface[None, :] + t*zbottom
    if pmlz:
        bottom = zbottom + np.arange(1, pmlz + 1)[:, None]*spacing
        z = np.vstack((z, np.broadcast_to(bottom, (pmlz, x.size))))
    if not np.all(np.diff(x) > 0) or not np.all(np.diff(z, axis=0) > 0):
        raise ValueError('出现退化或倒置网格, 请检查坐标范围和单元数')
    grid = np.stack((np.broadcast_to(x, z.shape), z), axis=-1)
    nodes = grid.reshape(-1, 2)

    # 顺序与旧程序完全一致: [下一层右、下一层左、本层左、本层右] 
    ids = np.arange(1, nodes.shape[0] + 1).reshape(z.shape)
    elements = np.stack((ids[1:, 1:], ids[1:, :-1], ids[:-1, :-1], ids[:-1, 1:]), axis=-1).reshape(-1, 4)
    material = np.full((nz + pmlz, nx + 2 * pmlx), 2, dtype=int)
    material[:nz, pmlx:pmlx + nx] = 1
    return nodes, elements, material.ravel()

def write_mesh(path, nodes, elements, material):
    """物理区先写、PML 后写, 保留原始单元 ID; 坐标保留充分精度 """
    with Path(path).open('w', encoding='utf-8') as fp:
        fp.write(f'number of elements & nodes & ndime:\n{len(elements)} {len(nodes)} 2\ncoordinates\n')
        for index, (x, z) in enumerate(nodes, 1):
            fp.write(f'{index} {x:.17g} {z:.17g}\n')
        fp.write('End coordinates\nelements\n')
        for region in (1, 2):
            for index in np.flatnonzero(material == region):
                a, b, c, d = elements[index]
                fp.write(f'{index + 1} {a} {b} {c} {d} {region}\n')
        fp.write('End elements\n')

def read_mesh_parameters(path):
    params = read_forward_config(path)
    missing = [key for key in ('dis', 'Layx', 'Layz', 'model_size') if key not in params]

    if missing:
        raise ValueError(f'{path}: 缺少参数 {missing}; 模型长度、深度行可标注 // model_size')

    spacing = float(params['dis'])
    size = np.asarray(params['model_size'], dtype=float)
    if size.shape != (2,) or not np.isfinite(size).all() or (size <= 0).any():
        raise ValueError('model_size 必须为两个正数: 参考长度、模型深度')
    depth = float(size[1])
    if not np.isfinite(spacing) or spacing <= 0:
        raise ValueError('dis 必须为有限正数')
    layers = []
    for key in ('Layx', 'Layz'):
        value = float(params[key])
        if not np.isfinite(value) or value < 0 or value != int(value):
            raise ValueError(f'{key} 必须为非负整数')
        layers.append(int(value))
    if params.get('Pflag', 2) != 2:
        raise ValueError('弯曲剖面的 PML 材料编号为 2，请设置 Pflag = 2')
    if layers[0] < 2:
        raise ValueError('混合剖面要求 Layx 至少为 2，保留 SEM 侧边 PML')
    return spacing, depth, *layers

def covering_cells(length, spacing):
    """向上取整; 修正浮点运算使整倍数意外多出一层的情况 """
    count = max(1, math.ceil(length / spacing))
    if count > 1 and (count - 1) * spacing >= length:
        count -= 1
    if count * spacing < length:
        count += 1
    return count

def read_hybrid_parameters(path):
    keys = {'interface_z', 'fdm_dx', 'fdm_dz', 'fdm_order', 'exchange_rows',
            'fdm_pml_layers', 'pml_exchange_points', 'source_time_file', 'delta_file'}
    data = {}
    for number, line in enumerate(Path(path).read_text(encoding='utf-8').splitlines(), 1):
        content = line.split('#', 1)[0].strip()
        if not content:
            continue
        key, sep, value = (s.strip() for s in content.partition('='))
        if not sep or key not in keys or key in data:
            raise ValueError(f'{path}:{number}: unknown, repeated or malformed parameter: {key}')
        if key in {'source_time_file', 'delta_file'}:
            data[key] = value
        elif key in {'interface_z', 'fdm_dx', 'fdm_dz'}:
            data[key] = float(value)
        else:
            data[key] = int(value)
    if keys - data.keys():
        raise ValueError(f'{path}: missing {sorted(keys - data.keys())}')
    if any(not math.isfinite(data[k]) or data[k] <= 0 for k in ('interface_z','fdm_dx','fdm_dz')):
        raise ValueError(f'{path}: interface_z and FDM spacings must be finite and positive')
    order = data['fdm_order']
    if order not in range(2, 13, 2) or data['fdm_pml_layers'] < order:
        raise ValueError(f'{path}: use even fdm_order from 2 to 12 and at least fdm_order PML rows')
    if data['pml_exchange_points'] not in (2, 4):
        raise ValueError(f'{path}: pml_exchange_points must be 2 or 4')
    if data['exchange_rows'] == 0:
        data['exchange_rows'] = max(2*order, 5)
    if data['exchange_rows'] < max(order,5):
        raise ValueError(f'{path}: exchange_rows is below the minimum')
    return data


def generate_meshes(config_file, line_file, output_dir, hybrid_file=HYBRID_FILE):
    spacing, depth, pmlx, _ = read_mesh_parameters(config_file)
    hybrid = read_hybrid_parameters(hybrid_file)
    lines = np.loadtxt(line_file, ndmin=2)

    ### Check the validity of the line.txt file ###
    if lines.shape[0] == 0 or lines.shape[1] != 9 or not np.isfinite(lines).all():
        raise ValueError('line.txt 必须为非空、有限数值的九列数据')
    ids = lines[:, :2]
    if (ids < 1).any() or (ids != np.floor(ids)).any():
        raise ValueError('震源和台站编号必须是正整数')
    pairs = [(int(s), int(r)) for s, r in ids]
    if len(set(pairs)) != len(pairs):
        raise ValueError('line.txt 存在重复震源—台站编号, 会导致输出文件重名')
    if (lines[:, 8] <= 0).any():
        raise ValueError('测线长度必须大于零')
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    summary, hybrid_grids = [], []
    planned = []
    for row, (source_id, receiver_id) in zip(lines, pairs):
        ### Get the parameters for the mesh ###
        length = float(row[8])
        chord = 2*RADIUS*np.sin(length/(2*RADIUS))
        nx = covering_cells(chord, spacing)
        section = CurvedSection(length, depth, nx)
        width, bottom = section.width, section.bottom
        interface = hybrid['interface_z']
        if not 0 < interface < bottom:
            raise ValueError(f'{(source_id, receiver_id)}: interface_z must lie above the model bottom')
        order, rows = hybrid['fdm_order'], hybrid['exchange_rows']
        fdx = max(order, covering_cells(width, hybrid['fdm_dx']))
        fdz = max(order, covering_cells(bottom-interface, hybrid['fdm_dz']))
        dx, dz = width/fdx, (bottom-interface)/fdz
        layers = max(hybrid['fdm_pml_layers'], order, covering_cells(pmlx*spacing, dx))
        if interface-rows*dz <= float(section.surface(0)):
            raise ValueError(f'{(source_id, receiver_id)}: the FDM overlap reaches the curved free surface')
        hybrid_grids.append((source_id, receiver_id, interface, dx, dz,
                             fdx, fdz, rows, order, layers, hybrid['pml_exchange_points']))
        planned.append((source_id, receiver_id, section))
    for source_id, receiver_id, section in planned:
        length, width, bottom, nx = section.length, section.width, section.bottom, section.nx
        # Keep the full Cartesian bottom in mesh_summary for smoothing and inversion.
        sem_nz = covering_cells(interface, spacing)
        nodes, elements, material = build_mesh(section, sem_nz, pmlx, 0, spacing, interface)
        suffix = f's{source_id}_r{receiver_id}'
        mesh_file = output_dir / f'Mesh_{suffix}.txt'
        write_mesh(mesh_file, nodes, elements, material)
        summary.append((source_id, receiver_id, length, width, bottom, nx, sem_nz,
                        width/nx, interface/sem_nz, pmlx, 0, len(nodes), len(elements), depth))
        print(f'{mesh_file.name}: arc={length:.3f}, chord={width:.3f}, '
              f'interface={interface:.3f}, bottom={bottom:.3f}, SEM cells={nx} x {sem_nz}')
    header = ('source_id receiver_id line_length model_length depth nx nz dx dz '
              'pml_x pml_z num_nodes num_elements radial_depth')
    np.savetxt(output_dir / 'mesh_summary.txt', np.asarray(summary), header=header,
               fmt=['%d', '%d', '%.17g', '%.17g', '%.17g', '%d', '%d',
                    '%.17g', '%.17g', '%d', '%d', '%d', '%d', '%.17g'])
    np.savetxt(output_dir / 'hybrid_grid.txt', np.asarray(hybrid_grids),
               fmt=['%d', '%d', '%.17g', '%.17g', '%.17g'] + ['%d']*6)
    print(f'Done: {len(summary)} meshes in {output_dir.resolve()}')
    return summary

if __name__ == '__main__':
    print("\n--------------------------------")
    print("Building topography mesh: \n")

    generate_meshes(CONFIG_FILE, LINE_FILE, OUTPUT_DIR)

    print("--------------------------------\n")