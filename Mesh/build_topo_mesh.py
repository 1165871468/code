"""生成正弦地形、左右及底部 PML 和四节点二维网格（仅依赖 NumPy）。

运行：python build_topo_mesh.py
参数集中在下方；坐标单位为 m，z 轴向下为正。
物理区顶面 z = Z_TOP - AMPLITUDE * sin(HALF_WAVES * pi * fraction)。
左右 PML 延续边界地形，底部 PML 使用固定层厚，无顶部 PML。
Mesh_test.txt 保留原脚本节点编号、连接顺序、材料分组和文本格式。
中间节点表按 x 优先、z 次序排列；网格文件节点按 z 层优先排列。
"""
from pathlib import Path

import numpy as np

# ---------------------------- 用户参数 ----------------------------
NX = 100                       # 物理区水平单元数，不是节点数
NZ = 20                        # 物理区垂向单元数
PML_LAYERS = 5                  # 左、右、底部各增加的单元层数，可为 0
X_MIN, X_MAX = 0.0, 200000.0
Z_TOP, Z_BOTTOM = 0.0, 40000.0
AMPLITUDE = 0.0                 # 地形振幅；正弦为正时顶面向上凸起
HALF_WAVES = 6                  # 整段水平范围内的半波数；6 表示 3 个周期
OUTPUT_DIR = Path('.')          # 相对于运行时工作目录
WRITE_INTERMEDIATE = False      # 保留原脚本的三个中间文件
# -----------------------------------------------------------------


def build_mesh(nx, nz, pml, xmin, xmax, ztop, zbottom, amplitude, half_waves):
    """返回节点坐标、1 起始的连接表、材料号及 x 优先的中间节点表。"""
    for name, value, minimum in [('nx', nx, 1), ('nz', nz, 1), ('pml', pml, 0)]:
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
            raise ValueError(f'{name} 必须是 >= {minimum} 的整数')
    values = [xmin, xmax, ztop, zbottom, amplitude, half_waves]
    if not np.isfinite(values).all() or xmax <= xmin or zbottom <= ztop:
        raise ValueError('坐标及地形参数必须有限，且 xmax > xmin、zbottom > ztop')
    if amplitude < 0 or half_waves < 0 or amplitude >= zbottom - ztop:
        raise ValueError('振幅和半波数须非负，振幅须小于物理区厚度')

    dx = (xmax - xmin) / nx
    dz = (zbottom - ztop) / nz
    x = xmin + np.arange(-pml, nx + pml + 1) * dx
    fraction = np.clip((x - xmin) / (xmax - xmin), 0.0, 1.0)
    surface = ztop - amplitude * np.sin(half_waves * np.pi * fraction)

    # 每列物理区均分为 nz 层，顶面贴合地形、底面固定为 zbottom。
    t = np.linspace(0.0, 1.0, nz + 1)[:, None]
    z = (1.0 - t) * surface[None, :] + t * zbottom
    if pml:
        bottom = zbottom + np.arange(1, pml + 1)[:, None] * dz
        z = np.vstack((z, np.broadcast_to(bottom, (pml, x.size))))
    if not np.all(np.diff(x) > 0) or not np.all(np.diff(z, axis=0) > 0):
        raise ValueError('出现退化或倒置网格，请检查坐标范围和单元数')
    grid = np.stack((np.broadcast_to(x, z.shape), z), axis=-1)
    nodes = grid.reshape(-1, 2)

    # 顺序与旧程序完全一致：[下一层右、下一层左、本层左、本层右]。
    ids = np.arange(1, nodes.shape[0] + 1).reshape(z.shape)
    elements = np.stack((ids[1:, 1:], ids[1:, :-1], ids[:-1, :-1], ids[:-1, 1:]), axis=-1).reshape(-1, 4)
    material = np.full((nz + pml, nx + 2 * pml), 2, dtype=int)
    material[:nz, pml:pml + nx] = 1
    return nodes, elements, material.ravel(), grid.transpose(1, 0, 2).reshape(-1, 2)


def write_mesh(path, nodes, elements, material):
    """物理区先写、PML 后写，保留原始单元 ID；坐标保留充分精度。"""
    with Path(path).open('w', encoding='utf-8') as fp:
        fp.write(f'number of elements & nodes & ndime:\n{len(elements)} {len(nodes)} 2\ncoordinates\n')
        for index, (x, z) in enumerate(nodes, 1):
            fp.write(f'{index} {x:.15g} {z:.15g}\n')
        fp.write('End coordinates\nelements\n')
        for region in (1, 2):
            for index in np.flatnonzero(material == region):
                a, b, c, d = elements[index]
                fp.write(f'{index + 1} {a} {b} {c} {d} {region}\n')
        fp.write('End elements\n')


def main():
    nodes, elements, material, profile = build_mesh(
        NX, NZ, PML_LAYERS, X_MIN, X_MAX, Z_TOP, Z_BOTTOM, AMPLITUDE, HALF_WAVES)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    mesh_file = OUTPUT_DIR / 'Mesh_test.txt'
    write_mesh(mesh_file, nodes, elements, material)

    if WRITE_INTERMEDIATE:
        # topo3.txt 保留旧定义：振幅 * sin(...) + 振幅，并非最终顶面 z。
        x = np.linspace(X_MIN, X_MAX, 1001)
        height = AMPLITUDE * (np.sin(HALF_WAVES * np.pi * (x - X_MIN) / (X_MAX - X_MIN)) + 1.0)
        np.savetxt(OUTPUT_DIR / 'topo3.txt', np.column_stack((x, height)), fmt='%.15g')
        np.savetxt(OUTPUT_DIR / 'topo_resple1.txt', profile, fmt='%.15g')
        np.savetxt(OUTPUT_DIR / 'topo_resple.txt', np.column_stack((profile[:, 0], Z_BOTTOM - profile[:, 1])), fmt='%.15g')

    print(f'Done: {mesh_file.resolve()}')
    print(f'Nodes: {len(nodes)}, elements: {len(elements)}')
    print(f'Physical: {np.count_nonzero(material == 1)}, PML: {np.count_nonzero(material == 2)}')


if __name__ == '__main__':
    main()
