"""Geometry shared by the Cartesian solver and spherical inversion."""
from dataclasses import dataclass

import numpy as np

from spherical_profiles import RADIUS, profile_points


@dataclass(frozen=True)
class CurvedSection:
    length: float          # reference-surface great-circle arc, m
    depth: float           # nominal radial model depth, m
    nx: int                # number of Cartesian columns between the end points

    def __post_init__(self):
        if not (0 < self.length < np.pi * RADIUS and 0 < self.depth < RADIUS and self.nx >= 1):
            raise ValueError("无效的弧长、径向深度或水平单元数")
        if self.half_width >= RADIUS - self.depth:
            raise ValueError("该测线过宽或模型过深，无法用保留直 PML 的局部大圆剖面建网")

    @property
    def half_width(self):
        return RADIUS * np.sin(self.length / (2 * RADIUS))

    @property
    def width(self):
        return 2 * self.half_width

    @property
    def bottom(self):
        r = RADIUS - self.depth
        a = self.half_width
        return self.depth + a*a / (r + np.sqrt((r-a)*(r+a)))

    def surface(self, x):
        """Actual SEM surface: chords through nodes on the exact circle."""
        axis = np.linspace(0, self.width, self.nx + 1)
        u = axis - self.half_width
        z = u*u / (RADIUS + np.sqrt((RADIUS-u)*(RADIUS+u)))
        return np.interp(x, axis, z)

    def to_cartesian(self, s, depth):
        """Reference arc and radial depth to Update's x, down-positive z."""
        phi = (np.asarray(s) - self.length / 2) / RADIUS
        r = RADIUS - np.asarray(depth)
        return self.half_width + r*np.sin(phi), depth + 2*r*np.sin(phi/2)**2

    def to_arc_depth(self, x, z):
        """Inverse transform; no clipping until assigning model coordinates."""
        u = np.asarray(x) - self.half_width
        z = np.asarray(z)
        r = np.hypot(u, RADIUS-z)
        s = self.length / 2 + RADIUS*np.arctan2(u, RADIUS-z)
        depth = (z*(2*RADIUS-z) - u*u) / (RADIUS+r)
        return s, depth

    def inside(self, x, z, tolerance=0.):
        return ((x >= -tolerance) & (x <= self.width+tolerance)
                & (z >= self.surface(x)-tolerance) & (z <= self.bottom+tolerance))

    def model_points(self, line, x, z):
        """Constant extension in the small Cartesian strips outside (s, depth)."""
        s, d = self.to_arc_depth(x, z)
        _, points = profile_points(line, np.clip(s, 0, self.length), np.clip(d, 0, self.depth))
        return points


def read_sections(path):
    """Read curved mesh_summary.txt; reject a legacy flat mesh summary."""
    rows = np.loadtxt(path, ndmin=2)
    if rows.shape[1] != 14 or len(rows) == 0 or not np.isfinite(rows).all():
        raise ValueError(f"{path}: 请先生成弯曲剖面的 14 列 mesh_summary.txt")
    sections = {}
    for ns, nr, length, width, bottom, nx, *rest in rows:
        pair = (int(ns), int(nr))
        if min(pair) < 1 or pair != (ns, nr) or pair in sections or nx != int(nx):
            raise ValueError(f"{path}: 编号重复或网格信息无效：{pair}")
        section = CurvedSection(length, rest[-1], int(nx))
        if not np.allclose((width, bottom), (section.width, section.bottom), rtol=0, atol=1e-7):
            raise ValueError(f"{path}: {pair} 的笛卡尔边界与弯曲几何不一致")
        sections[pair] = section
    return sections
