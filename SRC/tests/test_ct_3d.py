"""共台站双差测试，使用四个震源和两个台站，不依赖外部波形。"""
from itertools import combinations
import sys
import unittest

import numpy as np

from test_cs_3d import DoubleDifferenceCase


class CommonStationTest(DoubleDifferenceCase):
    limit_key = "CT_MAX_SOURCE_DISTANCE_M"

    def setUp(self):
        super().setUp()
        inputs = self.root / "Input"
        config = inputs / "parameters_inversion3d.config"
        rows = config.read_text().splitlines()
        rows[5], rows[6], rows[15] = "4", "2", "3"
        config.write_text("\n".join(rows) + "\n")
        np.savetxt(inputs / "source_3d.txt", [[106.5, 33.5, z] for z in (100, 200, 400, 800)])
        np.savetxt(inputs / "receiver_3d.txt", [[106.5, 33.3, 0], [106.5, 33.7, 0]])
        np.savetxt(inputs / "arrival_p.txt", [[s, r, 1] for s in (3, 1, 4, 2) for r in (2, 1)])
        grid = np.loadtxt(self.out / "Model/Inversion/vel3d.txt")[:, :3]
        for r in range(1, 3):
            for s in range(1, 5):
                k = np.eye(8)[4*(r-1)+s-1]
                np.savetxt(self.out / f"Kernel/Kernel_inversion3d_s{s}_r{r}.dat",
                           np.column_stack((grid, k)))
        self.dd = self.out / "Error/Error_dd_ct.txt"
        self.matrix = self.out / "Model/Inversion/Sensitivity_in_ct.dat"

    def measure(self, shifts, **kwargs):
        t = np.arange(101)*.01
        for r, group in enumerate(shifts, 1):
            for s, shift in enumerate(group, 1):
                for folder, lag in (("Obs/Receivers_obs", 0), ("Output/Receivers_syn", shift)):
                    y = np.zeros_like(t)
                    if lag is not None:
                        y[50+lag] = 1
                    np.savetxt(self.root / folder / f"wave_s{s}_r{r}.txt", np.column_stack((t, y, y)))
        self.run_step(sys.executable, "Source/time_diff_ct.py", **kwargs)

    def test_sign_order_station_offset_and_update(self):
        self.run_step("make", "-B", "-C", "Inver", "Inversion_ct_3d")
        shifts = np.array([[1, -1, 3, -3], [2, 1, -2, -1]])
        self.measure(shifts)
        self.run_step(sys.executable, "Sens/kernel_ct.py")
        pairs = np.loadtxt(self.dd)
        expected = [[a, b, r] for r in (1, 2) for a, b in combinations(range(1, 5), 2)]
        np.testing.assert_array_equal(pairs[:, :3], expected)
        D = np.zeros((12, 8))
        for i, (a, b, r) in enumerate(expected):
            D[i, 4*(r-1)+a-1] = 1
            D[i, 4*(r-1)+b-1] = -1
        np.testing.assert_allclose(pairs[:, 3], -D @ shifts.ravel()*.01, atol=1e-14)
        np.testing.assert_array_equal(np.loadtxt(self.matrix).reshape(12, 8), D)
        self.run_step("./Inver/Inversion_ct_3d")
        dx = np.loadtxt(self.out / "Result/vel_per_in1.txt")
        np.testing.assert_allclose(D @ dx, -pairs[:, 3], atol=1e-10)
        self.measure(shifts + np.array([[5], [-4]]))
        np.testing.assert_allclose(np.loadtxt(self.dd), pairs, atol=1e-14)
        self.measure([[2]*4, [-1]*4])
        self.run_step(sys.executable, "Sens/kernel_ct.py")
        self.assertIn("Zero residual", self.run_step("./Inver/Inversion_ct_3d").stdout)

    def test_depth_filter_and_no_cross_station_pairs(self):
        shifts = [[0, 1, 2, 3], [None, 2, 3, None]]
        self.measure(shifts, limit=250)
        np.testing.assert_array_equal(np.loadtxt(self.dd)[:, :3], [[1, 2, 1], [2, 3, 1], [2, 3, 2]])
        self.measure(shifts, limit=50, fail=True)
        self.assertEqual(self.dd.read_text(), "")
        self.measure([[0, None, None, None], [None, 1, None, None]], fail=True)
        self.assertEqual(self.dd.read_text(), "")

    def test_reject_wrong_kernel_order_and_stale_residual(self):
        self.measure([[1, 2, 3, 4], [0]*4])
        original = self.dd.read_text()
        self.dd.write_text("1 2 1 5.0\n")
        self.run_step(sys.executable, "Sens/kernel_ct.py", fail=True)
        self.dd.write_text(original)
        path = self.out / "Kernel/Kernel_inversion3d_s2_r1.dat"
        np.savetxt(path, np.loadtxt(path)[::-1])
        self.run_step(sys.executable, "Sens/kernel_ct.py", fail=True)


if __name__ == "__main__":
    unittest.main()
