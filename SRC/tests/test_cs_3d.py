"""在临时目录测试从合成脉冲到 3D CS-DD 模型更新，不需要 MPI 或用户数据。"""
from itertools import combinations, product
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

SRC = Path(__file__).resolve().parents[1]


class DoubleDifferenceCase(unittest.TestCase):
    limit_key = "CS_MAX_RECEIVER_DISTANCE_M"

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.src = self.root / "SRC"
        self.out = self.root / "Output"
        for folder in ("Source", "Sens", "Model", "Inver"):
            shutil.copytree(SRC / folder, self.src / folder, ignore=shutil.ignore_patterns("*.o", "__pycache__"))
        for folder in ("Input", "Obs/Receivers_obs", "Output/Receivers_syn", "Output/Kernel",
                       "Output/Model/Forward", "Output/Model/Inversion", "Output/Result"):
            (self.root / folder).mkdir(parents=True)
        inputs = self.root / "Input"
        (inputs / "parameters_inversion3d.config").write_text(
            "106 107\n33 34\n0 1000\n2 2 2\n2 2 2\n1\n4\n5\n6000\n1\n0.8\n1\n0.05\n0\n0\n2\npythonx\n1\n")
        np.savetxt(inputs / "receiver_3d.txt", [[106.5, 33+i*0.2, 0] for i in range(4)])
        np.savetxt(inputs / "arrival_p.txt", [[1, i, 1] for i in (4, 2, 3, 1)])
        grid = list(product((106, 107), (33, 34), (0, 1000)))
        model = np.column_stack((grid, np.tile([6000, 3500, 2600], (8, 1))))
        for path in ("Forward/vel3d.txt", "Inversion/vel3d.txt", "Inversion/vel_ini3d.txt"):
            np.savetxt(self.out / "Model" / path, model)
        for i in range(4):
            np.savetxt(self.out / f"Kernel/Kernel_inversion3d_s1_r{i+1}.dat",
                       np.column_stack((grid, np.eye(8)[i])))
        self.dd = self.out / "Error/Error_dd_cs.txt"
        self.matrix = self.out / "Model/Inversion/Sensitivity_in_cs.dat"

    def run_step(self, *args, limit=None, fail=False):
        env = os.environ.copy()
        env.pop(self.limit_key, None)
        if limit is not None:
            env[self.limit_key] = str(limit)
        result = subprocess.run(args, cwd=self.src, env=env, capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode != 0, fail, result.stdout + result.stderr)
        return result


class CommonSourceTest(DoubleDifferenceCase):
    def waveforms(self, shifts):
        t = np.arange(101)*0.01
        for i, shift in enumerate(shifts, 1):
            for folder, index in [("Obs/Receivers_obs", 50), ("Output/Receivers_syn", 50+shift)]:
                y = np.zeros_like(t)
                y[index] = 1.
                np.savetxt(self.root / folder / f"wave_s1_r{i}.txt", np.column_stack((t, y, y)))

    def test_pair_order_sign_and_update(self):
        self.run_step("make", "-B", "-C", "Inver", "Inversion_cs_3d")
        shifts = np.array([1, -1, 3, -3])
        self.waveforms(shifts)
        self.run_step(sys.executable, "Source/time_diff_cs.py")
        self.run_step(sys.executable, "Sens/kernel_cs.py")
        pairs = np.loadtxt(self.dd)
        D = np.array([np.eye(4)[i]-np.eye(4)[j] for i, j in combinations(range(4), 2)])
        np.testing.assert_equal(pairs[:, 1:3], list(combinations(range(1, 5), 2)))
        np.testing.assert_allclose(pairs[:, 3], -D @ shifts * .01, atol=1e-14)
        A = np.loadtxt(self.matrix).reshape(6, 8)
        np.testing.assert_allclose(A, D @ np.eye(4, 8))
        self.run_step("./Inver/Inversion_cs_3d")
        dx = np.loadtxt(self.out / "Result/vel_per_in1.txt")
        np.testing.assert_allclose(A @ dx, -pairs[:, 3], atol=1e-10)
        vp = np.loadtxt(self.out / "Model/Forward/vel3d.txt")[:, 3]
        np.testing.assert_allclose(vp, 6000*(1-dx))
        self.waveforms(shifts + 4)
        self.run_step(sys.executable, "Source/time_diff_cs.py")
        np.testing.assert_allclose(np.loadtxt(self.dd), pairs, atol=1e-14)
        self.waveforms([2]*4)
        self.run_step(sys.executable, "Source/time_diff_cs.py")
        self.run_step(sys.executable, "Sens/kernel_cs.py")
        self.assertIn("Zero residual", self.run_step("./Inver/Inversion_cs_3d").stdout)
        np.testing.assert_equal(vp, np.loadtxt(self.out / "Model/Forward/vel3d.txt")[:, 3])
        with self.matrix.open("a") as f:
            f.write("1\n")
        self.run_step("./Inver/Inversion_cs_3d", fail=True)

    def test_station_distance_and_empty_selection(self):
        self.waveforms([0, 1, 2, 3])
        self.run_step(sys.executable, "Source/time_diff_cs.py", limit=25000)
        np.testing.assert_equal(np.loadtxt(self.dd)[:, 1:3], [[1, 2], [2, 3], [3, 4]])
        self.run_step(sys.executable, "Source/time_diff_cs.py", limit=20000, fail=True)
        self.assertEqual(self.dd.read_text(), "")

    def test_sources_and_quality_control(self):
        self.waveforms([0, 1, 2, 3])
        config = self.root / "Input/parameters_inversion3d.config"
        rows = config.read_text().splitlines()
        rows[5] = "2"
        config.write_text("\n".join(rows) + "\n")
        for folder in ("Obs/Receivers_obs", "Output/Receivers_syn"):
            for i in (1, 2):
                shutil.copy(self.root / folder / f"wave_s1_r{i}.txt",
                            self.root / folder / f"wave_s2_r{i}.txt")
        # 震源 1 的台站 3 无信号，震源 2 仅有两条记录。
        path = self.out / "Receivers_syn/wave_s1_r3.txt"
        trace = np.loadtxt(path)
        trace[:, 1:] = 0
        np.savetxt(path, trace)
        with (self.root / "Input/arrival_p.txt").open("a") as f:
            f.write("2 2 1\n2 1 1\n")
        self.run_step(sys.executable, "Source/time_diff_cs.py")
        np.testing.assert_equal(np.loadtxt(self.dd)[:, :3],
                                [[1, 1, 2], [1, 1, 4], [1, 2, 4], [2, 1, 2]])
        with (self.root / "Input/arrival_p.txt").open("a") as f:
            f.write("2 1 1\n")
        self.run_step(sys.executable, "Source/time_diff_cs.py", fail=True)
        self.assertEqual(self.dd.read_text(), "")


if __name__ == "__main__":
    unittest.main()
