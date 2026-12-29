"""Synthetic checks for independent TT, CS and CT solves and model fusion."""
import os
import sys
from unittest.mock import patch
import unittest

import numpy as np

from test_cs_3d import DoubleDifferenceCase


class JointTest(DoubleDifferenceCase):
    def setUp(self):
        super().setUp()
        inputs = self.root / "Input"
        self.inv = self.out / "Model/Inversion"
        self.forward = self.out / "Model/Forward/vel3d.txt"
        self.config = inputs / "parameters_inversion3d.config"
        rows = self.config.read_text().splitlines()
        rows[5], rows[6], rows[15] = "2", "2", "4"
        self.config.write_text("\n".join(rows) + "\n")
        np.savetxt(inputs / "source_3d.txt", [[106, 33, 100], [106, 33, 200]])
        np.savetxt(inputs / "receiver_3d.txt", [[106, 33, 0], [106, 34, 0]])
        np.savetxt(inputs / "arrival_p.txt", [[2, 2, 1], [1, 2, 1], [2, 1, 1], [1, 1, 1]])
        self.base = np.loadtxt(self.forward)
        self.base[:, 3] += np.arange(8)*100
        for path in (self.forward, self.inv / "vel3d.txt", self.inv / "vel_ini3d.txt"):
            np.savetxt(path, self.base)
        self.run_step("make", "-B", "-C", "Inver", "Inversion_joint_3d")

    def set_weights(self, text):
        rows = self.config.read_text().splitlines()[:18]
        self.config.write_text("\n".join(rows + [text + " c: TT CS CT"]) + "\n")

    def prepare(self, shifts):
        for i, shift in enumerate(shifts):
            tag = f"s{i//2+1}_r{i%2+1}"
            np.savetxt(self.out / f"Kernel/Kernel_inversion3d_{tag}.dat",
                       np.column_stack((self.base[:, :3], np.eye(8)[i])))
            for folder, lag in (("Obs/Receivers_obs", 0), ("Output/Receivers_syn", shift)):
                y = np.zeros(101)
                y[50+lag] = 1
                np.savetxt(self.root / folder / f"wave_{tag}.txt",
                           np.column_stack((np.arange(101)*.01, y, y)))
        result = self.run_step(sys.executable, "Source/time_diff_joint.py")
        self.assertEqual(result.stdout.count("accepted="), 1)
        self.run_step(sys.executable, "Sens/kernel_joint.py")

    def check_update(self, shifts, weights):
        self.prepare(shifts)
        if weights:
            self.set_weights(" ".join(map(str, weights)))
        self.run_step("./Inver/Inversion_joint_3d")
        x = np.array(shifts).reshape(2, 2)*.01
        changes = [x, x-x.mean(axis=1, keepdims=True), x-x.mean(axis=0, keepdims=True)]
        models = []
        for name, dx in zip(("tt", "cs", "ct"), changes):
            m = self.base.copy()
            m[:4, 3] *= 1-dx.ravel()
            np.testing.assert_allclose(np.loadtxt(self.inv / f"vel_{name}_001.txt"), m, atol=1e-9, rtol=0)
            models.append(m)
        expected = np.average(models, axis=0, weights=weights)
        for path in (self.inv / "vel_joint_001.txt", self.inv / "vel3d.txt", self.forward):
            np.testing.assert_allclose(np.loadtxt(path), expected, atol=1e-9, rtol=0)
        rms = [np.sqrt(np.mean(d*d)) for d in (x, np.diff(x, axis=1), np.diff(x, axis=0))]
        np.testing.assert_allclose(np.loadtxt(self.out / "Result/rms_joint.txt"), [0, *rms], atol=1e-13)

    def test_equal_weights(self):
        self.check_update([1, -2, 3, 2], None)

    def test_weighted_zero_cs(self):
        self.check_update([1, 1, -3, -3], [2, 1, 1])

    def test_all_zero(self):
        self.check_update([0]*4, None)

    def test_second_step_uses_first_average(self):
        self.prepare([1, -2, 3, 2])
        rows = self.config.read_text().splitlines()
        rows[11] = "2"
        self.config.write_text("\n".join(rows) + "\n")
        # Freeze synthetic traces and projected kernels, but run both real
        # measurement and assembly scripts again on the second iteration.
        for script in ("Model/extract_2d_slices_from_3d.py", "Sens/soomth_optimized.py",
                       "Sens/integral2d_to_inversion3d.py"):
            (self.src / script).write_text("")
        mpi = self.src / "mpirun"
        mpi.write_text("#!/bin/sh\ncp ../Output/Model/Forward/vel3d.txt ../forward_seen.txt\n")
        mpi.chmod(0o755)
        with patch.dict(os.environ, PATH=str(self.src) + os.pathsep + os.environ["PATH"]):
            result = self.run_step("./Inver/Inversion_joint_3d")
        self.assertEqual(result.stdout.count("Get_gradient: Update"), 1)
        first = np.loadtxt(self.inv / "vel_joint_001.txt")
        np.testing.assert_allclose(np.loadtxt(self.root / "forward_seen.txt"), first)
        for name in ("tt", "cs", "ct", "joint"):
            one = np.loadtxt(self.inv / f"vel_{name}_001.txt")[:, 3]
            two = np.loadtxt(self.inv / f"vel_{name}_002.txt")[:, 3]
            np.testing.assert_allclose(two, first[:, 3]*one/self.base[:, 3], rtol=1e-13)
        np.testing.assert_array_equal(np.loadtxt(self.out / "Result/rms_joint.txt")[:, 0], [0, 1])

    def test_invalid_inputs_preserve_models(self):
        self.prepare([1, -2, 3, 2])
        for invalid in ("1 2", "1 -1 1", "0 0 0", "nan 1 1", "1 1 1 1"):
            self.set_weights(invalid)
            self.run_step("./Inver/Inversion_joint_3d", fail=True)
        self.set_weights("1 1 1")
        (self.out / "Error/Error_dd_ct.txt").write_text("")
        self.run_step("./Inver/Inversion_joint_3d", fail=True)
        self.run_step(sys.executable, "Source/time_diff_joint.py", limit=1, fail=True)
        self.assertEqual((self.out / "Error/Error_dd_ct.txt").read_text(), "")
        for path in (self.inv / "vel3d.txt", self.forward):
            np.testing.assert_array_equal(np.loadtxt(path), self.base)
        self.assertFalse((self.inv / "vel_joint_001.txt").exists())


if __name__ == "__main__":
    unittest.main()
