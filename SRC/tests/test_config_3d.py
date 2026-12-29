"""Exercise the readers used by the solver, mesher, projection and plotting."""
from pathlib import Path
import runpy
import tempfile
import unittest


class ConfigTest(unittest.TestCase):
    def test_readers(self):
        root = Path(__file__).resolve().parents[2]
        readers = list((root / "SRC").glob("*/read_file.py"))
        readers += [root / "Plot/Model/read_file.py"]
        readers += list((root / "Src_inversion").glob("*/read_file.py"))
        readers += list(root.glob("Upd_3d_SFM4_native*/SRC/Upd_3d/read_file.py"))
        rows = ("106 107\n33 34\n0 1000\n2 2 2\n2 2 2\n2\n4\n5\n6000\n1\n"
                "0.8\n1\n0.05\n0.25\n0\n4\npythonx\n9\n")
        with tempfile.TemporaryDirectory() as tmp:
            config = Path(tmp) / "parameters_inversion3d.config"
            for path in readers:
                if not path.exists():
                    continue
                with self.subTest(reader=path):
                    read = runpy.run_path(str(path))["read_inversion_config3d"]
                    for extra, weights in [("", (1, 1, 1)), ("\nc: weights\n2 0 3 c: TT CS CT", (2, 0, 3))]:
                        config.write_text(rows + extra)
                        cfg = read(config)
                        self.assertEqual(cfg.joint_weights, weights)
                        self.assertEqual((cfg.inversion_method, cfg.python_command, cfg.num_cores,
                                          cfg.damping_factor), (4, "pythonx", 9, .25))
                    for bad in ("1 2", "0 0 0", "nan 1 1", "-1 1 1", "1 1 1 2", "inf 1 1"):
                        config.write_text(rows + bad)
                        with self.assertRaises(ValueError):
                            read(config)

    def test_smoothing_worker_count(self):
        root = Path(__file__).resolve().parents[2]
        read = runpy.run_path(str(root / "SRC/Sens/soomth_optimized.py"))["read_smoothing_parameters"]
        rows = ("106 107\n33 34\n0 1000\n2 2 2\n2 2 2\n2\n4\n5\n6000\n1\n"
                "0.8\n1\n0.05\n0.25\n0\n4\npythonx\n9\n").splitlines()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "config"
            for case in (rows[:4]+rows[5:], rows, rows+["2 1 1"]):
                path.write_text("\n".join(case))
                cfg = read(path)
                self.assertEqual((cfg.wavelength, cfg.num_cores), (6000, 9))
