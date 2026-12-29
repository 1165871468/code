"""Independent numerical checks of the shared three-dimensional solver."""
import os
import re
from unittest.mock import patch
import numpy as np
from test_cs_3d import DoubleDifferenceCase


class SolverTest(DoubleDifferenceCase):
    def setUp(self):
        super().setUp()
        self.run_step("make", "-B", "-C", "Inver", "Inversion_tt_3d")
        self.config = self.root / "Input/parameters_inversion3d.config"
        self.errors = self.out / "Error"
        self.errors.mkdir()

    def solve(self, A, b, damping=0., limit=.05):
        rows = self.config.read_text().splitlines()
        rows[12], rows[13], rows[15] = str(limit), str(damping), "1"
        self.config.write_text("\n".join(rows)+"\n")
        records = "".join(f"1 {i} {-v:.17g} 1\n" for i, v in enumerate(b, 1))
        (self.errors / "Error.txt").write_text(records)
        (self.errors / "Error_1.txt").write_text(records+"1 4 99 0\n")
        np.savetxt(self.out / "Model/Inversion/Sensitivity_in_tt.dat", A)
        result = self.run_step("./Inver/Inversion_tt_3d")
        self.warnings = result.stderr
        return result.stdout

    def test_corrected_ratio_and_analytic_option(self):
        # After one step the objective ratio lies between 0.01 and 0.01001.
        c = 1 - 2*.010005
        q = (1+np.sqrt(1-c*c))/c
        A = np.eye(2, 8)
        A[1, 1] = np.sqrt(q)
        b = np.array([.01, .01])
        with patch.dict(os.environ):
            os.environ.pop("CG_SOLVER", None)
            log = self.solve(A, b)
            self.assertIn("CG solver = appendix", log)
            self.assertIn("CG steps=1 ", log)
            x = np.loadtxt(self.out / "Result/vel_per_in1.txt")
            self.assertAlmostEqual(np.linalg.norm(A@x-b)**2/(b@b), .010005, places=13)
            os.environ["CG_SOLVER"] = "analytic"
            log = self.solve(A, b)
            self.assertIn("CG solver = analytic", log)
            self.assertIn("CG steps=2 ", log)
            x = np.loadtxt(self.out / "Result/vel_per_in1.txt")
            np.testing.assert_allclose(A@x, b, atol=1e-14)

    def test_appendix_reduction_and_warning(self):
        # A3 gives 1; damping makes f2=3*f1. A6 reduces the step to 1/4.
        with patch.dict(os.environ, CG_SOLVER="appendix"):
            log = self.solve(np.eye(1, 8), [.04], damping=3)
        self.assertIn("CG steps=1 ", log)
        self.assertIn("Warning: CG trial f2 > f1", self.warnings)
        self.assertIn("A6-A9 1 times", self.warnings)
        self.assertAlmostEqual(np.loadtxt(self.out / "Result/vel_per_in1.txt")[0], .01)

    def test_nonpositive_curvature_warning(self):
        check = self.src / "curvature_check.c"
        check.write_text(r"""
#define SELECTED_MODE tt_mode
#define main inversion_main
#include "Inver/Inversion_3d.c"
#undef main
int main(void) {
    return CG_fitted_step(2, 1, -1, 1) != 0 ||
           CG_fitted_step(3, 1, -1, 1) != 0;
}
""")
        objects = [f"Inver/Inversion_{m}_3d.o" for m in ("tt", "cs", "t", "joint")]
        self.run_step("gcc", "-O3", str(check), *objects, "-lm", "-o", "curvature_check")
        result = self.run_step("./curvature_check")
        self.assertEqual(result.stderr.count("Warning: CG non-positive"), 2)

    def test_damped_reference(self):
        A = np.eye(3, 8)
        A[0, 1] = .4
        A[2, 4] = -.7
        b = np.array([.03, -.04, .0])
        self.solve(A, b, damping=2)
        dx = np.loadtxt(self.out / "Result/vel_per_in1.txt")
        expected = np.linalg.solve(A.T @ A + 2*np.eye(8), A.T @ b)
        np.testing.assert_allclose(dx, expected, atol=1e-12)
        np.testing.assert_allclose(np.loadtxt(self.out / "Result/rms_tt.txt"),
                                   [0, np.sqrt(np.mean(b*b))], rtol=1e-14)

    def test_rank_deficient_inconsistent(self):
        A = np.zeros((3, 8))
        A[:, :2] = [[1, 0], [0, 2], [1, 2]]
        b = np.array([.01, -.02, .03])
        self.solve(A, b)
        dx = np.loadtxt(self.out / "Result/vel_per_in1.txt")
        np.testing.assert_allclose(dx, np.linalg.lstsq(A, b, rcond=None)[0], atol=1e-11)

    def test_adaptive_damping(self):
        A = np.eye(3, 8)
        b = np.array([.1, -.03, .2])
        log = self.solve(A, b, limit=.01)
        damping = float(re.search(r"damping=([^; ]+)", log)[1])
        dx = np.loadtxt(self.out / "Result/vel_per_in1.txt")
        self.assertLessEqual(max(abs(dx)), .01)
        np.testing.assert_allclose(dx, A.T @ b / (1+damping), rtol=1e-12)

    def test_zero_gradient_nonzero_rms(self):
        self.solve(np.zeros((2, 8)), [.03, -.04])
        np.testing.assert_array_equal(np.loadtxt(self.out / "Model/Inversion/vel3d.txt")[:, 3], 6000)
        np.testing.assert_allclose(np.loadtxt(self.out / "Result/rms_tt.txt"), [0, .05/np.sqrt(2)])

    def test_rms_extreme_scales_without_updates(self):
        for scale in (1e-200, 1e200):
            self.solve(np.eye(2, 8), [3*scale, -4*scale], limit=0)
            rms = np.loadtxt(self.out / "Result/rms_tt.txt")[1]
            self.assertAlmostEqual(rms/scale, 5/np.sqrt(2), places=14)

    def test_gradient_by_central_difference(self):
        # Compile the actual static gradient routine in a test translation unit.
        check = self.src / "gradient_check.c"
        check.write_text(r"""
#define SELECTED_MODE tt_mode
#define main inversion_main
#include "Inver/Inversion_3d.c"
#undef main
int main(void) {
    double G[] = {1.2,.1,2.4,-.7,.04,.82,2,.02,-.4,1.1,.38,-.09};
    double b[] = {.2,.35,-.82}, x[] = {.3,-.1,.01,.07}, p[] = {-.32,.44,.7,-.14};
    double g[4], y[4], z[4], tmp[4];
    for (int i=0; i<2; i++) {
        double lambda=i*2.6, h=1e-5;
        Objective_gradient(3,4,G,b,lambda,x,g);
        double dir=Vector_product(4,p,g);
        for (int j=0; j<4; j++) { y[j]=x[j]+h*p[j]; z[j]=x[j]-h*p[j]; }
        double forward=Objective_gradient(3,4,G,b,lambda,y,tmp);
        double backward=Objective_gradient(3,4,G,b,lambda,z,tmp);
        double fd=(forward-backward)/(2*h);
        if (!isfinite(dir-fd) || fabs(dir-fd)>1e-9) return 1;
    }
    return 0;
}
""")
        objects = [f"Inver/Inversion_{m}_3d.o" for m in ("tt", "cs", "t", "joint")]
        self.run_step("gcc", "-O3", str(check), *objects, "-lm", "-o", "gradient_check")
        self.run_step("./gradient_check")
