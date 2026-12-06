import unittest

import numpy as np

import model3d as M
import packing3d as P
from model import load_yaml


def _small_structure(xp, n=16):
    rng = np.random.RandomState(5)
    phase = np.full((n, n, n), P.SOLID, dtype=np.uint8)
    phase[: n // 2] = P.PORE
    phase[n // 2: n // 2 + 3] = P.MATRIX
    pits = rng.random_sample(phase.shape) < 0.08
    phase[pits & (phase == P.SOLID)] = P.PORE
    st = P.Structure()
    st.kind, st.n, st.vox_um, st.seed, st.info = "hooktest", n, 15.0, 22, {}
    st.phase = xp.asarray(phase)
    st.lt = P.local_thickness(st.phase == P.PORE, st.vox_um, xp)
    return st


class OnStepHookTests(unittest.TestCase):
    def _check(self, xp):
        bio = load_yaml("configs/biology.yaml")
        hp = M.load_inherited()
        st = _small_structure(xp)
        F, _ = M.build_fields(st, hp, xp, 0.16445, 1.0)
        dx = st.vox_um / hp["voxel_ref_um"]
        T = 40
        plain = M.simulate3d(F, bio, T, bio["dt"], dx, xp, solver="cg", exchange="twoway")
        rec = {"a_sum": np.zeros(T), "calls": 0, "ts": []}

        def cb(t, growth_resp, B):
            a = growth_resp + bio["m0"] * B
            rec["a_sum"][t] = float(P.to_np(a.sum()))
            rec["ts"].append(t)
            rec["calls"] += 1

        hooked = M.simulate3d(F, bio, T, bio["dt"], dx, xp, solver="cg", exchange="twoway", on_step=cb)
        self.assertEqual(rec["calls"], T)
        self.assertEqual(rec["ts"], list(range(T)))
        for name in M.STAT_NAMES:
            np.testing.assert_array_equal(plain[name], hooked[name], err_msg=name)
        np.testing.assert_allclose(rec["a_sum"], hooked["R"], rtol=1e-12, atol=0)

    def test_numpy_generic_path(self):
        self._check(np)

    def test_gpu_fast_path_if_available(self):
        xp = P.get_xp()
        if xp is np:
            self.skipTest("no GPU backend")
        try:
            self._check(xp)
        except RuntimeError as exc:
            self.skipTest(f"CuPy unusable here: {exc}")


if __name__ == "__main__":
    unittest.main()
