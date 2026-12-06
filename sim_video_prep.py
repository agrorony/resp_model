"""Sim-video steps 0-1: pre-flight, structure check, pre-registered crop selection.
Run from the repo root. Writes results/video_sim/<run_id>/{preflight,selection}.json."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

import model3d as M
import packing3d as P
import stage23_run as S23
from model import load_yaml

RFIX = Path("results/stage23_rfix/runs")
VIDEO = Path("results/video_sim")
R_LIT, DT, N_VOX = 2.6, 0.05, 1e6
BD = {"S": 1.3947, "V": 1.3482, "L": 1.1344}
N15 = int(round(15 * R_LIT / DT))
KEYS_A = {"S": "A-SB_c1-chem_eq-stage22_solid_lt-T3000", "V": "A-VA_c0-chem_eq-not_applicable-T3000"}
EXPECT = {"S": "SB_c1", "V": "VA_c0"}
CROPS = {
    "S": [f"S{a}_c{i}" for a in "AB" for i in range(4)],
    "V": [f"V{a}_c{i}" for a in "AB" for i in range(4)],
    "L": [f"L{a}_c{i}" for a in "ABC" for i in range(4)],
}


def sha256(p, lf=False):
    b = Path(p).read_bytes()
    if lf:
        b = b.replace(b"\r\n", b"\n")
    return hashlib.sha256(b).hexdigest()


def git(*a):
    return subprocess.check_output(["git", *a], text=True).strip()


def fines(crop):
    return "stage22_solid_lt" if crop[:2] in ("SA", "SB") else "not_applicable"


def curve(R, soil):
    return R[:N15] / N_VOX * R_LIT / BD[soil]


def trace(arm, crop, soil):
    chem = "eq" if arm == "A" else soil
    key = f"{arm}-{crop}-chem_{chem}-{fines(crop)}-T3000"
    with np.load(RFIX / f"{key}.npz") as d:
        return key, d["R"].astype(np.float64)


def run_id_path():
    return VIDEO / "run_id.txt"


def get_run_id():
    p = run_id_path()
    if p.exists():
        return p.read_text().strip()
    rid = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_" + git("rev-parse", "--short", "HEAD")
    VIDEO.mkdir(parents=True, exist_ok=True)
    p.write_text(rid + "\n")
    return rid


def check_structures():
    """Check 3: habitat and matrix voxel counts equal the rfix JSON values."""
    xp = P.get_xp()
    out = {}
    bio = load_yaml("configs/biology.yaml")
    for soil, key in KEYS_A.items():
        cfg = json.loads((S23.JOB_CONFIGS / f"{key}.json").read_text())
        st = S23._load_structure(cfg["structure_id"], xp)
        hp = M.load_inherited()
        hp["B0_density"] = float(cfg["B0_density"])
        F, meta = M.build_fields(st, hp, xp, float(cfg["K_density"]), float(cfg["OM_density"]))
        ref = json.loads((RFIX / f"{key}.json").read_text())
        ok = (meta["n_habitat_voxels"] == ref["n_habitat_voxels"]
              and meta["matrix_voxels"] == ref["matrix_voxels"])
        out[key] = {"n_habitat_voxels": meta["n_habitat_voxels"], "n_habitat_voxels_rfix": ref["n_habitat_voxels"],
                    "matrix_voxels": meta["matrix_voxels"], "matrix_voxels_rfix": ref["matrix_voxels"],
                    "S_w": meta["S_w"], "S_w_rfix": ref["S_w"], "vox_um": st.vox_um, "n": st.n, "pass": ok}
        print(key, out[key])
    return out


def select():
    soil_curves, rows = {}, {}
    for soil, crops in CROPS.items():
        soil_curves[soil] = [curve(trace("B", c, soil)[1], soil) for c in crops]
    ref = float(np.mean([np.mean([c.mean() for c in soil_curves[s]]) for s in "SLV"]))
    days = np.arange(N15) * DT / R_LIT
    res = {"ref": ref, "soils": {}}
    for soil in "SV":
        mean_curve = np.mean([curve(trace("A", c, soil)[1], soil) for c in CROPS[soil]], axis=0) / ref
        res["soils"][soil] = {
            "mean_peak": float(mean_curve.max()), "mean_peak_day": float(days[mean_curve.argmax()]),
            "mean_end": float(mean_curve[-1]), "crops": {}}
        for crop in CROPS[soil]:
            key, R = trace("A", crop, soil)
            c = curve(R, soil) / ref
            rm = float(np.sqrt(np.mean((c - mean_curve) ** 2)))
            res["soils"][soil]["crops"][crop] = {
                "key": key, "rmse_to_soil_mean": rm, "peak": float(c.max()),
                "peak_day": float(days[c.argmax()]), "end": float(c[-1])}
        crops = res["soils"][soil]["crops"]
        sel = min(crops, key=lambda k: crops[k]["rmse_to_soil_mean"])
        res["soils"][soil]["selected"] = sel
        res["soils"][soil]["selected_key"] = crops[sel]["key"]
    res["n_steps"] = N15
    res["selected_keys"] = {s: res["soils"][s]["selected_key"] for s in "SV"}
    return res


def main():
    rid = get_run_id()
    out = VIDEO / rid
    out.mkdir(parents=True, exist_ok=True)
    pre = {"run_id": rid, "git_hash": git("rev-parse", "HEAD"), "branch": git("branch", "--show-current"),
           "repo_path": str(Path.cwd()),
           "config_sha256_lf": {f: sha256(f, True) for f in ("configs/biology.yaml", "configs/mapping.yaml")},
           "config_sha256_lf_main": {
               f: hashlib.sha256(subprocess.check_output(["git", "show", f"origin/main:{f}"]).replace(b"\r\n", b"\n")).hexdigest()
               for f in ("configs/biology.yaml", "configs/mapping.yaml")}}
    assert pre["config_sha256_lf"] == pre["config_sha256_lf_main"], "config hash gate"
    pre["pr_merges_in_history"] = git("log", "--oneline", "--grep=Merge pull request #1[12]").splitlines()
    import cupy
    pre["gpu"] = cupy.cuda.runtime.getDeviceProperties(0)["name"].decode()
    pre["structure_check"] = check_structures()
    (out / "preflight.json").write_text(json.dumps(pre, indent=2))
    if not all(v["pass"] for v in pre["structure_check"].values()):
        print("STRUCTURE CHECK FAILED"); sys.exit(1)
    sel = select()
    sel["run_id"] = rid
    (out / "selection.json").write_text(json.dumps(sel, indent=2))
    for s in "SV":
        d = sel["soils"][s]
        print(s, "mean peak %.3f at day %.2f end %.3f" % (d["mean_peak"], d["mean_peak_day"], d["mean_end"]),
              "selected", d["selected"], "rmse %.4f" % d["crops"][d["selected"]]["rmse_to_soil_mean"])
    print("ref %.5g" % sel["ref"])


if __name__ == "__main__":
    main()
