"""Sim-video step 2: snapshot run with per-voxel activity for the two selected Arm A crops.
Run from the repo root (with CuPy usable). Reads results/video_sim/run_id.txt and selection.json."""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

import model3d as M
import packing3d as P
import sim_video_prep as PREP
import stage23_run as S23
from model import load_yaml

T_VIDEO = 781
SOILS = {"S": "Sand", "V": "Vertisol"}


def run_one(soil, key, snap_dir, rid, ref, bio, xp):
    cfg = json.loads((S23.JOB_CONFIGS / f"{key}.json").read_text())
    st = S23._load_structure(cfg["structure_id"], xp)
    hp = M.load_inherited()
    hp["B0_density"] = float(cfg["B0_density"])
    Kd, OMd = float(cfg["K_density"]), float(cfg["OM_density"])
    F, meta = M.build_fields(st, hp, xp, Kd, OMd)
    N = meta["N"]
    assert abs(float(F["OM_a"].sum()) / (OMd * N) - 1) < 1e-9, "OM total"
    assert abs(float(F["B0"].sum()) / (hp["B0_density"] * N) - 1) < 1e-9, "B0 total"
    assert abs(float(F["K"].sum()) / (Kd * N) - 1) < 1e-9, "K total"
    dx = st.vox_um / hp["voxel_ref_um"]

    habitat = (F["K"] > 0).ravel()
    hab_idx = xp.nonzero(habitat)[0]
    out_idx = xp.nonzero(~habitat)[0]
    n_hab = int(hab_idx.size)
    assert n_hab == meta["n_habitat_voxels"]
    factor = PREP.R_LIT / PREP.BD[soil] / ref
    np.save(snap_dir / f"{key}_habitat_index_int32.npy", P.to_np(hab_idx).astype(np.int32))
    fpath = snap_dir / f"{key}_activity_f16.npy"
    mm = np.lib.format.open_memmap(fpath, mode="w+", dtype=np.float16, shape=(T_VIDEO, n_hab))
    sums = np.zeros(T_VIDEO)
    outside_max = np.zeros(T_VIDEO)
    peak_vox = np.zeros(T_VIDEO)
    m0 = bio["m0"]

    def on_step(t, growth_resp, B):
        a = (growth_resp + m0 * B).ravel()
        sums[t] = float(a.sum())
        outside_max[t] = float(xp.abs(a[out_idx]).max()) if out_idx.size else 0.0
        v = a[hab_idx] * factor
        peak_vox[t] = float(v.max())
        mm[t] = P.to_np(v.astype(xp.float16))

    t0 = time.time()
    out = M.simulate3d(F, bio, T_VIDEO, bio["dt"], dx, xp, solver="cg", exchange="twoway", on_step=on_step)
    t_driver = time.time() - t0
    mm.flush()
    del mm

    t0 = time.time()
    ref_out, ref_res = M.run_structure(st, hp, bio, xp, Kd, OMd, T=T_VIDEO)
    t_ref = time.time() - t0

    R, R_ref = np.asarray(out["R"]), np.asarray(ref_out["R"])
    with np.load(PREP.RFIX / f"{key}.npz") as d:
        R_stored = d["R"][:T_VIDEO].astype(np.float64)
    rel = lambda a, b: float(np.max(np.abs(a - b) / np.abs(b)))
    g1 = rel(R, R_ref)
    g2 = rel(R, R_stored)

    mm = np.load(fpath, mmap_mode="r")
    recon_mean = np.array([float(mm[t].astype(np.float64).sum()) for t in range(T_VIDEO)]) / N
    plotted = R * PREP.R_LIT / PREP.BD[soil] / ref / PREP.N_VOX
    g3_sum = rel(sums, R)
    g3_f16 = rel(recon_mean, plotted)
    g4 = max(float(out["mass_balance_rel"]), float(ref_out["mass_balance_rel"]))
    gates = {
        "G1_driver_vs_run_structure_max_rel": g1, "G1_pass": g1 <= 1e-12,
        "G2_vs_stored_rfix_max_rel": g2, "G2_pass": g2 <= 1e-9,
        "G3_float64_sums_vs_R_max_rel": g3_sum, "G3_sums_pass": g3_sum <= 1e-12,
        "G3_float16_field_mean_vs_curve_max_rel": g3_f16, "G3_f16_pass": g3_f16 <= 1e-3,
        "G4_mass_balance_rel": g4, "G4_pass": g4 <= 1e-10,
        "activity_outside_habitat_max_abs": float(outside_max.max()),
        "outside_habitat_exactly_zero": bool(outside_max.max() == 0.0),
        "float16_max_value": float(peak_vox.max()), "float16_finite": bool(np.isfinite(peak_vox.max()) and peak_vox.max() < 65000),
        "seconds_driver_run": t_driver, "seconds_run_structure": t_ref,
    }
    gates["all_pass"] = all(v for k, v in gates.items() if k.endswith("_pass") or k in ("outside_habitat_exactly_zero", "float16_finite"))
    side = {"run_id": rid, "key": key, "soil": soil, "shape": [T_VIDEO, n_hab], "dtype": "float16",
            "n_voxels_full": int(N), "grid": [int(st.n)] * 3, "n_habitat_voxels": n_hab,
            "habitat_index_file": f"{key}_habitat_index_int32.npy",
            "index_note": "flat index into the C-order ravel of the (100,100,100) grid; non-habitat voxels are exactly 0",
            "conversion_factor": factor, "conversion": "a * R_LIT / BD[soil] / ref, a = growth_resp + m0 * B",
            "R_LIT": PREP.R_LIT, "BD": PREP.BD[soil], "ref": ref, "vox_um": st.vox_um, "dt": bio["dt"]}
    (snap_dir / f"{key}_activity_f16.json").write_text(json.dumps(side, indent=2))
    np.savez_compressed(snap_dir.parent / f"{key}_driver_trace.npz", R=R, R_run_structure=R_ref, sums=sums,
                        plotted_curve=plotted, f16_recon_curve=recon_mean, peak_voxel=peak_vox)
    print(soil, key, json.dumps(gates, indent=1))
    return gates, meta


def a_max(snap_dir, keys):
    """99.5th percentile of nonzero stored voxel activity over both soils and all steps
    (streamed 2-pass: max, then a fixed 40000-bin log-spaced histogram)."""
    arrs = [np.load(snap_dir / f"{k}_activity_f16.npy", mmap_mode="r") for k in keys]
    vmax = max(float(a[t].max()) for a in arrs for t in range(a.shape[0]))
    edges = np.logspace(-8, np.log10(vmax * (1 + 1e-9)), 40001)
    hist = np.zeros(40000, dtype=np.int64)
    below = 0
    for a in arrs:
        for t in range(a.shape[0]):
            v = a[t].astype(np.float64)
            v = v[v > 0]
            below += int((v < edges[0]).sum())
            hist += np.histogram(v, bins=edges)[0]
    total = int(hist.sum()) + below
    cum = np.cumsum(hist) + below
    i = int(np.searchsorted(cum, 0.995 * total))
    return {"A_max": float(edges[i + 1]), "method": "streamed 2-pass over float16 snapshots: max, then 40000 log-spaced bins "
            "from 1e-8 to max; 99.5th percentile of values > 0 taken at the upper edge of the bin containing it",
            "n_nonzero_values": total, "max_value": vmax, "values_below_1e-8": below, "bin_relative_width": float(edges[1] / edges[0] - 1)}


def main():
    rid = PREP.get_run_id()
    base = PREP.VIDEO / rid
    sel = json.loads((base / "selection.json").read_text())
    assert sel["run_id"] == rid
    snap = base / "snapshots"
    snap.mkdir(exist_ok=True)
    xp = P.get_xp()
    assert xp is not np, "GPU backend required"
    bio = load_yaml("configs/biology.yaml")
    allg, keys, metas = {}, [], {}
    for soil in "SV":
        key = sel["selected_keys"][soil]
        keys.append(key)
        allg[key], metas[key] = run_one(soil, key, snap, rid, sel["ref"], bio, xp)
    amax = a_max(snap, keys)
    print(amax)
    (base / "gates.json").write_text(json.dumps({"run_id": rid, "gates": allg, "A_max": amax,
                                                 "all_pass": all(g["all_pass"] for g in allg.values())}, indent=2))
    man = {"run_id": rid, "A_max": amax["A_max"], "A_max_method": amax, "ref": sel["ref"], "selected_keys": sel["selected_keys"],
           "habitat_voxels": {k: m["n_habitat_voxels"] for k, m in metas.items()}}
    (base / "manifest.json").write_text(json.dumps(man, indent=2))
    if not all(g["all_pass"] for g in allg.values()):
        raise SystemExit("GATE FAILURE")


if __name__ == "__main__":
    main()
