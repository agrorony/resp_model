# Stage 25, Phase 1 — synthetic pore geometry and geometric percolation thresholds (CPU only, no respiration runs)

You are working in the `resp_model` repo. Read the whole prompt first. Work in order. Stop and report at any failed gate; do not improvise around it.
Full plan (all five phases, for context only): Claude Doc "Stage 25 — Synthetic volumes: critical values and dynamics". **This prompt covers Phase 1 only.**
Do not write or run any Phase 2+ code. The user reviews Phase 1 before any GPU time is spent.

## 0. Purpose

Establish, before any respiration run, where the pore space of a synthetic volume percolates, as a function of porosity φ and correlation length ξ.
These geometric thresholds φc(ξ) are the reference against which Phase 2 will test whether the model's dynamic transition is simply percolation.
They must therefore be fixed now, pre-registered, and not adjusted after seeing any dynamics.

## 1. Status and hard rules

- The growth-respiration fix (PR #11) and Stage 24 (PR #12) are merged. Confirm by `git log`; if main does not contain both, stop.
- Starvation loss (`m_s` term) is decided: carbon lost to starvation deliberately leaves the model (not respiration, not returned to substrate). Do not touch it.
- `configs/biology.yaml` byte-identical to main (compare after normalising CRLF to LF, as Stage 24 did). The engine files (`model.py`, `dual_porosity.py`, `model3d.py`) are NOT modified in this phase.
- No lab or measurement files are opened. The only scan data used is the Stage 23 crops, read through the existing loaders (`scan3d.py`), for step 5 only.
- Never overwrite stored results. New outputs go to `results/stage25/phase1/`.
- Branch `agents/stage25-phase1-geometry`. Commit after each step. Push and open a PR at the end. Do not merge.
- Every number in the report comes from a run executed in this session (check timestamps). Fixed seeds, recorded in the output.

## 2. Step 0 — pre-flight

1. `git log`, `git status`, biology hash gate (as above), list files this prompt will create.
2. Read `packing3d.py` (`Structure`, phase constants `P.PORE/P.MATRIX/P.SOLID`, `local_thickness`, `label6`, `edt`) and `scan3d.py` (how a crop becomes a `Structure`, and the `hab_min_um` habitat rule). Reuse these; do not reimplement local thickness or labelling.
3. Report in one paragraph: the habitat rule actually used (expected: pore voxels with local thickness ≥ 10 µm), the crop count and crop size used in Stage 23 (the plan assumes 28 crops at 100³; verify), and whether the engine's diffusion treats the box as periodic or with closed faces. The generator must match the engine's boundary treatment for what "spanning" means; if the engine is closed-face, spanning is face-to-face without wrap.

## 3. Step 1 — generator `gen_gaussian.py`

`gaussian_pore_mask(L, phi, xi_vox, seed)`:
- white Gaussian noise on an L³ grid, smoothed with a Gaussian kernel of std `xi_vox` voxels (FFT, periodic wrap internally to avoid edge artefacts; `xi_vox = 0` means no smoothing);
- threshold at the exact quantile so that the pore fraction equals φ to within 1 voxel (pore = lowest φ·L³ values; ties broken by a fixed-seed key);
- returns a boolean pore mask.

`to_structure(mask, vox_um=15.0)`: a `packing3d.Structure` with `phase = PORE` where mask is True and `MATRIX` elsewhere (no `SOLID`; the plan's fixed non-pore rule is "all non-pore voxels are matrix"), `vox_um = 15.0`, and `lt` computed with the repo's `local_thickness`. Check the result loads into `build_fields` in `model3d.py` without error (build only, do not simulate): record habitat voxel fraction, wet/drained split under the default `matric` wetting, and `S_w` for a few grid points.

Tests (`test_gen_gaussian.py`): φ exact within 1 voxel; determinism for a fixed seed; different seeds differ; smoothing increases the measured correlation length monotonically; shape/dtype contract with `to_structure`.

## 4. Step 2 — generator gate (stop if it fails)

1. White noise (`xi_vox = 0`), L = 100, 6-neighbour site percolation: estimate the threshold φc as the φ where spanning probability (any of the three axes, face to face) crosses 0.5, from ≥ 200 realisations on a φ grid of step 0.01 around 0.31. Must come out 0.31 ± 0.01 (literature value for 3D simple-cubic site percolation is about 0.3116).
2. Realised φ within ±0.005 of target for every grid point of step 3.
3. If either fails, stop and report; do not proceed.

## 5. Step 3 — the geometric grid

- φ ∈ {0.05, 0.08, 0.12, 0.16, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50}
- ξ ∈ {2, 4, 8} voxels (30, 60, 120 µm at 15 µm/voxel)
- L ∈ {64, 100, 150, 200}
- 50 realisations per (φ, ξ, L). Total 6000 volumes; this is CPU work, parallelise with the machine's cores, label with `scipy.ndimage.label` (6-connectivity) or the repo's `label6`.

Observables per volume, on **all pore** and on **habitat only** (habitat = pore with local thickness ≥ the repo's `hab_min_um`; local thickness is the expensive part, compute it once per volume and reuse):
- spans along x, y, z, and any-axis (boolean);
- largest-cluster fraction P∞ (largest cluster / total pore voxels);
- connection probability Γ (probability that two random pore voxels are in the same cluster);
- Euler characteristic χ (6/26 connectivity pair, state which);
- number of clusters, and the fraction of pore voxels in clusters touching two opposite faces.

Store per-volume results to `results/stage25/phase1/geometry_L{L}.parquet` (or CSV), one row per volume, with seeds. Do not store the volumes themselves.

## 6. Step 4 — thresholds and finite-size analysis

- Spanning probability curves versus φ for each (ξ, L), with binomial CIs.
- φc(ξ, L) = φ where the any-axis spanning probability crosses 0.5 (interpolated), bootstrap CI over realisations.
- Crossing of curves for different L at fixed ξ, giving φc(ξ) estimate with a bootstrap CI.
- Finite-size extrapolation φc(ξ, L → ∞) using φc(L) = φc∞ + a·L^(−1/ν) with ν **fixed at 0.876**, and separately with ν fitted. Report both and whether the fit is acceptable; do not claim a collapse if the residual is not acceptable.
- Do this twice: all-pore and habitat-only. Habitat percolation is the one that will matter for the dynamics, so report it first.
- Because ξ changes pore sizes, also report for each (φ, ξ) the median local thickness, the habitat fraction of pore, and the wet fraction under `matric` wetting, so Phase 2 can separate "percolation" from "pores get too small to be habitat".
- Figures in the repo's existing figure style (check `figures/` and `docs`); statistical annotation per the project's rules (n, CI, test named); every plotted point has n=50 realisations stated. Save figures under `results/stage25/phase1/`.

## 7. Step 5 — place the real crops

For every Stage 23 crop (all seven specimens, all crops used in Stage 23, same crop origins/sizes as stored there):
- pore fraction φ and a correlation length ξ estimated from the two-point correlation of the pore indicator (state the estimator: e.g. e-folding length of the normalised autocovariance, averaged over axes), in voxels and µm;
- also the habitat fraction and the same percolation observables measured directly on the crop (spans, P∞, Γ, χ);
- table of crops next to the synthetic φc(ξ) curve: for each crop, its distance in φ from the interpolated φc(ξ_crop) for all-pore and for habitat. Descriptive only; do not infer anything about the dynamics here.

## 8. Step 6 — report and PR

`docs/stage_results/STAGE25_PHASE1_RESULTS.md`, in the style of `STAGE24_RESULTS.md`: pre-flight, generator gate result, grid definition, φc(ξ, L) table, extrapolations (fixed ν and fitted ν), habitat versus all-pore, crop placement table, runtime, anything unexpected. State explicitly what Phase 2 will use as `φc,geo` for each ξ (value ± CI, habitat-based) and that these were fixed before any dynamic run.
Update `LOGBOOK.md` with a short Stage 25 Phase 1 entry. Push, open the PR, stop. Do not start Phase 2.

## 9. Stop rules

Stop and report if: the generator gate fails; realised φ misses its target by more than 0.005; `biology.yaml` differs from main; the engine's boundary treatment makes "spanning" ambiguous and you cannot match it; any file you are about to write would overwrite stored results; a Stage 23 crop cannot be loaded unchanged.
