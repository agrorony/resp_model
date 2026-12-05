# Simulation video for the poster QR: 3D microbial activity in one Sand and one Vertisol crop (Stage 23, Arm A, corrected run)

You are working in the `resp_model` repo on the remote computer (GPU). Read the whole prompt first. Work in order. Stop and report at any failed gate; do not improvise around it.
Deadline: the video goes behind a QR code on Rony's poster at the ISSS conference on Tue 8 Dec 2026, so it must be finished by Mon 7 Dec. If a step blocks for more than about an hour, stop and report.

## 0. Purpose

A 60-second silent video (MP4, 1080 × 1350, 4:5, built for phones) that shows what the Stage 23 Arm A simulation looks like inside the cubes: the µCT pore space of one Sand crop and one Vertisol crop, and the microbial activity (local CO₂ production) in every voxel over 15 days, in sync with the respiration curves of poster panel 5a.
This visualises existing results. No new science: same structures, same parameters, same rules as the corrected Stage 23 run (PR #11). The only new computation is recording per-voxel fields that the stored runs did not save.

## 1. Status and hard rules

- main must contain PR #11 (growth-respiration fix) and PR #12 (Stage 24). Confirm with `git log`; if not, stop.
- `configs/biology.yaml` and `configs/mapping.yaml` byte-identical to main (normalise CRLF to LF before hashing, as Stage 24 did). No parameter, rule or input changes of any kind.
- One engine change is allowed, and only this one: a keyword-only `on_step=None` callback in `model3d.simulate3d` (spec in step 2). It must not change any computation; gate G1 proves it. No other edits to `model.py`, `model3d.py`, `dual_porosity.py`, `packing3d.py`, `scan3d.py`, `scan3d_loess.py`, `stage23_run.py`.
- No lab or measurement files are opened. Inputs are only the cached Stage 23 structures (`results/stage23/structures/`), the Stage 23 job configs (`results/stage23/job_configs/`) and the corrected traces (`results/stage23_rfix/runs/`). The first two are gitignored and exist only on this machine; if they are missing, stop.
- Never overwrite stored results. All new outputs go to `results/video_sim/<run_id>/`, where `run_id` = UTC timestamp + short git hash, created once in step 1. Large outputs (snapshots, MP4s) are gitignored.
- Nothing from an earlier attempt is reused: the renderer reads snapshots only from the current `run_id` folder and refuses any file whose embedded `run_id` differs.
- Branch `agents/sim-video`. Commit after each step. Push and open a PR at the end. Do not merge.

## 2. Step 0 — pre-flight

1. `git log -5`, `git status`, the config hash gate, CuPy/GPU available (report the device name).
2. Confirm these exist: `results/stage23/structures/SB_c1.npz` and `VA_c0.npz`; the job configs for `A-SB_c1-chem_eq-stage22_solid_lt-T3000` and `A-VA_c0-chem_eq-not_applicable-T3000`; all Arm A and Arm B `*.npz` traces in `results/stage23_rfix/runs/`. Check that each rfix JSON states `respiration_formula: R = growth_R_legacy / Y + maint_R`.
3. Install into the repo venv only what is missing: `pyvista` (with its VTK), `imageio`, `imageio-ffmpeg`, `matplotlib`, `scipy`. Report versions. Prove off-screen rendering works: render a test cube to PNG with `pv.Plotter(off_screen=True)` and a transparent background.
4. Read `model3d.simulate3d` (the fast CuPy path and the generic path), `model3d.build_fields`, `model3d.run_structure`, `stage23_run._load_structure` and `stage23_run._run_worker`. The video run must build fields exactly as `_run_worker` does.

## 3. Step 1 — crop selection (pre-registered, no simulation)

Rule, fixed before anything is rendered: for each soil, show the Arm A crop whose curve is closest (RMSE over days 0–15, poster units) to that soil's 8-crop mean.

Poster units (identical to `poster_figs.py`, panel P3):
```python
R_LIT, DT, N_VOX = 2.6, 0.05, 1e6
BD = {"S": 1.3947, "V": 1.3482, "L": 1.1344}
n = int(round(15 * R_LIT / DT))            # 780 steps = day 15
days = np.arange(n) * DT / R_LIT
def curve(R, soil):                          # R = corrected trace, results/stage23_rfix/runs/<key>.npz
    return R[:n] / N_VOX * R_LIT / BD[soil]
# ref = mean over soils S, L, V of the mean (over that soil's crops and over days 0-15)
#       of curve() for Arm B (own chemistry: key B-<crop>-chem_<soil>-<fines_rule>-T3000)
# plotted value = curve(R, soil) / ref
```
Keys are `<arm>-<crop>-<chem>-<fines_rule>-T3000`, with fines_rule `stage22_solid_lt` for SA/SB crops and `not_applicable` otherwise. Crops: S = SA_c0–3, SB_c0–3. V = VA_c0–3, VB_c0–3. L = LA, LB, LC × 4 (used only for `ref`).

Gate (expected values, checked in advance from the same files):
- ref = 0.0090359 (5 significant figures).
- The soil means reproduce the poster log: Sand peak 1.87 at day 2.4, end 1.08. Vertisol peak 0.82 at day 7.7, end 0.71.
- Selection: Sand → SB_c1 (RMSE 0.013), Vertisol → VA_c0 (RMSE 0.007).

If anything differs, stop. Write `selection.json` (all 16 RMSEs, peak, peak day and end value per crop, ref, the chosen keys) and commit.

## 4. Step 2 — snapshot run with per-voxel activity

Engine hook: add keyword-only `on_step=None` to `simulate3d`. In both code paths, right after `growth_resp` is computed and before any state update, call `on_step(t, growth_resp, B)` if it is not None. Nothing else changes. The callback must not modify the arrays it receives.

Add `test_sim_video_hook.py`: on a small structure (≤ 20³, NumPy backend, ≤ 50 steps, built with the repo's own helpers), R with `on_step=None` equals R with a recording callback exactly, and the recorded sums of `growth_resp + m0*B` equal R to rel 1e-12. Run it with the existing `test_fix_growth_resp.py` and `test_stage23.py`; all must pass.

Driver `sim_video_run.py`, for the two selected keys:
- Load the structure with `stage23_run._load_structure`, the job config, `hp = M.load_inherited()` with `hp["B0_density"]` from the config, `bio` from `configs/biology.yaml`. Call `M.build_fields` and `M.simulate3d` with exactly the arguments `run_structure` uses (`dx = st.vox_um / hp["voxel_ref_um"]`, `exchange="twoway"`, `solver="cg"`), `T = 781` (steps 0–780 = days 0–15), plus the callback.
- Per step, the activity per voxel is `a = growth_resp + m0 * B` (it sums exactly to R[t]). Record `a.sum()` in float64. Store `a * R_LIT / BD[soil] / ref` (poster units per voxel, so the mean over the 10⁶ voxels equals the plotted curve value) as float16 in a memmap `snapshots/<key>_activity_f16.npy` of shape (781, 100, 100, 100), with a sidecar JSON holding `run_id`, key, shape, dtype and the conversion factor.
- Also run `M.run_structure(..., T=781)` for the same key without the hook (reference for G1).

Gates (write `gates.json`; stop on any failure):
- G1 hook and driver neutrality: driver R vs `run_structure` R, max rel diff ≤ 1e-12.
- G2 reproduction: R[:781] vs the corrected trace in `results/stage23_rfix/runs/<key>.npz`, max rel diff ≤ 1e-9.
- G3 field ↔ curve: recorded float64 sums vs R, rel ≤ 1e-12. Float16 field mean vs plotted curve value, max rel error ≤ 1e-3.
- G4 mass balance ≤ 1e-10 (as in `_run_worker`).
- Record the runtime of each run.

Colour scale: `A_max` = 99.5th percentile of nonzero voxel activity (poster units) over both soils and all 781 steps. Compute it by streaming (a fixed-bin histogram, or a fixed-seed sample of ≥ 10⁷ nonzero values) and record the method. One value for both soils and every frame. Write it to `manifest.json`.

## 5. The approved visual design (follow exactly)

Canvas 1080 × 1350 px, 30 fps, 60.0 s = 1800 frames, white background, no audio. Font DejaVu Sans (as in the poster figures). No text smaller than 24 px.

Colours (no others):

| Use | Colour |
|---|---|
| Title bar, day counter, headline text | `#1F4E5A` (poster banner) |
| Sand | `#D97B4F` |
| Vertisol | `#6B4F35` |
| Pore space | `#7FA3C0` |
| Microbial activity | `#2E9E5B` |
| Fine matrix (voxel zoom only) | `#B8AFA3` |
| Cube outline | `#9A9A9A` |
| Text | `#333333`, secondary `#666666` |

Layout (y from the top):
- Top bar 0–110: `#1F4E5A`, white 44 px bold, centred: `Only the pore structure differs` (from 4 s on).
- Cube area 130–720: two viewports, Sand left (x 20–540), Vertisol right (x 540–1060). Day counter right-aligned at x 1040, y ≈ 160, 52 px bold `#1F4E5A`, format `Day 2.4` (simulation segment only).
- Labels at y ≈ 745: a 22 px dot in the soil colour + `Sand (Rehovot)` / `Vertisol (Bnei Re'em)`, 34 px bold `#333333`.
- Legend at y ≈ 800 (simulation segment): `Microbial activity` + 5 chips of `#2E9E5B` at alpha 0.12, 0.3, 0.5, 0.7, 0.95 labelled `low` … `high`, then a `#7FA3C0` chip at alpha 0.45 labelled `Pore space (µCT)`. 28 px.
- Curve card 850–1255, x 40–1040: white, 2 px `#DDDDDD` border, 16 px corner radius.
- Footer 1275–1340, 24 px `#666666`, two lines: `Model output, relative units. Days mapped with r_max = 2.6 d⁻¹.` / `One 1.5 mm crop per soil: the crop closest to its soil's 8-crop mean (poster panel 5a).`

Cubes (PyVista, off-screen, transparent background, composited onto the frame):
- Physical units: spacing = voxel size in mm. Parallel projection with the same parallel scale for both cubes. Default light kit, specular 0.
- Pore space: contour at 0.5 of the pore mask smoothed with a Gaussian σ = 0.7 voxel (display smoothing only; record it in the manifest). Colour `#7FA3C0`, opacity 0.18, depth peeling on. Matrix and mineral are not drawn.
- Activity: volume rendering of the per-voxel activity in the single colour `#2E9E5B`. Opacity transfer: 0 below 0.03·A_max, linear to 0.85 at A_max, clipped above. Same transfer function and opacity unit distance for both soils and every frame.
- Outline: the 12 cube edges, `#9A9A9A`, 1.5 px.
- Scale (Sand cube only): a double-headed arrow `#222222` parallel to a bottom edge, offset outward by about 6 % of the edge, moving with the cube, labelled `1.5 mm` at 28 px.
- Camera, identical for both cubes: elevation 25°, azimuth = 45° + 90° · (t − 4)/(53 − 4) for 4 ≤ t ≤ 53 s, then fixed.

Curve card (matplotlib, same style as poster panel 5a):
- Card title, top-left, 30 px `#333333`: `Respiration of the two crops above (sum over all voxels)`.
- The two selected crops' own curves in poster units. x 0–17.5 (ticks 0, 3, 7, 10, 15, label `Incubation day`). y 0–2.25 (ticks 0, 0.5, 1, 1.5, 2, label `Respiration rate (relative units)`). Axis labels 30 px, ticks 26 px. Top and right spines off.
- Sand: `#D97B4F`, dash-dot `(0, (6, 1.5, 1.5, 1.5))`, lw 4.5. Vertisol: `#6B4F35`, solid, lw 4.5.
- At day d: the curve from 0 to d at full opacity, from d to 15 at alpha 0.18. A dashed vertical cursor `#1F4E5A` 1.5 px at d. A 16 px dot in the soil colour on each curve at d, with the soil name (30 px bold, soil colour) to its right; push the names apart if they are closer than 40 px. At day 15 the names sit at the line ends, as in the poster.

Timeline (t in seconds):

| t | Segment | Content |
|---|---|---|
| 0–4 | Title card | White. Centred: `Inside the respiration model` (60 px bold `#1F4E5A`); `Same rules, same organic matter, same initial biomass.` (36 px); `Only the pore structure differs.` (36 px bold); `Sand (Rehovot) and Vertisol (Bnei Re'em), 3D µCT crops` (30 px `#666666`, with soil-coloured dots); at the bottom `Rony Schwartz, Yael Mishael, Maoz Dor · ISSS 2026` (28 px `#666666`). Crossfade out 3.5–4.0. |
| 4–12 | Structure | Bar and labels appear. Cubes fade in over 1 s showing pore space only; the orbit starts. The card area shows a caption instead of curves: `Pore space of a 1.5 mm µCT crop of each soil` (34 px) / `15 µm voxels, 100 × 100 × 100` (28 px). |
| 12–17 | Voxel zoom | Crossfade in 12.0–12.75 and out 16.25–17.0. Full-width view of a 10³-voxel block of the Sand crop as individual cubes: pore voxels `#7FA3C0`, matrix voxels `#B8AFA3`, mineral hidden, edges `#555555` 0.8 px. Block rule: on the 10-voxel grid, the block whose smallest phase fraction is largest (ties: lowest index); record it. Caption: `1 voxel = 15 µm. Each voxel is pore, fine matrix or mineral (hidden here).` (34 px) / `Microbes grow in pores. Organic matter dissolves from the matrix and diffuses into the pores.` (28 px). Chips: `Pore`, `Fine matrix`. |
| 17–53 | Simulation | Day d = 15 · (t − 17)/36, step s = 52 · d. Activity linearly interpolated between steps ⌊s⌋ and ⌈s⌉. Cubes show pore space + activity. Legend, day counter and curve card visible (the card fades in over 16.5–17.0). |
| 53–60 | Take-home | 53–54: the day-15 frame frozen, orbit stopped. 54.0–54.75: a 94 % white overlay fades in over y 110–830 (the curve card stays visible). Centred: `Pore structure alone changes the shape of the respiration curve` (46 px bold `#1F4E5A`, two lines); `Sand peaks early and sharply. Vertisol rises slowly to a lower plateau.` (34 px; keep only if the selected crops show it: Sand peaks earlier and higher, and Vertisol ends lower than Sand; otherwise drop the line and report); `A model result, not a fit to the measurements.` (30 px `#666666`); `Code: github.com/agrorony/resp_model` (28 px `#1F4E5A`). Hold to 60.0. |

## 6. Step 3 — QA stills, then STOP

`sim_video_render.py --stills`: render full frames at t = 2.0, 8.0, 14.5, 22.76 (day 2.4, Sand peak), 35.48 (day 7.7, Vertisol peak) and 58.0 s, plus one contact sheet, into `results/video_sim/<run_id>/qa/`. Commit, then stop. Report the stills, `selection.json`, `gates.json`, `A_max` and the expected full-render time. Wait for Rony's approval or changes before step 4.

## 7. Step 4 — full render and encode (after approval)

- `sim_video_render.py --full`: stream frames straight into the encoder (`imageio-ffmpeg`), no PNG folder. H.264, `yuv420p`, CRF 18, `-preset veryfast`, `-movflags +faststart`, 30 fps, no audio → `sim_video_1080x1350.mp4`.
- Also `sim_video_540x675_preview.mp4` (a downscale of the full file) and `thumbnail.png` (the frame at t = 22.76 s).
- Verify with `imageio_ffmpeg.count_frames_and_secs`: 1800 frames, 60.0 s. Report the file sizes.
- `manifest.json`: run_id, git hash, SHA-256 of every input file (structures, job configs, rfix traces), selected keys, ref, A_max and how it was computed, conversion factors, pore-surface smoothing σ, the zoom block, the timeline, software versions, render time.

## 8. Step 5 — report and PR

- `docs/stage_results/SIM_VIDEO.md`: purpose, selection table, gates, A_max, where the outputs are, how to reproduce, and caveats (one crop per soil; pore surface smoothed for display only; colour scale clipped at the 99.5th percentile; a model result, not validated against measurements).
- `.gitignore`: add `results/video_sim/*/snapshots/` and `results/video_sim/**/*.mp4`.
- Commit the scripts, the test, the hook, the report, the JSONs, the QA stills and the thumbnail. Push `agents/sim-video`, open a PR to main, do not merge. Give Rony the full path of the MP4.

## 9. Stop rules

Stop and report, without workarounds, if: a gate fails; an expected value in step 1 differs; an input file is missing; an edit outside the allowed hook would be needed; rendering cannot run off-screen on this machine; or the full render would take more than 2 hours.
