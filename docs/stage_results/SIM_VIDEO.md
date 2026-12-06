# SIM_VIDEO -- poster QR video of the Stage 23 Arm A corrected simulation

Run id `20261206T115456Z_0ef11a1`, outputs in `results/video_sim/20261206T115456Z_0ef11a1/`
(base commit `0ef11a1`, branch `agents/sim-video`). Prompt: `soil_respiration_prompt_sim_video.md`.

## What the video is

60 s, silent, 1080 x 1350, 30 fps (1800 frames), H.264 yuv420p, CRF 18, faststart. It shows the pore space and the
per-voxel microbial activity (local CO2 production) of one Sand crop (**SB_c1**) and one Vertisol crop (**VA_c0**) over
15 days, synced with the poster-5a respiration curves. Both crops are Stage 23 Arm A (corrected growth respiration).
Timeline: 0-4 s title, 4-12 s pore structure, 12-17 s voxel zoom, 17-53 s simulation (day = 15 * (t - 17) / 36),
53-60 s take-home.

Files (in `results/video_sim/<run_id>/`):

| file | note |
|---|---|
| `soil_respiration_sim.mp4` | the video (git-ignored, 10.9 MB, sha256 in `manifest.json`) |
| `soil_respiration_sim_preview_540x676.mp4` | half-size preview (git-ignored); 676 instead of 675 because yuv420p needs an even height |
| `thumbnail_t22.76s.png` | thumbnail at t = 22.76 s (day 2.4, the Sand peak) |
| `qa/` | the six QA stills, contact sheet, `render_params.json`, `opacity_share.json` |
| `selection.json`, `gates.json`, `preflight.json`, `input_provenance.json`, `manifest.json` | provenance |
| `snapshots/` | float16 activity (habitat voxels only), git-ignored |

## Crops and the simulation

* Selection was pre-registered: the crop closest (RMSE of the poster curve) to its soil's 8-crop Arm A mean, curves
  normalised by the poster `ref` = 0.0090359. Sand SB_c1 (RMSE 0.0126, peak 1.849 on day 2.42, end 1.078); Vertisol VA_c0
  (RMSE 0.0075, peak 0.814 on day 8.06, end 0.722).
* The simulation is the Stage 23 model unchanged. The only engine change is a keyword-only `on_step=None` callback in
  `model3d.simulate3d` (called after `growth_resp` is computed in both the CuPy fast path and the generic path;
  `test_sim_video_hook.py` shows R is bit-identical with and without it). `configs/biology.yaml` and
  `configs/mapping.yaml` are byte-identical to main (CRLF-normalised sha256 in `preflight.json`).
* Per-voxel activity `a = growth_resp + m0 * B` (sums exactly to R[t]), stored as float16 for habitat voxels (K > 0) only,
  shape (781, n_habitat); activity outside the habitat is exactly 0 at every step (asserted). Poster units:
  `a * 2.6 / BD / ref` (BD Sand 1.3947, Vertisol 1.3482).
* Check 3 (before any simulation): habitat and matrix voxel counts from `build_fields` equal `n_habitat_voxels` and
  `matrix_voxels` in the matching rfix JSON for both crops (Sand 336275 habitat voxels, Vertisol 126204).
* Gates (all pass, `gates.json`): G1 driver vs `run_structure` R max rel 0; G2 vs stored rfix R <= 4.0e-15; G3 float64
  voxel sums vs R <= 4.2e-16 and the float16 reconstructed full-field mean vs the plotted curve <= 2.6e-4 (Sand),
  2.3e-5 (Vertisol); G4 mass balance <= 3.4e-15.
* Inputs were copied (never moved) read-only from E:; source paths and sha256 are in `input_provenance.json`
  (SB_c1.npz `31d89035...518bf`, VA_c0.npz `26c7cf18...bf6e4`, plus the two job configs; configs were found, so the rfix-JSON
  fallback was not needed).
* The video interpolates linearly between stored steps (day = step / 52) for the 30 fps frame times.

## Display choices (not model outputs)

All of these are rendering choices; none changes any simulated number.

**Activity opacity transfer -- square root.** Activity is drawn as a volume of a single colour (#2E9E5B) whose opacity is

    opacity = 0.85 * sqrt(a / A_max),   0 for a < 0.005 * A_max,   a clipped at A_max

with `A_max` = 39.32 (99.5th percentile of non-zero activity over both soils and all steps; streamed histogram, method in
`manifest.json`). The same function and the same A_max are used for both soils and every frame. The first version was
linear with floor 0.03 * A_max; it hid a large share of the Vertisol activity (table below), which is why the square root
was adopted. The transfer function is applied per sample before the mapper's unit-distance correction (12 voxels). The
legend chips show alpha 0.12 / 0.3 / 0.5 / 0.7 / 0.95 of the same green over white. Because the transfer is non-linear,
the colour intensity is not proportional to activity; the legend is a qualitative low-to-high key.

Share of each cube's total activity that sits in voxels whose transfer-function opacity is below 0.05
(`qa/opacity_share.json`):

| cube | day | before (linear, floor 0.03) | after (square root, floor 0.005) |
|---|---|---|---|
| Sand | 2.4 | 4.7 % | 0.82 % |
| Sand | 7.7 | 5.0 % | 0.65 % |
| Vertisol | 2.4 | 23.7 % | 0.02 % |
| Vertisol | 7.7 | 11.9 % | 0.00 % |

(Under the square root, opacity < 0.05 only occurs below the 0.005 * A_max floor.)

**Pore surface.** Smoothed (Gaussian, sigma 0.7 voxel) pore mask, contoured at 0.5, colour #7FA3C0, unlit, opacity 0.18
in the structure segment, faded to 0.08 over t = 16.5-17.5 s and held at 0.08 for the rest of the video.

**Other.** Orbiting camera (azimuth 45 -> 135 degrees over 4-53 s, elevation 25 degrees, parallel projection); the voxel zoom
is the 10 x 10 x 10 block of the Sand crop with the largest smallest-phase fraction (ambient 0.75, diffuse 0.3, so
faces match the legend chips #7FA3C0 and #B8AFA3); the legend chip for pore space is #7FA3C0 at alpha 0.45 over white.
Full parameters: `qa/render_params.json`.

## Reproduce

From the repo root, with CuPy usable (this machine needed `CUDA_PATH` pointed at CUDA v12.6 and its `bin` on PATH,
per process, no system change):

    python sim_video_prep.py          # steps 0-1: preflight, check 3, selection
    python sim_video_run.py           # step 2: snapshots, gates, A_max
    python sim_video_render.py --stills
    python sim_video_render.py --full # ~4 min on an RTX A6000

## Notes and deviations

* The work was done in a fresh clone on C: (`C:\Users\rony.schwartz\resp_model_video`) because the E: `Yael_Mishael`
  folder is over its storage quota; nothing was written there.
* `poster_figs.py` does not exist in the repo, so the poster-unit conversion follows the prompt's formulas.
* The curve x-axis runs to day 19 (not 17.5) so the "Vertisol" label fits at day 15. The title frame has no top bar.
* Preview is 540 x 676, not 540 x 675 (even height needed).
* A first full render was stopped because VTK reported its opacity lookup table exceeding the GPU texture limit; the
  step at the 0.005 floor was widened (A_max / 8000) so the table fits. Stills before and after differ by at most 2 grey
  levels. The reported render time (about 248 s) is the second run, read from the progress log.
* The video file itself is not in git (large binary, `.gitignore`); it is at
  `C:\Users\rony.schwartz\resp_model_video\results\video_sim\20261206T115456Z_0ef11a1\soil_respiration_sim.mp4`.
