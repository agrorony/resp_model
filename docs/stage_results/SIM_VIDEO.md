# SIM_VIDEO -- poster QR video of the Stage 23 Arm A corrected simulation

Run id `20261206T115456Z_0ef11a1`, outputs in `results/video_sim/20261206T115456Z_0ef11a1/`
(base commit `0ef11a1`; v1 on branch `agents/sim-video`, v2 and v3 on `agents/sim-video-v2`).
Prompt: `soil_respiration_prompt_sim_video.md`.

**Display versions.** The simulation, the snapshots and the gates are identical in all three versions; only the cube
rendering differs. **v3 is the current version.** v1 and v2 are kept as earlier versions (their files are not overwritten).

| version | cube rendering | files | why it was replaced |
|---|---|---|---|
| v1 | unlit pore surface plus a green volume of activity (square-root opacity transfer) | `soil_respiration_sim.mp4`, `qa/` | the activity volume was dropped in favour of showing activity on the pore surface (v2) |
| v2 | pore surface coloured per vertex by local activity (#7FA3C0 to #2E9E5B), no volume | `render_v2/` (QA stills only, no full render) | activity as surface colour was replaced by discrete hotspot spheres, so the pore surface stays a fixed structural layer (v3) |
| v3 | fixed lit pore surface plus magenta hotspot spheres on pore-space clusters | `render_v3/` | current |

## What the video is

60 s, silent, 1080 x 1350, 30 fps (1800 frames), H.264 yuv420p, CRF 18, faststart. It shows the pore space and the
microbial activity (local CO2 production) of one Sand crop (**SB_c1**) and one Vertisol crop (**VA_c0**) over
15 days, synced with the poster-5a respiration curves. Both crops are Stage 23 Arm A (corrected growth respiration).
Timeline: 0-4 s title, 4-12 s pore structure, 12-17 s voxel zoom, 17-53 s simulation (day = 15 * (t - 17) / 36),
53-60 s take-home. v3 shows the activity as hotspot spheres (see "Display choices, v3"); v1 showed it as a volume.

Files (in `results/video_sim/<run_id>/`; v3 in `render_v3/`, v1 at the top level):

| file | note |
|---|---|
| `render_v3/soil_respiration_sim_v3.mp4` | **the current video** (git-ignored, 23.6 MB, sha256 `4b4ba31c...6195`, in `render_v3/manifest.json`) |
| `render_v3/soil_respiration_sim_v3_preview_540x676.mp4`, `thumbnail_t22.76s.png` | v3 preview (git-ignored) and thumbnail |
| `render_v3/qa/` | v3 QA stills, contact sheet, `render_params.json` |
| `render_v3/clusters.json`, `a_c_max.json`, `manifest.json` | cluster report and checks, A_c,max, provenance |
| `render_v3/compare_pore_opacity.png`, `compare_contrast.png` (+ `.json`) | the two comparison sheets used to choose pore opacity and the colours |
| `soil_respiration_sim.mp4` | v1 video (git-ignored, 10.9 MB, sha256 in `manifest.json`) |
| `soil_respiration_sim_preview_540x676.mp4` | v1 half-size preview (git-ignored); 676 instead of 675 because yuv420p needs an even height |
| `thumbnail_t22.76s.png` | v1 thumbnail at t = 22.76 s (day 2.4, the Sand peak) |
| `qa/` | the v1 QA stills, contact sheet, `render_params.json`, `opacity_share.json` |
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

## Display choices, v3 (current; not model outputs)

All of these are rendering choices; none changes any simulated number. The v1 card, voxel zoom, texts and timeline are
reused unchanged. Parameters: `render_v3/qa/render_params.json`; code: `sim_video_render_v3.py`.

**Pore surface (fixed for the whole video).** The same mesh as v1 (Gaussian sigma 0.7 voxel, contoured at 0.5), lit
(smooth shading, depth peeling), colour **#A9BBCB**, ambient 0.6, diffuse 0.4, specular 0, **opacity 0.35** for both
soils and every segment. It is never coloured by activity. The opacity was chosen on `compare_pore_opacity.png`
(0.25, 0.35, 0.45 at days 2.4 and 7.7); the colours on `compare_contrast.png` (variants A to D, variant D chosen).

**Activity as hotspot spheres.** Habitat voxels (K > 0, identical to the pore phase) are grouped into clusters from the
structure alone (no activity is used). A cluster's activity A_c is the sum of its voxels' poster-unit activity,
interpolated linearly between stored steps. Each cluster is drawn as a sphere at its habitat centroid, snapped to the
nearest habitat voxel of the cluster:

* radius = 6 voxels * sqrt(min(A_c / A_c,max, 1)), so the sphere area is proportional to activity;
* **A_c,max = 60,984** (poster units), the 99.5th percentile of non-zero cluster activity over both soils and all stored
  steps (streamed histogram, `render_v3/a_c_max.json`);
* hidden below 1 % of A_c,max, fading in linearly to full at 3 %;
* colour **#D81B7A** (magenta), lit (ambient 0.55, diffuse 0.5, specular 0.3), opacity 0.9, one setting for both soils;
* no spheres in the structure segment (4-12 s); the spheres follow the simulation from 17 s.

**Legend (simulation segment).** Title "Microbial activity hotspots (size = activity)", three spheres (relative activity
0.1, 0.4, 1.0) in the same colour and lighting, then a chip labelled "Pore space (uCT)". The chip is the median colour,
over white, of the rendered pore-surface pixels in the day-2.4 frame (pore only, spheres, outline and scale bar hidden):
RGB (191, 199, 206).

**Cluster rule** (`build_clusters`, structure only):

1. Watershed of the habitat voxels on -EDT(pore), connectivity 1, markers at EDT maxima at least 8 voxels apart
   (`peak_local_max`); habitat components without a marker get one at their EDT maximum.
2. Regions under 200 voxels are merged into the face-neighbour sharing the most faces (smallest first).
3. A remaining piece under 200 voxels joins the nearest large cluster (most common nearest label among its voxels) only if
   its closest approach to it is at most 4 voxels (60 um).
4. The other small pieces are grouped among themselves: their mask is dilated by a ball of radius 4 voxels and the connected
   components are labelled. Each group is its own cluster (no minimum size). The 6-voxel ball was not needed (Vertisol
   ended at 194, below the 200 limit). Nothing is dropped.

| | Sand | Vertisol |
|---|---|---|
| habitat voxels | 336,275 | 126,204 |
| final clusters | 137 | 194 |
| regular clusters / isolated-pore groups | 118 / 19 | 99 / 95 |
| median size, regular clusters (voxels) | 1589 | 688 |
| median size, isolated groups (voxels) | 20 | 15 |
| small pieces (< 200 voxels): joined / isolated | 27 / 23 | 90 / 175 |
| largest display displacement, all clusters (um) | 597 | 503 |
| largest display displacement, isolated groups (um) | 252 | 302 |
| activity share in isolated groups, max over steps (mean) | 0.42 % (0.17 %) | 13.8 % (11.5 %) |
| activity share in joined pieces, max over steps (mean) | 0.80 % (0.61 %) | 8.6 % (7.5 %) |
| max relative error, cluster sums vs plotted curve | 2.4e-4 | 1.2e-5 |

The display displacement is the distance of a cluster's farthest habitat voxel from its sphere position; the all-cluster
maxima belong to the large regular clusters. The cluster sums equal the plotted curve at every stored step (pass at 1e-3,
consistent with the float16 gate). The maxima of the isolated and joined shares are at step 780 for the Vertisol (step 0 and
step 61 for Sand). Caveat: in the Vertisol about a tenth of the activity is in small isolated pore groups and a further
7-9 % in small pieces attached to a neighbouring cluster, so those spheres stand for activity spread over a few small pores.
The earlier cluster rule (every small piece joined the nearest large cluster, up to 300 um away) put up to 22 % of the
Vertisol activity in moved pieces; it was replaced by the rule above.

## Display choices, v1 (earlier version; not model outputs)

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

The current (v3) version, from the same repo root and on branch `agents/sim-video-v2`:

    python sim_video_render_v3.py --clusters   # cluster report and sum-vs-curve check
    python sim_video_render_v3.py --stills
    python sim_video_render_v3.py --full       # ~5 min on an RTX A6000; writes render_v3/, refuses to overwrite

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
* The v3 video is `render_v3\soil_respiration_sim_v3.mp4` in the same folder (also git-ignored). v3 is a display change
  only: `sim_video_render_v3.py` reuses the v1 renderer; no model, config or snapshot file changed.
