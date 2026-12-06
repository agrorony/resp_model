"""Sim video v2 (display only): the pore surface is coloured by microbial activity; no activity volume.
Reuses the v1 card, zoom, texts and timeline from sim_video_render.py. Run from the repo root.
   python sim_video_render_v2.py --stills
   python sim_video_render_v2.py --full
Outputs go to results/video_sim/<run_id>/render_v2/ (v1 files are never touched)."""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

import packing3d as P
import sim_video_prep as PREP
import stage23_run as S23
import sim_video_render as V1
from sim_video_render import C, VP, W, H, FPS, DUR, N_FRAMES, font, hex_rgb, clip01, pv, vtk

PORE_OPACITY_V2 = 0.40            # one value for both soils and both segments; tuned from 0.45 (0.35, 0.45, 0.6 compared on the day-2.4 frame)
AMBIENT, DIFFUSE, SPECULAR = 0.35, 0.7, 0.0
NEIGHBOUR_RADIUS_VOX = 2.0
WALL_PERCENTILE = 99.5
LEGEND_TITLE = "Pore walls coloured by microbial activity"
RAMP_T = (0.0, 0.25, 0.5, 0.75, 1.0)
C0, C1 = np.array(hex_rgb(C["pore"]), dtype=np.float64), np.array(hex_rgb(C["act"]), dtype=np.float64)


def ramp_rgb(t):
    """#7FA3C0 -> #2E9E5B blend; t may be an array in [0, 1]. Returns float RGB (…, 3)."""
    t = np.asarray(t, dtype=np.float64)[..., None]
    return C0 + t * (C1 - C0)


def wall_t(values, a_wall):
    return np.sqrt(np.minimum(np.asarray(values, dtype=np.float64) / a_wall, 1.0))


class CubeSceneV2(V1.CubeScene):
    def __init__(self, run, soil, ps_mm=V1.PARALLEL_SCALE_MM):
        key = run.keys[soil]
        cfg = json.loads((S23.JOB_CONFIGS / f"{key}.json").read_text())
        st = S23._load_structure(cfg["structure_id"], np)
        self.soil, self.run = soil, run
        self.n = st.n
        self.vox = st.vox_um / 1000.0
        n = self.n
        pore = (st.phase == P.PORE).astype(np.float32)
        smooth = gaussian_filter(pore, V1.PORE_SIGMA)
        self.pl = pv.Plotter(off_screen=True, window_size=(VP[soil][2], VP[soil][3]))
        self.pl.set_background("white")
        self.pl.enable_depth_peeling(number_of_peels=8, occlusion_ratio=0.0)
        g = pv.ImageData(dimensions=(n, n, n), spacing=(self.vox,) * 3, origin=(0, 0, 0))
        g.point_data["pore"] = smooth.ravel(order="F")
        surf = g.contour([0.5], scalars="pore")
        surf.point_data["rgb"] = np.tile(C0.astype(np.uint8), (surf.n_points, 1))
        self.pore_actor = self.pl.add_mesh(surf, scalars="rgb", rgb=True, opacity=PORE_OPACITY_V2, lighting=True,
                                           ambient=AMBIENT, diffuse=DIFFUSE, specular=SPECULAR, smooth_shading=True,
                                           show_scalar_bar=False)
        self.surf = self.pore_actor.mapper.dataset
        self.pore_tris = int(self.surf.n_cells)
        self.n_vertices = int(self.surf.n_points)
        self._build_vertex_map()
        # outline and scale bar (as v1)
        lo, hi = -0.5 * self.vox, (n - 0.5) * self.vox
        box = pv.Box(bounds=(lo, hi, lo, hi, lo, hi)).extract_all_edges()
        self.pl.add_mesh(box, color=C["outline"], line_width=1.5, lighting=False)
        self.lo, self.hi, self.edge = lo, hi, hi - lo
        self.center = np.array([(lo + hi) / 2] * 3)
        self.scale_pts = None
        if soil == "S":
            off = 0.06 * self.edge
            y, z = hi + off, lo
            p0, p1 = np.array([lo, y, z]), np.array([hi, y, z])
            self.pl.add_mesh(pv.Line(p0, p1), color="#222222", line_width=3, lighting=False)
            head = 0.045 * self.edge
            for p, d in ((p0, (1, 0, 0)), (p1, (-1, 0, 0))):
                cone = pv.Cone(center=p + np.array(d) * head / 2, direction=(-d[0], 0, 0), height=head,
                               radius=head * 0.33, resolution=12)
                self.pl.add_mesh(cone, color="#222222", lighting=False)
            self.scale_pts = ((p0 + p1) / 2, off)
        self.pl.camera.parallel_projection = True
        self.pl.camera.parallel_scale = ps_mm
        self.pl.camera.up = (0, 0, 1)
        self.set_view(V1.AZ0)

    def _build_vertex_map(self):
        """Sparse (n_vertices x n_habitat) matrix: row = 1/count over the habitat voxels within 2 voxels of the vertex."""
        arr, idx, side = self.run.snap[self.soil]
        grid = tuple(side["grid"])
        hab = np.stack(np.unravel_index(idx, grid), axis=1).astype(np.float64)      # voxel coordinates (C order)
        pts = np.asarray(self.surf.points, dtype=np.float64) / self.vox            # vertex positions in voxel units
        tree = cKDTree(hab)
        rows, cols = [], []
        step = 100000
        for a in range(0, len(pts), step):
            lists = tree.query_ball_point(pts[a:a + step], NEIGHBOUR_RADIUS_VOX)
            cnt = np.fromiter((len(l) for l in lists), dtype=np.int64, count=len(lists))
            rows.append(np.repeat(np.arange(a, a + len(lists), dtype=np.int32), cnt))
            cols.append(np.fromiter((j for l in lists for j in l), dtype=np.int32, count=int(cnt.sum())))
        rows, cols = np.concatenate(rows), np.concatenate(cols)
        count = np.bincount(rows, minlength=len(pts)).astype(np.float32)
        data = (1.0 / count[rows]).astype(np.float32)
        self.wmat = csr_matrix((data, (rows, cols)), shape=(len(pts), len(idx)))
        self.vertex_stats = {"n_vertices": self.n_vertices, "n_habitat_voxels": int(len(idx)),
                             "vertices_without_habitat_neighbour": int((count == 0).sum()),
                             "mean_neighbours_per_vertex": float(count.mean()), "nnz": int(self.wmat.nnz)}

    def habitat_vec(self, s):
        arr, idx, side = self.run.snap[self.soil]
        s = min(max(s, 0.0), arr.shape[0] - 1.0)
        k = int(np.floor(s))
        k2 = min(k + 1, arr.shape[0] - 1)
        w = s - k
        return (1.0 - w) * arr[k].astype(np.float32) + w * arr[k2].astype(np.float32)

    def vertex_values(self, s):
        return self.wmat @ self.habitat_vec(s)

    def render(self, az_deg, s=None, pore_op=None):
        """RGBA image (h, w, 4); s=None -> structure colour (#7FA3C0) everywhere."""
        self.set_view(az_deg)
        rgb = self.surf.point_data["rgb"]
        if s is None:
            rgb[:] = C0.astype(np.uint8)
        else:
            rgb[:] = np.rint(ramp_rgb(wall_t(self.vertex_values(s), self.run.A_wall))).astype(np.uint8)
        rgb.VTKObject.Modified()
        self.surf.Modified()
        self.pore_actor.mapper.Modified()
        self.pl.render()
        return self.pl.screenshot(transparent_background=True, return_img=True)


def compute_a_wall(cubes, nbins=2_000_000, chunk=24):
    """99.5th percentile of the nonzero vertex values over both soils and all stored steps (streamed histogram)."""
    hi = max(float(np.asarray(cubes[s].run.snap[s][0]).max()) for s in "SV")
    hist = np.zeros(nbins, dtype=np.int64)
    n_nonzero, vmax = 0, 0.0
    for soil in "SV":
        cube = cubes[soil]
        arr = cube.run.snap[soil][0]
        for a in range(0, arr.shape[0], chunk):
            v = np.asarray(cube.wmat @ arr[a:a + chunk].astype(np.float32).T)       # (n_vertices, chunk)
            v = v[v > 0]
            n_nonzero += v.size
            vmax = max(vmax, float(v.max()) if v.size else 0.0)
            hist += np.bincount(np.minimum((v / hi * nbins).astype(np.int64), nbins - 1), minlength=nbins)
    cum = np.cumsum(hist)
    j = int(np.searchsorted(cum, WALL_PERCENTILE / 100.0 * n_nonzero))
    prev = cum[j - 1] if j else 0
    frac = (WALL_PERCENTILE / 100.0 * n_nonzero - prev) / max(hist[j], 1)
    a_wall = (j + frac) * hi / nbins
    return {"A_wall": float(a_wall), "percentile": WALL_PERCENTILE, "n_nonzero_values": int(n_nonzero),
            "max_vertex_value": vmax, "histogram_bins": nbins, "histogram_upper": hi,
            "method": "streamed histogram over all stored steps (0..780) of both soils; vertex value = mean poster-unit activity of habitat "
                      "voxels within 2 voxels; nonzero values only"}


class RendererV2(V1.Renderer):
    def __init__(self, run):
        self.run = run
        self.cubes = {s: CubeSceneV2(run, s) for s in "SV"}
        run.A_wall = self.load_wall(run)
        self.zoom = V1.ZoomScene(run)
        self.card = V1.Card(run)
        self.zoom_img = None
        self.cache = {}

    def load_wall(self, run):
        p = run.base / "render_v2" / "a_wall.json"
        if p.exists():
            return json.loads(p.read_text())["A_wall"]
        t0 = time.time()
        stats = compute_a_wall(self.cubes)
        stats["seconds"] = time.time() - t0
        stats["vertex_maps"] = {SOIL: self.cubes[s].vertex_stats for s, SOIL in (("S", "Sand"), ("V", "Vertisol"))}
        p.parent.mkdir(exist_ok=True)
        p.write_text(json.dumps(stats, indent=2))
        print("A_wall", stats["A_wall"], f"({stats['seconds']:.0f}s)", flush=True)
        return stats["A_wall"]

    def cube_layer(self, az, s, alpha=1.0, pore_op=None):
        return super().cube_layer(az, s, alpha, pore_op)

    def legend_sim(self, img):
        d = ImageDraw.Draw(img)
        f = font(28)
        d.text((W / 2, 783), LEGEND_TITLE, font=f, fill=C["text"], anchor="mm")
        y, chip, gap = 822, 40, 0
        lab_l, lab_r = "inactive", "high"
        wl, wr = f.getlength(lab_l), f.getlength(lab_r)
        total = wl + 14 + len(RAMP_T) * chip + (len(RAMP_T) - 1) * gap + 14 + wr
        x = (W - total) / 2
        d.text((x, y), lab_l, font=f, fill=C["text2"], anchor="lm")
        x += wl + 14
        for t in RAMP_T:
            d.rectangle([x, y - 13, x + chip, y + 13], fill=tuple(int(round(c)) for c in ramp_rgb(t)))
            x += chip + gap
        x += 12
        d.text((x, y), lab_r, font=f, fill=C["text2"], anchor="lm")


def render_params_v2(run):
    prm = V1.render_params(run.A_max)
    for k in ("activity_color", "activity_opacity_transfer", "pore_opacity", "pore_opacity_structure", "pore_opacity_simulation",
              "pore_opacity_fade_s", "legend_chip_alphas_over_white", "volume_unit_distance_vox"):
        prm.pop(k, None)
    prm.update({"version": "v2 (pore surface coloured by activity; no activity volume)",
                "pore_color_inactive": C["pore"], "pore_color_wall": C["act"],
                "pore_opacity": PORE_OPACITY_V2, "pore_opacity_note": "one value for both soils and both segments; no fade",
                "pore_lighting": {"ambient": AMBIENT, "diffuse": DIFFUSE, "specular": SPECULAR, "depth_peeling": True},
                "vertex_activity": {"neighbour_radius_vox": NEIGHBOUR_RADIUS_VOX, "habitat": "K > 0 (stored habitat voxels)",
                                    "value": "mean poster-unit activity of habitat voxels within radius, interpolated linearly between steps"},
                "colour": "blend #7FA3C0 -> #2E9E5B with t = sqrt(min(value / A_wall, 1))", "A_wall": run.A_wall,
                "legend": {"title": LEGEND_TITLE, "chips_t": list(RAMP_T), "labels": ["inactive", "high"]}})
    return prm


def sha256_file(p):
    return V1.sha256_file(p)


def full(run, rr):
    import platform
    import subprocess
    import sys
    import imageio_ffmpeg
    import scipy
    import cupy
    import matplotlib as mpl
    import PIL
    out = run.base / "render_v2"
    mp4, prev, thumb = out / "soil_respiration_sim_v2.mp4", out / "soil_respiration_sim_v2_preview_540x676.mp4", out / "thumbnail_t22.76s.png"
    if mp4.exists():
        raise SystemExit(f"{mp4} exists: refusing to overwrite")
    ff = imageio_ffmpeg.get_ffmpeg_exe()
    t0 = time.time()
    proc = subprocess.Popen([ff, "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-",
                             "-an", "-c:v", "libx264", "-preset", "veryfast", "-crf", "18", "-pix_fmt", "yuv420p",
                             "-r", str(FPS), "-movflags", "+faststart", str(mp4)], stdin=subprocess.PIPE)
    for i in range(N_FRAMES):
        im = rr.frame(i / FPS)
        assert im.size == (W, H) and im.mode == "RGB"
        proc.stdin.write(im.tobytes())
        if i % 60 == 0:
            print(f"frame {i}/{N_FRAMES}  {time.time() - t0:.0f}s", flush=True)
    proc.stdin.close()
    if proc.wait() != 0:
        raise SystemExit("ffmpeg failed")
    t_render = time.time() - t0
    subprocess.check_call([ff, "-y", "-i", str(mp4), "-an", "-vf", "scale=540:676:flags=lanczos", "-c:v", "libx264",
                           "-preset", "veryfast", "-crf", "23", "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(prev)])
    rr.frame(22.76).save(thumb)
    nfr, secs = imageio_ffmpeg.count_frames_and_secs(str(mp4))
    assert nfr == N_FRAMES and abs(secs - DUR) < 1e-3, (nfr, secs)
    wall = json.loads((out / "a_wall.json").read_text())
    man = {"run_id": run.rid, "version": "v2", "v1_untouched": "../manifest.json and ../soil_respiration_sim.mp4",
           "A_wall": run.A_wall, "A_wall_details": wall, "pore_opacity": PORE_OPACITY_V2,
           "video": {"file": mp4.name, "sha256": sha256_file(mp4), "bytes": mp4.stat().st_size, "size": [W, H], "fps": FPS,
                     "frames": nfr, "seconds": secs, "codec": "H.264 yuv420p crf18 veryfast faststart, no audio"},
           "preview": {"file": prev.name, "sha256": sha256_file(prev), "size": [540, 676]},
           "thumbnail": {"file": thumb.name, "t_s": 22.76, "sha256": sha256_file(thumb)},
           "render_params_file": "qa/render_params.json", "render_seconds": t_render, "work_clone_path": str(V1.Path.cwd()),
           "software": {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__,
                        "scipy": scipy.__version__, "matplotlib": mpl.__version__, "pillow": PIL.__version__,
                        "pyvista": pv.__version__, "vtk": vtk.vtkVersion.GetVTKVersion(), "cupy": cupy.__version__,
                        "ffmpeg": subprocess.run([ff, "-version"], capture_output=True, text=True).stdout.splitlines()[0]}}
    (out / "manifest.json").write_text(json.dumps(man, indent=2))
    print(json.dumps({k: man[k] for k in ("video", "preview", "render_seconds")}, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stills", action="store_true")
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    run = V1.Run()
    out = run.base / "render_v2"
    out.mkdir(exist_ok=True)
    rr = RendererV2(run)
    if args.stills:
        qa = out / "qa"
        qa.mkdir(exist_ok=True)
        (qa / "render_params.json").write_text(json.dumps(render_params_v2(run), indent=2))
        imgs = []
        for t in V1.STILL_TIMES:
            t0 = time.time()
            im = rr.frame(t)
            im.save(qa / f"still_t{t:05.2f}s.png")
            imgs.append(im)
            print("t=%.2f %.1fs" % (t, time.time() - t0), flush=True)
        sheet = Image.new("RGB", (3 * W // 2, 2 * H // 2), "white")
        for i, im in enumerate(imgs):
            sheet.paste(im.resize((W // 2, H // 2), Image.LANCZOS), ((i % 3) * W // 2, (i // 3) * H // 2))
        sheet.save(qa / "contact_sheet.png")
    if args.full:
        full(run, rr)


if __name__ == "__main__":
    main()
