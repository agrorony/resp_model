"""Sim-video steps 3-4: frame renderer (stills for QA, then full encode). Run from the repo root.
   python sim_video_render.py --stills
   python sim_video_render.py --full
All inputs come from results/video_sim/<run_id>/ (run_id from results/video_sim/run_id.txt);
snapshots whose sidecar run_id differs are refused."""
from __future__ import annotations

import argparse
import json
import os
import textwrap
import time
from pathlib import Path

import matplotlib
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter

matplotlib.use("Agg")
from matplotlib.figure import Figure  # noqa: E402

import pyvista as pv  # noqa: E402
import vtk  # noqa: E402

import packing3d as P  # noqa: E402
import sim_video_prep as PREP  # noqa: E402
import stage23_run as S23  # noqa: E402

W, H, FPS, DUR = 1080, 1350, 30, 60.0
N_FRAMES = int(FPS * DUR)
FONT_DIR = Path(matplotlib.get_data_path()) / "fonts" / "ttf"

C = {"bar": "#1F4E5A", "S": "#D97B4F", "V": "#6B4F35", "pore": "#7FA3C0", "act": "#2E9E5B", "fine": "#B8AFA3",
     "outline": "#9A9A9A", "text": "#333333", "text2": "#666666", "edge": "#555555", "grid": "#DDDDDD"}
SOIL_NAME = {"S": "Sand", "V": "Vertisol"}
SOIL_LABEL = {"S": "Sand (Rehovot)", "V": "Vertisol (Bnei Re'em)"}
VP = {"S": (20, 130, 520, 590), "V": (540, 130, 520, 590)}   # x, y, w, h of the two cube viewports
SIM_T0, SIM_T1, SIM_DAYS = 17.0, 53.0, 15.0
ORBIT_T0, ORBIT_T1, AZ0, AZ1, ELEV = 4.0, 53.0, 45.0, 135.0, 25.0
PORE_SIGMA = 0.7
PORE_OPACITY = 0.18
PORE_OPACITY_SIM = 0.08
PORE_FADE = (16.5, 17.5)
OPACITY_FLOOR, OPACITY_MAX = 0.005, 0.85
OLD_OPACITY_FLOOR = 0.03
UNIT_DIST_VOX = 12.0          # VTK scalar-opacity unit distance, in voxels (same for both soils and every frame)
PARALLEL_SCALE_MM = 1.33
CHIP_ALPHAS = (0.12, 0.3, 0.5, 0.7, 0.95)


def font(size, bold=False):
    return ImageFont.truetype(str(FONT_DIR / ("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf")), size)


def hex_rgb(h):
    return tuple(int(h[i:i + 2], 16) for i in (1, 3, 5))


def clip01(x):
    return float(min(1.0, max(0.0, x)))


def opacity_sqrt(a, a_max):
    """Display transfer function: 0.85*sqrt(a/A_max), 0 below 0.005*A_max, clipped above A_max."""
    r = np.clip(np.asarray(a, dtype=np.float64) / a_max, 0.0, 1.0)
    return np.where(r < OPACITY_FLOOR, 0.0, OPACITY_MAX * np.sqrt(r))


def opacity_linear_old(a, a_max):
    """Previous (QA round 1) transfer function, used only for the before/after comparison."""
    r = np.clip(np.asarray(a, dtype=np.float64) / a_max, 0.0, 1.0)
    return np.clip(OPACITY_MAX * (r - OLD_OPACITY_FLOOR) / (1.0 - OLD_OPACITY_FLOOR), 0.0, None)


def pore_opacity(t, mode):
    if mode != "sim":
        return PORE_OPACITY
    f = clip01((t - PORE_FADE[0]) / (PORE_FADE[1] - PORE_FADE[0]))
    return PORE_OPACITY + (PORE_OPACITY_SIM - PORE_OPACITY) * f


# --------------------------------------------------------------------------- data
class Run:
    def __init__(self):
        self.rid = PREP.get_run_id()
        self.base = PREP.VIDEO / self.rid
        self.sel = json.loads((self.base / "selection.json").read_text())
        self.man = json.loads((self.base / "manifest.json").read_text())
        self.A_max = float(self.man["A_max"])
        self.keys = self.sel["selected_keys"]
        self.snap = {}
        self.curves = {}
        for soil, key in self.keys.items():
            side = json.loads((self.base / "snapshots" / f"{key}_activity_f16.json").read_text())
            if side["run_id"] != self.rid:
                raise RuntimeError(f"snapshot run_id {side['run_id']} != {self.rid}: refusing {key}")
            arr = np.load(self.base / "snapshots" / f"{key}_activity_f16.npy", mmap_mode="r")
            assert list(arr.shape) == side["shape"] and arr.dtype == np.float16
            idx = np.load(self.base / "snapshots" / side["habitat_index_file"]).astype(np.int64)
            self.snap[soil] = (arr, idx, side)
            tr = np.load(self.base / f"{key}_driver_trace.npz")
            self.curves[soil] = tr["plotted_curve"]

    def field(self, soil, s):
        """Full 100^3 float32 activity (poster units) at fractional step s (linear interpolation)."""
        arr, idx, side = self.snap[soil]
        s = min(max(s, 0.0), arr.shape[0] - 1.0)
        k = int(np.floor(s))
        k2 = min(k + 1, arr.shape[0] - 1)
        w = s - k
        v = (1.0 - w) * arr[k].astype(np.float32) + w * arr[k2].astype(np.float32)
        full = np.zeros(int(np.prod(side["grid"])), dtype=np.float32)
        full[idx] = v
        return full.reshape(side["grid"])


# --------------------------------------------------------------------------- cube scenes
class CubeScene:
    def __init__(self, run, soil, ps_mm=PARALLEL_SCALE_MM):
        key = run.keys[soil]
        cfg = json.loads((S23.JOB_CONFIGS / f"{key}.json").read_text())
        st = S23._load_structure(cfg["structure_id"], np)
        self.soil, self.run = soil, run
        self.n = st.n
        self.vox = st.vox_um / 1000.0
        n = self.n
        pore = (st.phase == P.PORE).astype(np.float32)
        smooth = gaussian_filter(pore, PORE_SIGMA)
        self.pl = pv.Plotter(off_screen=True, window_size=(VP[soil][2], VP[soil][3]))
        self.pl.set_background("white")
        self.pl.enable_depth_peeling(number_of_peels=8, occlusion_ratio=0.0)
        g = pv.ImageData(dimensions=(n, n, n), spacing=(self.vox,) * 3, origin=(0, 0, 0))
        g.point_data["pore"] = smooth.ravel(order="F")
        surf = g.contour([0.5], scalars="pore")
        self.pore_actor = self.pl.add_mesh(surf, color=C["pore"], opacity=PORE_OPACITY, specular=0.0, lighting=False,
                                           smooth_shading=True, show_scalar_bar=False)
        self.pore_tris = int(surf.n_cells)
        # activity volume (single colour, opacity transfer on activity)
        self.vgrid = pv.ImageData(dimensions=(n, n, n), spacing=(self.vox,) * 3, origin=(0, 0, 0))
        self.vgrid.point_data["a"] = np.zeros(n ** 3, dtype=np.float32)
        self.vol = self.pl.add_volume(self.vgrid, scalars="a", clim=[0.0, run.A_max], opacity="linear",
                                      show_scalar_bar=False, shade=False)
        otf = vtk.vtkPiecewiseFunction()
        lo_a = OPACITY_FLOOR * run.A_max
        otf.AddPoint(0.0, 0.0)
        otf.AddPoint(lo_a, 0.0)
        for a_ in np.geomspace(lo_a + run.A_max / 8000.0, run.A_max, 120):
            otf.AddPoint(float(a_), float(opacity_sqrt(a_, run.A_max)))
        otf.ClampingOn()
        ctf = vtk.vtkColorTransferFunction()
        rgb = [c / 255.0 for c in hex_rgb(C["act"])]
        ctf.AddRGBPoint(0.0, *rgb)
        ctf.AddRGBPoint(run.A_max, *rgb)
        prop = self.vol.prop
        prop.SetScalarOpacity(otf)
        prop.SetColor(ctf)
        prop.SetScalarOpacityUnitDistance(UNIT_DIST_VOX * self.vox)
        prop.ShadeOff()
        prop.SetInterpolationTypeToLinear()
        self.vol_data = self.vol.mapper.dataset
        # outline and scale bar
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
        self.set_view(AZ0)

    def set_view(self, az_deg):
        az, el = np.radians(az_deg), np.radians(ELEV)
        d = 12.0
        cam = self.pl.camera
        cam.focal_point = tuple(self.center)
        cam.position = tuple(self.center + d * np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)]))
        cam.up = (0, 0, 1)
        self.pl.reset_camera_clipping_range()

    def render(self, az_deg, s=None, pore_op=PORE_OPACITY):
        """RGBA image (h, w, 4); s=None -> pore space only."""
        self.set_view(az_deg)
        self.pore_actor.GetProperty().SetOpacity(pore_op)
        if s is None:
            self.vol.SetVisibility(False)
        else:
            self.vol.SetVisibility(True)
            arr = self.vol_data.point_data["a"]
            arr[:] = self.run.field(self.soil, s).ravel(order="F")
            arr.VTKObject.Modified()
            self.vol_data.Modified()
            self.vol.mapper.Modified()
        self.pl.render()
        return self.pl.screenshot(transparent_background=True, return_img=True)

    def project(self, pt):
        r = self.pl.renderer
        c = vtk.vtkCoordinate()
        c.SetCoordinateSystemToWorld()
        c.SetValue(*pt)
        x, y = c.GetComputedDoubleDisplayValue(r)
        return x, self.pl.window_size[1] - y


class ZoomScene:
    """10^3-voxel block of the Sand crop as individual cubes (mineral hidden)."""

    def __init__(self, run):
        key = run.keys["S"]
        cfg = json.loads((S23.JOB_CONFIGS / f"{key}.json").read_text())
        st = S23._load_structure(cfg["structure_id"], np)
        ph = st.phase
        n, b = st.n, 10
        nb = n // b
        best, best_idx, best_fr = -1.0, None, None
        for i in range(nb):
            for j in range(nb):
                for k in range(nb):
                    blk = ph[i * b:(i + 1) * b, j * b:(j + 1) * b, k * b:(k + 1) * b]
                    fr = [float((blk == v).mean()) for v in (P.PORE, P.MATRIX, P.SOLID)]
                    m = min(fr)
                    if m > best + 1e-12:
                        best, best_idx, best_fr = m, (i, j, k), fr
        i, j, k = best_idx
        self.block = {"block_index_ijk": [i, j, k], "block_flat_index": i * nb * nb + j * nb + k, "voxel_origin": [i * b, j * b, k * b],
                      "fractions_pore_matrix_solid": best_fr, "min_fraction": best}
        blk = ph[i * b:(i + 1) * b, j * b:(j + 1) * b, k * b:(k + 1) * b]
        self.pl = pv.Plotter(off_screen=True, window_size=(W, 660))
        self.pl.set_background("white")
        g = pv.ImageData(dimensions=(b + 1,) * 3, spacing=(1, 1, 1), origin=(0, 0, 0))
        g.cell_data["phase"] = blk.ravel(order="F").astype(np.uint8)
        for code, col in ((P.PORE, C["pore"]), (P.MATRIX, C["fine"])):
            sub = g.extract_cells(np.nonzero(g.cell_data["phase"] == code)[0])
            if sub.n_cells:
                self.pl.add_mesh(sub, color=col, show_edges=True, edge_color=C["edge"], line_width=0.8,
                                 specular=0.0, ambient=0.75, diffuse=0.3, show_scalar_bar=False)
        self.pl.camera.parallel_projection = True
        self.pl.camera.parallel_scale = 8.4
        c = np.array([b / 2] * 3)
        az, el = np.radians(AZ0), np.radians(ELEV)
        self.pl.camera.focal_point = tuple(c)
        self.pl.camera.position = tuple(c + 40 * np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)]))
        self.pl.camera.up = (0, 0, 1)
        self.pl.reset_camera_clipping_range()

    def render(self):
        return self.pl.screenshot(transparent_background=True, return_img=True)


# --------------------------------------------------------------------------- curve card
class Card:
    X0, Y0, X1, Y1 = 40, 850, 1040, 1255

    def __init__(self, run):
        self.run = run
        self.w, self.h = self.X1 - self.X0, self.Y1 - self.Y0
        self.days = np.arange(len(run.curves["S"])) * PREP.DT / PREP.R_LIT
        self.fig = Figure(figsize=(self.w / 72, self.h / 72), dpi=72)
        self.fig.patch.set_alpha(0.0)
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        self.canvas = FigureCanvasAgg(self.fig)
        L, R, T, B = 160, 15, 62, 92
        self.ax = self.fig.add_axes([L / self.w, B / self.h, (self.w - L - R) / self.w, (self.h - T - B) / self.h])
        ax = self.ax
        ax.patch.set_alpha(0.0)
        ax.set_xlim(0, 19.0)
        ax.set_ylim(0, 2.25)
        ax.set_xticks([0, 3, 7, 10, 15])
        ax.set_yticks([0, 0.5, 1, 1.5, 2])
        ax.set_yticklabels(["0", "0.5", "1", "1.5", "2"])
        ax.tick_params(labelsize=26, length=6, width=1.5, color=C["text"], labelcolor=C["text"], pad=6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_linewidth(1.5)
            ax.spines[sp].set_color(C["text"])
        ax.set_xlabel("Incubation day", fontsize=30, color=C["text"], labelpad=6)
        ax.set_ylabel("Respiration rate\n(relative units)", fontsize=30, color=C["text"], labelpad=6, linespacing=1.05)
        self.fig.text(20 / self.w, 1 - 36 / self.h, "Respiration of the two crops above (sum over all voxels)",
                      fontsize=30, color=C["text"], va="center", ha="left")
        dash = (0, (6, 1.5, 1.5, 1.5))
        self.style = {"S": dict(color=C["S"], ls=dash, lw=4.5), "V": dict(color=C["V"], ls="-", lw=4.5)}
        self.past, self.future, self.dots, self.names = {}, {}, {}, {}
        for s in "SV":
            self.past[s], = ax.plot([], [], solid_capstyle="butt", **self.style[s])
            self.future[s], = ax.plot([], [], alpha=0.18, solid_capstyle="butt", **self.style[s])
            self.dots[s], = ax.plot([], [], "o", ms=16, color=C[s], mec=C[s], zorder=5)
            self.names[s] = ax.annotate(SOIL_NAME[s], xy=(0, 0), xytext=(14, 0), textcoords="offset points",
                                        fontsize=30, fontweight="bold", color=C[s], va="center", ha="left", annotation_clip=False)
        self.cursor = ax.axvline(0, color=C["bar"], lw=1.5, ls=(0, (4, 3)), zorder=1)
        self.ymax_px = None

    def draw(self, day):
        day = min(max(day, 0.0), SIM_DAYS)
        ax = self.ax
        i = int(np.searchsorted(self.days, day, side="right"))
        ys = {}
        for s in "SV":
            y = self.run.curves[s]
            xp_ = np.append(self.days[:i], day)
            yp = np.append(y[:i], np.interp(day, self.days, y))
            self.past[s].set_data(xp_, yp)
            xf = np.concatenate([[day], self.days[i:]])
            yf = np.concatenate([[np.interp(day, self.days, y)], y[i:]])
            self.future[s].set_data(xf, yf)
            ys[s] = float(np.interp(day, self.days, y))
            self.dots[s].set_data([day], [ys[s]])
        self.cursor.set_xdata([day, day])
        # soil names: push apart if closer than 40 px
        px_per_unit = ax.get_window_extent().height / 2.25
        off = {s: 0.0 for s in "SV"}
        gap = abs(ys["S"] - ys["V"]) * px_per_unit
        if gap < 40:
            push = (40 - gap) / 2
            upper = "S" if ys["S"] >= ys["V"] else "V"
            lower = "V" if upper == "S" else "S"
            off[upper], off[lower] = push, -push
        for s in "SV":
            self.names[s].xy = (day, ys[s])
            self.names[s].set_position((14, off[s]))
        self.canvas.draw()
        return Image.fromarray(np.asarray(self.canvas.buffer_rgba()).copy(), "RGBA")


# --------------------------------------------------------------------------- compositor
class Renderer:
    def __init__(self, run):
        self.run = run
        self.cubes = {s: CubeScene(run, s) for s in "SV"}
        self.zoom = ZoomScene(run)
        self.card = Card(run)
        self.zoom_img = None
        self.cache = {}

    # -- cubes
    def cube_layer(self, az, s, alpha=1.0, pore_op=PORE_OPACITY):
        layer = Image.new("RGBA", (W, H), (255, 255, 255, 0))
        for soil in "SV":
            img = Image.fromarray(self.cubes[soil].render(az, s, pore_op), "RGBA")
            if alpha < 1.0:
                a = np.asarray(img).copy()
                a[..., 3] = (a[..., 3] * alpha).astype(np.uint8)
                img = Image.fromarray(a, "RGBA")
            x, y, w, h = VP[soil]
            layer.alpha_composite(img, (x, y))
        return layer

    def az_of(self, t):
        if t <= ORBIT_T0:
            return AZ0
        if t >= ORBIT_T1:
            return AZ1
        return AZ0 + (AZ1 - AZ0) * (t - ORBIT_T0) / (ORBIT_T1 - ORBIT_T0)

    # -- text helpers
    @staticmethod
    def text_c(d, xy, txt, f, fill, anchor="mm"):
        d.text(xy, txt, font=f, fill=fill, anchor=anchor)

    @staticmethod
    def wrap(txt, f, maxw):
        words, lines, cur = txt.split(" "), [], ""
        for w_ in words:
            trial = (cur + " " + w_).strip()
            if f.getlength(trial) <= maxw:
                cur = trial
            else:
                lines.append(cur)
                cur = w_
        lines.append(cur)
        return lines

    def caption(self, d, l1, l2, cy=1052):
        f1, f2 = font(34), font(28)
        lines1 = self.wrap(l1, f1, 1000)
        lines2 = self.wrap(l2, f2, 1000)
        total = len(lines1) * 44 + 18 + len(lines2) * 36
        y = cy - total / 2
        for ln in lines1:
            d.text((W / 2, y + 22), ln, font=f1, fill=C["text"], anchor="mm")
            y += 44
        y += 18
        for ln in lines2:
            d.text((W / 2, y + 18), ln, font=f2, fill=C["text2"], anchor="mm")
            y += 36

    # -- layers
    def top_bar(self, img):
        d = ImageDraw.Draw(img)
        d.rectangle([0, 0, W, 110], fill=C["bar"])
        d.text((W / 2, 55), "Only the pore structure differs", font=font(44, True), fill="white", anchor="mm")

    def soil_labels(self, d):
        f = font(34, True)
        for soil in "SV":
            x, y, w, h = VP[soil]
            cx, ly = x + w / 2, 745
            tw = f.getlength(SOIL_LABEL[soil])
            x0 = cx - (tw + 22 + 12) / 2
            d.ellipse([x0, ly - 11, x0 + 22, ly + 11], fill=C[soil])
            d.text((x0 + 22 + 12, ly), SOIL_LABEL[soil], font=f, fill=C["text"], anchor="lm")

    def legend_sim(self, img):
        d = ImageDraw.Draw(img, "RGBA")
        f = font(28)
        y = 800
        x = 40
        d.text((x, y), "Microbial activity", font=f, fill=C["text"], anchor="lm")
        x += f.getlength("Microbial activity") + 16
        d.text((x, y), "low", font=f, fill=C["text2"], anchor="lm")
        x += f.getlength("low") + 10
        r, g, b = hex_rgb(C["act"])
        for a in CHIP_ALPHAS:
            blend = tuple(int(round(a * c + (1.0 - a) * 255)) for c in (r, g, b))
            d.rectangle([x, y - 13, x + 30, y + 13], fill=blend + (255,))
            x += 32
        x += 6
        d.text((x, y), "high", font=f, fill=C["text2"], anchor="lm")
        x += f.getlength("high") + 40
        r, g, b = hex_rgb(C["pore"])
        blend = tuple(int(round(0.45 * c + 0.55 * 255)) for c in (r, g, b))
        d.rectangle([x, y - 13, x + 30, y + 13], fill=blend + (255,))
        x += 30 + 10
        d.text((x, y), "Pore space (µCT)", font=f, fill=C["text"], anchor="lm")
        self._legend_right = x + f.getlength("Pore space (µCT)")

    def legend_zoom(self, img):
        d = ImageDraw.Draw(img)
        f = font(30)
        items = [("Pore", C["pore"]), ("Fine matrix", C["fine"])]
        total = sum(f.getlength(t) + 30 + 12 for t, _ in items) + 60
        x = (W - total) / 2
        for t, col in items:
            d.rectangle([x, 800 - 15, x + 30, 800 + 15], fill=col, outline=C["edge"])
            d.text((x + 42, 800), t, font=f, fill=C["text"], anchor="lm")
            x += 42 + f.getlength(t) + 60

    def footer(self, img):
        d = ImageDraw.Draw(img)
        f = font(24)
        d.text((W / 2, 1292), "Model output, relative units. Days mapped with r_max = 2.6 d⁻¹.", font=f, fill=C["text2"], anchor="mm")
        d.text((W / 2, 1320), "One 1.5 mm crop per soil: the crop closest to its soil's 8-crop mean (poster panel 5a).",
               font=f, fill=C["text2"], anchor="mm")

    def card_layer(self, img, day, alpha=1.0):
        card = self.card.draw(day)
        layer = Image.new("RGBA", (W, H), (255, 255, 255, 0))
        ld = ImageDraw.Draw(layer)
        ld.rounded_rectangle([Card.X0, Card.Y0, Card.X1, Card.Y1], radius=16, fill=(255, 255, 255, 255), outline=hex_rgb(C["grid"]) + (255,), width=2)
        layer.alpha_composite(card, (Card.X0, Card.Y0))
        if alpha < 1.0:
            a = np.asarray(layer).copy()
            a[..., 3] = (a[..., 3] * alpha).astype(np.uint8)
            layer = Image.fromarray(a, "RGBA")
        img.alpha_composite(layer)

    def scale_label(self, img, soil_scene, fade):
        if soil_scene.scale_pts is None:
            return
        mid, off = soil_scene.scale_pts
        x, y = soil_scene.project(mid)
        vx, vy, vw, vh = VP["S"]
        layer = Image.new("RGBA", (W, H), (255, 255, 255, 0))
        ImageDraw.Draw(layer).text((vx + x, vy + y + 26), "1.5 mm", font=font(28), fill=hex_rgb("#222222") + (int(255 * fade),), anchor="mm")
        img.alpha_composite(layer)

    # -- frames
    def scene_frame(self, t, mode):
        """mode: 'structure' | 'sim'. Returns RGBA canvas for t (cubes, bar, labels, caption/legend/card)."""
        img = Image.new("RGBA", (W, H), (255, 255, 255, 255))
        self.top_bar(img)
        az = self.az_of(t)
        if mode == "structure":
            fade = clip01(t - 4.0)
            img.alpha_composite(self.cube_layer(az, None, fade, pore_opacity(t, mode)))
            d = ImageDraw.Draw(img)
            self.soil_labels(d)
            self.caption(d, "Pore space of a 1.5 mm µCT crop of each soil", "15 µm voxels, 100 × 100 × 100", cy=1052)
            self.scale_label(img, self.cubes["S"], fade)
        else:
            day = SIM_DAYS * clip01((t - SIM_T0) / (SIM_T1 - SIM_T0))
            s = 52.0 * day
            img.alpha_composite(self.cube_layer(az, s, 1.0, pore_opacity(t, mode)))
            d = ImageDraw.Draw(img)
            self.soil_labels(d)
            self.legend_sim(img)
            d = ImageDraw.Draw(img)
            d.text((1040, 165), f"Day {day:.1f}", font=font(52, True), fill=C["bar"], anchor="rm")
            self.scale_label(img, self.cubes["S"], 1.0)
            self.card_layer(img, day, clip01((t - 16.5) / 0.5))
        self.footer(img)
        return img

    def zoom_frame(self):
        if self.zoom_img is None:
            img = Image.new("RGBA", (W, H), (255, 255, 255, 255))
            self.top_bar(img)
            z = Image.fromarray(self.zoom.render(), "RGBA")
            img.alpha_composite(z, (0, 130))
            self.legend_zoom(img)
            d = ImageDraw.Draw(img)
            self.caption(d, "1 voxel = 15 µm. Each voxel is pore, fine matrix or mineral (hidden here).",
                         "Microbes grow in pores. Organic matter dissolves from the matrix and diffuses into the pores.", cy=1052)
            self.footer(img)
            self.zoom_img = img
        return self.zoom_img

    def title_frame(self):
        img = Image.new("RGBA", (W, H), (255, 255, 255, 255))
        d = ImageDraw.Draw(img)
        d.text((W / 2, 470), "Inside the respiration model", font=font(60, True), fill=C["bar"], anchor="mm")
        d.text((W / 2, 590), "Same rules, same organic matter, same initial biomass.", font=font(36), fill=C["text"], anchor="mm")
        d.text((W / 2, 645), "Only the pore structure differs.", font=font(36, True), fill=C["text"], anchor="mm")
        f = font(30)
        parts = [("dot", "S"), ("txt", "Sand (Rehovot)"), ("txt", " and "), ("dot", "V"), ("txt", "Vertisol (Bnei Re'em)"), ("txt", ", 3D µCT crops")]
        tot = sum(24 + 8 if k == "dot" else f.getlength(v) for k, v in parts)
        x = (W - tot) / 2
        for k, v in parts:
            if k == "dot":
                d.ellipse([x, 740 - 10, x + 20, 740 + 10], fill=C[v])
                x += 28
            else:
                d.text((x, 740), v, font=f, fill=C["text2"], anchor="lm")
                x += f.getlength(v)
        d.text((W / 2, 1255), "Rony Schwartz, Yael Mishael, Maoz Dor · ISSS 2026", font=font(28), fill=C["text2"], anchor="mm")
        return img

    def takehome(self, base, t):
        a = clip01((t - 54.0) / 0.75)
        if a <= 0:
            return base
        ov = Image.new("RGBA", (W, H), (255, 255, 255, 0))
        d = ImageDraw.Draw(ov)
        d.rectangle([0, 110, W, 830], fill=(255, 255, 255, int(round(0.94 * 255 * a))))
        f1, f2, f3, f4 = font(46, True), font(34), font(30), font(28)
        ink = lambda col: hex_rgb(col) + (int(255 * a),)
        lines = self.wrap("Pore structure alone changes the shape of the respiration curve", f1, 960)
        y = 255
        for ln in lines:
            d.text((W / 2, y), ln, font=f1, fill=ink(C["bar"]), anchor="mm")
            y += 60
        y += 25
        sel = self.run.sel["soils"]
        s_pk, v_pk = sel["S"]["crops"][sel["S"]["selected"]], sel["V"]["crops"][sel["V"]["selected"]]
        if s_pk["peak_day"] < v_pk["peak_day"] and s_pk["peak"] > v_pk["peak"] and v_pk["end"] < s_pk["end"]:
            for ln in self.wrap("Sand peaks early and sharply. Vertisol rises slowly to a lower plateau.", f2, 960):
                d.text((W / 2, y), ln, font=f2, fill=ink(C["text"]), anchor="mm")
                y += 46
        y += 35
        d.text((W / 2, y), "A model result, not a fit to the measurements.", font=f3, fill=ink(C["text2"]), anchor="mm")
        y += 70
        d.text((W / 2, y), "Code: github.com/agrorony/resp_model", font=f4, fill=ink(C["bar"]), anchor="mm")
        out = base.copy()
        out.alpha_composite(ov)
        return out

    def frame(self, t):
        if t < 3.5:
            img = self.title_frame()
        elif t < 4.0:
            under = self.scene_frame(4.0, "structure")
            ti = self.title_frame()
            img = Image.blend(under, ti, 1.0 - (t - 3.5) / 0.5)
        elif t < 12.0:
            img = self.scene_frame(t, "structure")
        elif t < 12.75:
            img = Image.blend(self.scene_frame(t, "structure"), self.zoom_frame(), (t - 12.0) / 0.75)
        elif t < 16.25:
            img = self.zoom_frame()
        elif t < 17.0:
            img = Image.blend(self.zoom_frame(), self.scene_frame(t, "sim"), (t - 16.25) / 0.75)
        elif t < 53.0:
            img = self.scene_frame(t, "sim")
        else:
            key = "frozen"
            if key not in self.cache:
                self.cache[key] = self.scene_frame(53.0, "sim")
            img = self.takehome(self.cache[key], t)
        return img.convert("RGB")


STILL_TIMES = (2.0, 8.0, 14.5, 22.76, 35.48, 58.0)


def render_params(a_max=None):
    prm = {"size": [W, H], "fps": FPS, "duration_s": DUR, "frames": N_FRAMES, "pore_sigma_vox": PORE_SIGMA,
            "pore_opacity": PORE_OPACITY, "pore_color": C["pore"], "activity_color": C["act"],
            "activity_opacity_transfer": {
                "kind": "square-root (display choice, same for both soils and every frame)",
                "formula": "opacity = 0.85 * sqrt(a / A_max); opacity = 0 for a < 0.005 * A_max; a clipped at A_max",
                "floor_frac_of_Amax": OPACITY_FLOOR, "opacity_max": OPACITY_MAX, "single_colour": C["act"],
                "A_max": None, "previous": "linear, floor 0.03*A_max, 0.85 at A_max (QA round 1)"},
            "pore_opacity_structure": PORE_OPACITY, "pore_opacity_simulation": PORE_OPACITY_SIM,
            "pore_opacity_fade_s": list(PORE_FADE), "zoom_lighting": {"ambient": 0.75, "diffuse": 0.3, "specular": 0.0},
            "legend_chip_alphas_over_white": list(CHIP_ALPHAS),
            "volume_unit_distance_vox": UNIT_DIST_VOX, "parallel_scale_mm": PARALLEL_SCALE_MM,
            "orbit_s": [ORBIT_T0, ORBIT_T1], "azimuth_deg": [AZ0, AZ1], "elevation_deg": ELEV,
            "sim_s": [SIM_T0, SIM_T1], "sim_days": SIM_DAYS, "viewports": VP,
            "pyvista": pv.__version__, "vtk": vtk.vtkVersion.GetVTKVersion()}
    prm["activity_opacity_transfer"]["A_max"] = a_max
    return prm


def opacity_share(run, days=(2.4, 7.7), thresh=0.05):
    """Share of each cube's total activity that sits in voxels whose transfer-function opacity is < thresh."""
    out = {"threshold_opacity": thresh, "A_max": run.A_max, "steps_per_day": 52.0, "soils": {}}
    for soil in "SV":
        out["soils"][SOIL_NAME[soil]] = {}
        for d in days:
            a = run.field(soil, 52.0 * d).astype(np.float64)
            tot = float(a.sum())
            row = {"total_activity": tot}
            for name, fn in (("before_linear_floor0.03", opacity_linear_old), ("after_sqrt_floor0.005", opacity_sqrt)):
                lo = fn(a, run.A_max) < thresh
                row[name] = float(a[lo].sum() / tot)
                row[name + "_habitat_voxel_share_below"] = float(lo[a > 0].mean())
            out["soils"][SOIL_NAME[soil]][f"day_{d}"] = row
    return out


def sha256_file(p):
    import hashlib
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def full(run):
    import platform
    import subprocess
    import sys
    import imageio_ffmpeg
    base = PREP.VIDEO / run.rid
    mp4 = base / "soil_respiration_sim.mp4"
    prev = base / "soil_respiration_sim_preview_540x676.mp4"
    thumb = base / "thumbnail_t22.76s.png"
    if mp4.exists():
        raise SystemExit(f"{mp4} exists: refusing to overwrite")
    ff = imageio_ffmpeg.get_ffmpeg_exe()
    rr = Renderer(run)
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
    finish(run, rr, t_render)


def finish(run, rr, t_render):
    import platform
    import subprocess
    import sys
    import imageio_ffmpeg
    base = PREP.VIDEO / run.rid
    mp4 = base / "soil_respiration_sim.mp4"
    prev = base / "soil_respiration_sim_preview_540x676.mp4"
    thumb = base / "thumbnail_t22.76s.png"
    ff = imageio_ffmpeg.get_ffmpeg_exe()
    subprocess.check_call([ff, "-y", "-i", str(mp4), "-an", "-vf", "scale=540:676:flags=lanczos", "-c:v", "libx264",
                           "-preset", "veryfast", "-crf", "23", "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(prev)])
    rr.frame(22.76).save(thumb)
    nfr, secs = imageio_ffmpeg.count_frames_and_secs(str(mp4))
    npr, spr = imageio_ffmpeg.count_frames_and_secs(str(prev))
    ver = {"frames": nfr, "seconds": secs, "preview_frames": npr, "preview_seconds": spr}
    assert nfr == N_FRAMES and abs(secs - DUR) < 1e-3, ver
    man = json.loads((base / "manifest.json").read_text())
    prov = json.loads((base / "input_provenance.json").read_text())
    import cupy, scipy, matplotlib as mpl, PIL
    man.update({
        "video": {"file": mp4.name, "sha256": sha256_file(mp4), "bytes": mp4.stat().st_size, "size": [W, H], "fps": FPS,
                  "codec": "H.264 yuv420p crf18 veryfast faststart, no audio", **ver},
        "preview": {"file": prev.name, "sha256": sha256_file(prev), "size": [540, 676], "note": "676 not 675: yuv420p H.264 needs an even height"},
        "thumbnail": {"file": thumb.name, "t_s": 22.76, "sha256": sha256_file(thumb)},
        "inputs": prov["files"],
        "input_provenance_file": "input_provenance.json",
        "render_params_file": "qa/render_params.json",
        "work_clone_path": str(Path.cwd()),
        "render_seconds": t_render,
        "software": {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "matplotlib": mpl.__version__, "pillow": PIL.__version__,
                     "pyvista": pv.__version__, "vtk": vtk.vtkVersion.GetVTKVersion(), "cupy": cupy.__version__,
                     "ffmpeg": subprocess.run([ff, "-version"], capture_output=True, text=True).stdout.splitlines()[0],
                     "gpu": cupy.cuda.runtime.getDeviceProperties(0)["name"].decode()},
    })
    (base / "manifest.json").write_text(json.dumps(man, indent=2))
    print(json.dumps({k: man[k] for k in ("video", "preview", "render_seconds")}, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stills", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--finish", action="store_true", help="post-process an existing MP4 (preview, thumbnail, verification, manifest)")
    ap.add_argument("--render-seconds", type=float, default=None)
    args = ap.parse_args()
    run = Run()
    base = PREP.VIDEO / run.rid
    if args.stills:
        qa = base / "qa"
        qa.mkdir(exist_ok=True)
        rr = Renderer(run)
        (qa / "render_params.json").write_text(json.dumps(render_params(run.A_max), indent=2))
        (qa / "opacity_share.json").write_text(json.dumps(opacity_share(run), indent=2))
        imgs = []
        for t in STILL_TIMES:
            t0 = time.time()
            im = rr.frame(t)
            im.save(qa / f"still_t{t:05.2f}s.png")
            imgs.append(im)
            print("t=%.2f %.1fs" % (t, time.time() - t0))
        sheet = Image.new("RGB", (3 * W // 2, 2 * H // 2), "white")
        for i, im in enumerate(imgs):
            sheet.paste(im.resize((W // 2, H // 2), Image.LANCZOS), ((i % 3) * W // 2, (i // 3) * H // 2))
        sheet.save(qa / "contact_sheet.png")
    if args.full:
        full(run)
    if args.finish:
        finish(run, Renderer(run), args.render_seconds)


if __name__ == "__main__":
    main()
