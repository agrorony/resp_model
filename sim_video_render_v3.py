"""Sim video v3 (display only): fixed lit pore surface + activity hotspots (spheres on pore-space clusters).
Reuses the v1 card, zoom, texts and timeline from sim_video_render.py. Run from the repo root.
   python sim_video_render_v3.py --clusters          # cluster report only
   python sim_video_render_v3.py --compare           # day 2.4 / 7.7 at pore opacity 0.25, 0.35, 0.45
   python sim_video_render_v3.py --stills            # six QA stills
   python sim_video_render_v3.py --full
Outputs go to results/video_sim/<run_id>/render_v3/ (v1 and v2 files are never touched)."""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from scipy.ndimage import gaussian_filter
from scipy.sparse import csr_matrix

import packing3d as P
import stage23_run as S23
import sim_video_render as V1
from sim_video_render import C, VP, W, H, FPS, DUR, N_FRAMES, font, hex_rgb, clip01, pv, vtk

PORE_OPACITY_V3 = 0.35            # chosen from the comparison sheet (0.25, 0.35, 0.45 at days 2.4 and 7.7)
PORE_COLOUR = "#A9BBCB"            # variant D of the contrast comparison
AMBIENT, DIFFUSE, SPECULAR = 0.6, 0.4, 0.0
SPHERE_COLOUR = "#D81B7A"
SPHERE_LIGHT = {"ambient": 0.55, "diffuse": 0.5, "specular": 0.3}
SPHERE_OPACITY = 0.9
SPHERE_R_VOX = 6.0
MIN_PEAK_DIST = 8
MIN_CLUSTER_VOX = 200
JOIN_GAP_VOX = 4.0      # a small piece joins the nearest large cluster only if its closest approach is <= this
ISO_BALL_R = 4          # remaining small pieces are grouped by dilating their mask with a ball of this radius
HIDE_FRAC, FULL_FRAC = 0.01, 0.03
CLUSTER_PERCENTILE = 99.5
LEGEND_TITLE = "Microbial activity hotspots (size = activity)"


# --------------------------------------------------------------------------- clusters (structure only)
def build_clusters(phase, idx, vox_um, ball_r=ISO_BALL_R):
    """Watershed of the habitat voxels (K > 0, = pore) on -EDT(pore), markers at EDT maxima >= MIN_PEAK_DIST apart.
    Returns labels (n_habitat,) 0..n_clusters-1 aligned with idx, a report dict, bool masks (aligned with idx) of voxels in pieces joined to a large
    cluster and in isolated-pore groups, and a bool per cluster (isolated group). Uses no activity."""
    from skimage.feature import peak_local_max
    from skimage.segmentation import watershed
    n = phase.shape[0]
    pore = np.zeros(phase.size, dtype=bool)
    pore[idx] = True
    pore = pore.reshape(phase.shape)
    edt = ndi.distance_transform_edt(pore)
    pk = peak_local_max(edt, min_distance=MIN_PEAK_DIST, labels=pore.astype(np.int32), exclude_border=False)
    markers = np.zeros(pore.shape, dtype=np.int32)
    markers[tuple(pk.T)] = np.arange(1, len(pk) + 1)
    # habitat components without a marker get one at their EDT maximum
    comp, ncomp = ndi.label(pore, structure=ndi.generate_binary_structure(3, 1))
    have = np.zeros(ncomp + 1, dtype=bool)
    have[comp[markers > 0]] = True
    extra = 0
    for c in np.nonzero(~have[1:])[0] + 1:
        m = comp == c
        j = np.argmax(np.where(m, edt, -1.0))
        markers.ravel()[j] = len(pk) + 1 + extra
        extra += 1
    lab = watershed(-edt, markers, mask=pore, connectivity=1)
    n_ws = int(lab.max())
    lab, n_merged_small, left_small = merge_small(lab)
    lab, joined, iso, mv = reassign_small(lab, pore, vox_um, ball_r)
    flat = lab.ravel()[idx]
    uniq, inv = np.unique(flat, return_inverse=True)
    assert uniq[0] > 0 and (flat > 0).all()
    sizes = np.bincount(inv)
    iso_h = iso.ravel()[idx]
    cl_iso = np.zeros(len(uniq), dtype=bool)
    cl_iso[inv[iso_h]] = True
    assert not (cl_iso & (np.bincount(inv, weights=~iso_h, minlength=len(uniq)) > 0)).any()
    assert sizes[~cl_iso].min() >= MIN_CLUSTER_VOX
    rep = {"n_habitat_voxels": int(len(idx)), "n_markers": int(len(pk)), "extra_markers_for_markerless_components": extra,
           "n_watershed_regions": n_ws, "n_regions_merged_by_face": n_merged_small,
           "n_clusters": int(len(uniq)), "n_regular_clusters": int((~cl_iso).sum()), "n_isolated_pore_groups": int(cl_iso.sum()),
           "isolated_ball_radius_vox": ball_r,
           "median_cluster_size_vox": float(np.median(sizes)), "median_regular_cluster_size_vox": float(np.median(sizes[~cl_iso])),
           "median_isolated_group_size_vox": float(np.median(sizes[cl_iso])) if cl_iso.any() else 0.0,
           "min_regular_cluster_size_vox": int(sizes[~cl_iso].min()), "max_cluster_size_vox": int(sizes.max()),
           "isolated_group_voxels": int(iso.sum()), "isolated_share_of_habitat_voxels": float(iso.sum() / len(idx)),
           "small_pieces": mv,
           "rule": f"watershed on -EDT(pore), mask = habitat (K>0), connectivity 1; markers = peak_local_max(min_distance={MIN_PEAK_DIST}); "
                   f"regions < {MIN_CLUSTER_VOX} voxels merged (smallest first) into the face-neighbour sharing the most faces; a remaining piece "
                   f"< {MIN_CLUSTER_VOX} voxels joins the nearest large cluster (EDT with return_indices, most common nearest label among its voxels) "
                   f"only if its closest approach is <= {JOIN_GAP_VOX:g} voxels; the other small pieces are grouped by dilating their mask with a ball of "
                   f"radius {ball_r} voxels and labelling connected components; each group is a cluster of any size. Nothing is dropped. "
                   f"Sphere position = habitat centroid of the cluster, snapped to the nearest habitat voxel of the cluster."}
    return inv.astype(np.int32), rep, joined.ravel()[idx], iso_h, cl_iso


def merge_small(lab):
    """Merge regions < MIN_CLUSTER_VOX voxels into the face-neighbour sharing most faces (smallest first). Returns lab, n_merged, n_left."""
    from collections import Counter, defaultdict
    sizes = {i + 1: int(s) for i, s in enumerate(np.bincount(lab.ravel())[1:]) if s > 0}
    faces = defaultdict(Counter)
    for ax in range(3):
        a = np.moveaxis(lab, ax, 0)
        p, q = a[:-1].ravel(), a[1:].ravel()
        m = (p > 0) & (q > 0) & (p != q)
        key = np.stack([np.minimum(p[m], q[m]), np.maximum(p[m], q[m])], 1)
        u, c = np.unique(key, axis=0, return_counts=True)
        for (x, y), k in zip(u, c):
            faces[int(x)][int(y)] += int(k)
            faces[int(y)][int(x)] += int(k)
    remap = {}

    def root(x):
        while x in remap:
            x = remap[x]
        return x

    merged = 0
    while True:
        small = [(s, r) for r, s in sizes.items() if s < MIN_CLUSTER_VOX and faces[r]]
        if not small:
            break
        s, r = min(small)
        nb = max(faces[r].items(), key=lambda kv: (kv[1], -kv[0]))[0]
        for o, k in faces[r].items():
            if o == nb:
                continue
            faces[nb][o] += k
            faces[o][nb] += k
            del faces[o][r]
        del faces[nb][r]
        del faces[r]
        sizes[nb] += sizes.pop(r)
        remap[r] = nb
        merged += 1
    left = sum(1 for r, s in sizes.items() if s < MIN_CLUSTER_VOX)
    if remap:
        lut = np.arange(lab.max() + 1)
        for r in list(remap):
            lut[r] = root(r)
        lab = lut[lab]
    return lab, merged, left


def reassign_small(lab, pore, vox_um, ball_r):
    """Pieces < MIN_CLUSTER_VOX: closest approach <= JOIN_GAP_VOX -> nearest large cluster; the others are grouped (ball dilation).
    Returns lab, joined mask (grid), isolated-group mask (grid), stats."""
    from skimage.morphology import ball
    sizes = np.bincount(lab.ravel())
    small = np.nonzero((sizes > 0) & (sizes < MIN_CLUSTER_VOX))[0]
    small = small[small > 0]
    large_mask = (lab > 0) & ~np.isin(lab, small)
    assert large_mask.any()
    dist, ind = ndi.distance_transform_edt(~large_mask, return_indices=True)
    near = np.where(large_mask, lab, lab[tuple(ind)])
    joined = np.zeros(lab.shape, dtype=bool)
    iso = np.zeros(lab.shape, dtype=bool)
    new = lab.copy()
    gaps, maxd, n_join = [], [], 0
    for r in small:
        m = lab == r
        gap = float(dist[m].min())
        if gap <= JOIN_GAP_VOX:
            labs, cnt = np.unique(near[m], return_counts=True)
            new[m] = labs[np.argmax(cnt)]
            joined |= m
            n_join += 1
            gaps.append(gap)
            maxd.append(float(dist[m].max()))
        else:
            iso |= m
    if iso.any():
        comp, ng = ndi.label(ndi.binary_dilation(iso, structure=ball(ball_r)))
        assert (comp[iso] > 0).all()
        new[iso] = int(lab.max()) + comp[iso]
        n_groups = len(np.unique(comp[iso]))
    else:
        n_groups = 0
    stats = {"n_small_pieces": int(len(small)), "n_pieces_joined": n_join, "n_pieces_isolated": int(len(small)) - n_join,
             "n_joined_voxels": int(joined.sum()), "joined_share_of_habitat_voxels": float(joined.sum() / pore.sum()),
             "max_joined_gap_vox": float(max(gaps)) if gaps else 0.0, "max_joined_gap_um": float(max(gaps) * vox_um) if gaps else 0.0,
             "max_joined_voxel_distance_vox": float(max(maxd)) if maxd else 0.0, "max_joined_voxel_distance_um": float(max(maxd) * vox_um) if maxd else 0.0,
             "n_groups_from_isolated_pieces": n_groups,
             "distance_definition": "gap = closest approach (min over the piece's voxels) to any large-cluster voxel; "
                                    "max_voxel_distance = farthest voxel of the piece from any large-cluster voxel"}
    return new, joined, iso, stats


class Clusters:
    """Per-soil cluster structure: label per habitat voxel, sum matrix, glyph positions."""

    def __init__(self, run, soil, st, ball_r=ISO_BALL_R):
        arr, idx, side = run.snap[soil]
        grid = tuple(side["grid"])
        self.labels, self.report, self.joined, self.iso, self.cluster_iso = build_clusters(st.phase, idx, st.vox_um, ball_r)
        self.n = int(self.labels.max()) + 1
        self.sum_mat = csr_matrix((np.ones(len(idx), dtype=np.float32), (self.labels, np.arange(len(idx)))), shape=(self.n, len(idx)))
        coords = np.stack(np.unravel_index(idx, grid), axis=1).astype(np.float64)
        cen = np.zeros((self.n, 3))
        snapped = np.zeros((self.n, 3))
        disp = np.zeros(self.n)
        order = np.argsort(self.labels, kind="stable")
        bounds = np.searchsorted(self.labels[order], np.arange(self.n + 1))
        for c in range(self.n):
            mem = order[bounds[c]:bounds[c + 1]]
            cc = coords[mem]
            cen[c] = cc.mean(0)
            snapped[c] = cc[np.argmin(((cc - cen[c]) ** 2).sum(1))]
            disp[c] = np.sqrt(((cc - snapped[c]) ** 2).sum(1).max())
        self.centroid_vox, self.pos_vox = cen, snapped
        self.disp_vox = disp
        ci = self.cluster_iso
        self.report["display_displacement"] = {
            "definition": "farthest habitat voxel of a cluster from its sphere position",
            "max_um": float(disp.max() * st.vox_um), "max_vox": float(disp.max()),
            "max_regular_clusters_um": float(disp[~ci].max() * st.vox_um),
            "max_isolated_groups_um": float(disp[ci].max() * st.vox_um) if ci.any() else 0.0,
            "median_um": float(np.median(disp) * st.vox_um)}

    def sums(self, vec):
        return self.sum_mat @ vec


def cluster_checks(run, clusters):
    """Cluster sums add up to the plotted curve at every stored step (curve = habitat sum / n^3)."""
    out = {}
    for soil, name in (("S", "Sand"), ("V", "Vertisol")):
        arr, idx, side = run.snap[soil]
        ncell = float(np.prod(side["grid"]))
        cl = clusters[soil]
        tot = np.empty(arr.shape[0])
        for t0 in range(0, arr.shape[0], 40):
            blk = arr[t0:t0 + 40].astype(np.float32).T
            tot[t0:t0 + 40] = (cl.sum_mat @ blk).astype(np.float64).sum(0)
        curve = run.curves[soil]
        rel = float(np.max(np.abs(tot / ncell - curve) / np.maximum(np.abs(curve), 1e-12)))
        mv, jn = cl.iso, cl.joined
        share = np.empty(arr.shape[0])
        sj = np.empty(arr.shape[0])
        for t0 in range(0, arr.shape[0], 40):
            blk = arr[t0:t0 + 40].astype(np.float64)
            tot_ = np.maximum(blk.sum(1), 1e-300)
            share[t0:t0 + 40] = blk[:, mv].sum(1) / tot_
            sj[t0:t0 + 40] = blk[:, jn].sum(1) / tot_
        out[name] = {"max_rel_cluster_sum_vs_plotted_curve": rel, "pass": rel <= 1e-3,
                     "isolated_groups_share_of_activity": {"max_over_steps": float(np.nanmax(share)), "step_of_max": int(np.nanargmax(share)),
                                                           "mean_over_steps": float(np.nanmean(share))},
                     "joined_pieces_share_of_activity": {"max_over_steps": float(np.nanmax(sj)), "step_of_max": int(np.nanargmax(sj)),
                                                         "mean_over_steps": float(np.nanmean(sj))}}
    return out


def a_c_max(clusters, run, chunk=40, nbins=2_000_000):
    """99.5th percentile of cluster activity (nonzero) over both soils and all stored steps (streamed histogram)."""
    hi = 0.0
    for soil in "SV":
        arr = run.snap[soil][0]
        cl = clusters[soil]
        for t0 in range(0, arr.shape[0], chunk):
            hi = max(hi, float((cl.sum_mat @ arr[t0:t0 + chunk].astype(np.float32).T).max()))
    hi *= 1.0001
    hist = np.zeros(nbins, dtype=np.int64)
    nz = 0
    for soil in "SV":
        arr = run.snap[soil][0]
        cl = clusters[soil]
        for t0 in range(0, arr.shape[0], chunk):
            v = np.asarray(cl.sum_mat @ arr[t0:t0 + chunk].astype(np.float32).T).ravel()
            v = v[v > 0]
            nz += v.size
            hist += np.bincount(np.minimum((v / hi * nbins).astype(np.int64), nbins - 1), minlength=nbins)
    cum = np.cumsum(hist)
    target = CLUSTER_PERCENTILE / 100.0 * nz
    j = int(np.searchsorted(cum, target))
    prev = cum[j - 1] if j else 0
    val = (j + (target - prev) / max(hist[j], 1)) * hi / nbins
    return {"A_c_max": float(val), "percentile": CLUSTER_PERCENTILE, "n_nonzero_values": int(nz), "max_cluster_value": hi / 1.0001,
            "method": "streamed histogram over all stored steps (0..780) of both soils; cluster activity = sum of the cluster's voxel activities "
                      "(poster units); nonzero values only"}


def sphere_radius_vox(a, a_max):
    return SPHERE_R_VOX * np.sqrt(np.minimum(np.asarray(a, dtype=np.float64) / a_max, 1.0))


def sphere_alpha(a, a_max):
    """0 below 1% of A_c,max, linear fade-in to 1 at 3%."""
    f = np.asarray(a, dtype=np.float64) / a_max
    return np.clip((f - HIDE_FRAC) / (FULL_FRAC - HIDE_FRAC), 0.0, 1.0)


class CubeSceneV3(V1.CubeScene):
    def __init__(self, run, soil, ps_mm=V1.PARALLEL_SCALE_MM):
        key = run.keys[soil]
        cfg = json.loads((S23.JOB_CONFIGS / f"{key}.json").read_text())
        st = S23._load_structure(cfg["structure_id"], np)
        self.soil, self.run = soil, run
        self.n = st.n
        self.vox = st.vox_um / 1000.0
        n = self.n
        self.clusters = Clusters(run, soil, st, ISO_BALL_R)
        pore = (st.phase == P.PORE).astype(np.float32)
        smooth = gaussian_filter(pore, V1.PORE_SIGMA)
        self.pl = pv.Plotter(off_screen=True, window_size=(VP[soil][2], VP[soil][3]))
        self.pl.set_background("white")
        self.pl.enable_depth_peeling(number_of_peels=8, occlusion_ratio=0.0)
        g = pv.ImageData(dimensions=(n, n, n), spacing=(self.vox,) * 3, origin=(0, 0, 0))
        g.point_data["pore"] = smooth.ravel(order="F")
        surf = g.contour([0.5], scalars="pore")
        self.pore_actor = self.pl.add_mesh(surf, color=PORE_COLOUR, opacity=PORE_OPACITY_V3, lighting=True, ambient=AMBIENT,
                                           diffuse=DIFFUSE, specular=SPECULAR, smooth_shading=True, show_scalar_bar=False)
        self.pore_tris = int(surf.n_cells)
        self._sphere_geom = pv.Sphere(radius=1.0, theta_resolution=24, phi_resolution=24)
        self.sphere_actor = None
        lo, hi = -0.5 * self.vox, (n - 0.5) * self.vox
        box = pv.Box(bounds=(lo, hi, lo, hi, lo, hi)).extract_all_edges()
        self.deco = [self.pl.add_mesh(box, color=C["outline"], line_width=1.5, lighting=False)]
        self.lo, self.hi, self.edge = lo, hi, hi - lo
        self.center = np.array([(lo + hi) / 2] * 3)
        self.scale_pts = None
        if soil == "S":
            off = 0.06 * self.edge
            y, z = hi + off, lo
            p0, p1 = np.array([lo, y, z]), np.array([hi, y, z])
            self.deco.append(self.pl.add_mesh(pv.Line(p0, p1), color="#222222", line_width=3, lighting=False))
            head = 0.045 * self.edge
            for p, d in ((p0, (1, 0, 0)), (p1, (-1, 0, 0))):
                cone = pv.Cone(center=p + np.array(d) * head / 2, direction=(-d[0], 0, 0), height=head,
                               radius=head * 0.33, resolution=12)
                self.deco.append(self.pl.add_mesh(cone, color="#222222", lighting=False))
            self.scale_pts = ((p0 + p1) / 2, off)
        self.pl.camera.parallel_projection = True
        self.pl.camera.parallel_scale = ps_mm
        self.pl.camera.up = (0, 0, 1)
        self.set_view(V1.AZ0)

    def habitat_vec(self, s):
        arr = self.run.snap[self.soil][0]
        s = min(max(s, 0.0), arr.shape[0] - 1.0)
        k = int(np.floor(s))
        k2 = min(k + 1, arr.shape[0] - 1)
        w = s - k
        return (1.0 - w) * arr[k].astype(np.float32) + w * arr[k2].astype(np.float32)

    def cluster_activity(self, s):
        return np.asarray(self.clusters.sums(self.habitat_vec(s)), dtype=np.float64)

    def _set_spheres(self, s):
        if self.sphere_actor is not None:
            self.pl.remove_actor(self.sphere_actor, render=False)
            self.sphere_actor = None
        if s is None:
            return
        a = self.cluster_activity(s)
        al = sphere_alpha(a, self.run.A_c_max)
        keep = al > 0
        if not keep.any():
            return
        pts = pv.PolyData(self.clusters.pos_vox[keep] * self.vox)
        pts["scale"] = (sphere_radius_vox(a[keep], self.run.A_c_max) * self.vox).astype(np.float32)
        rgba = np.empty((int(keep.sum()), 4), dtype=np.uint8)
        rgba[:, :3] = hex_rgb(SPHERE_COLOUR)
        rgba[:, 3] = np.rint(255 * al[keep])
        pts["rgba"] = rgba
        glyph = pts.glyph(scale="scale", orient=False, geom=self._sphere_geom, factor=1.0)
        self.sphere_actor = self.pl.add_mesh(glyph, scalars="rgba", rgb=True, opacity=SPHERE_OPACITY, lighting=True,
                                             smooth_shading=True, show_scalar_bar=False, **SPHERE_LIGHT)

    def render(self, az_deg, s=None, pore_op=None):
        """RGBA image; s=None -> pore surface only (structure segment)."""
        self._set_spheres(s)
        self.set_view(az_deg)
        self.pl.render()
        return self.pl.screenshot(transparent_background=True, return_img=True)


def sphere_icon(radius_px, scale=4):
    """Lit green sphere pre-blended over white (opacity 0.9), as a small RGBA image."""
    r = int(round(radius_px * scale))
    n = 2 * r + 2 * scale
    yy, xx = np.mgrid[:n, :n].astype(np.float64)
    cx = cy = (n - 1) / 2
    x, y = (xx - cx) / r, (yy - cy) / r
    rr = x ** 2 + y ** 2
    inside = rr <= 1.0
    z = np.sqrt(np.clip(1.0 - rr, 0, 1))
    light = np.array([-0.4, -0.5, 0.77])
    light /= np.linalg.norm(light)
    nd = np.clip(x * light[0] + y * light[1] + z * light[2], 0, 1)
    refl = 2 * nd * z - light[2]
    spec = np.clip(refl, 0, 1) ** 50
    shade = np.clip(SPHERE_LIGHT["ambient"] + SPHERE_LIGHT["diffuse"] * nd, 0, 1)
    base = np.array(hex_rgb(SPHERE_COLOUR), dtype=np.float64)
    col = np.clip(base * shade[..., None] + 255 * SPHERE_LIGHT["specular"] * spec[..., None], 0, 255)
    col = SPHERE_OPACITY * col + (1 - SPHERE_OPACITY) * 255
    alpha = np.where(inside, 255, 0)[..., None].astype(np.float64)
    im = Image.fromarray(np.concatenate([col, alpha], axis=2).astype(np.uint8), "RGBA")
    return im.resize((n // scale, n // scale), Image.LANCZOS)


class RendererV3(V1.Renderer):
    def __init__(self, run):
        self.run = run
        self.cubes = {s: CubeSceneV3(run, s) for s in "SV"}
        run.A_c_max = self.load_a_c_max(run)
        self.zoom = V1.ZoomScene(run)
        self.card = V1.Card(run)
        self.zoom_img = None
        self.cache = {}

    def load_a_c_max(self, run):
        p = run.base / "render_v3" / "a_c_max.json"
        if p.exists():
            return json.loads(p.read_text())["A_c_max"]
        t0 = time.time()
        cl = {s: self.cubes[s].clusters for s in "SV"}
        stats = a_c_max(cl, run)
        stats["seconds"] = time.time() - t0
        p.parent.mkdir(exist_ok=True)
        p.write_text(json.dumps(stats, indent=2))
        print("A_c_max", stats["A_c_max"], flush=True)
        return stats["A_c_max"]

    def pore_chip_rgb(self, t=22.76):
        """Median colour (over white) of the rendered pore-surface pixels in the day-2.4 frame: pore only, no spheres,
        outline and scale bar hidden, both cubes, every pixel the pore surface covers."""
        if getattr(self, "_chip", None) is None:
            for sc in self.cubes.values():
                for a in sc.deco:
                    a.SetVisibility(False)
            layer = self.cube_layer(self.az_of(t), None, 1.0)
            for sc in self.cubes.values():
                for a in sc.deco:
                    a.SetVisibility(True)
            white = Image.new("RGBA", layer.size, (255, 255, 255, 255))
            white.alpha_composite(layer)
            rgb = np.asarray(white.convert("RGB")).reshape(-1, 3)
            cov = np.asarray(layer)[..., 3].reshape(-1) > 0
            self._chip = tuple(int(v) for v in np.median(rgb[cov], axis=0))
            self._chip_n = int(cov.sum())
        return self._chip

    def legend_sim(self, img):
        d = ImageDraw.Draw(img)
        f = font(28)
        d.text((W / 2, 783), LEGEND_TITLE, font=f, fill=C["text"], anchor="mm")
        y = 823
        ref_px = 20.0            # on-screen radius of a full-size sphere (6 voxels) in the cube viewports
        rel = (0.1, 0.4, 1.0)    # small, medium, large: fraction of A_c,max
        icons = [sphere_icon(ref_px * float(np.sqrt(r_))) for r_ in rel]
        blend = self.pore_chip_rgb()
        lab = "Pore space (µCT)"
        total = sum(ic.width for ic in icons) + 14 * (len(icons) - 1) + 56 + 30 + 10 + f.getlength(lab)
        x = (W - total) / 2
        for ic in icons:
            img.alpha_composite(ic, (int(round(x)), int(round(y - ic.height / 2))))
            x += ic.width + 14
        x += 42
        d.rectangle([x, y - 13, x + 30, y + 13], fill=blend)
        x += 40
        d.text((x, y), lab, font=f, fill=C["text"], anchor="lm")


def render_params_v3(run):
    prm = V1.render_params(run.A_max)
    for k in ("activity_color", "activity_opacity_transfer", "pore_opacity", "pore_opacity_structure", "pore_opacity_simulation",
              "pore_opacity_fade_s", "legend_chip_alphas_over_white", "volume_unit_distance_vox"):
        prm.pop(k, None)
    prm.update({"version": "v3 (fixed lit pore surface + activity hotspot spheres)",
                "pore_colour": PORE_COLOUR, "pore_opacity": PORE_OPACITY_V3, "pore_opacity_note": "one value for both soils and all segments; never coloured by activity",
                "pore_lighting": {"ambient": AMBIENT, "diffuse": DIFFUSE, "specular": SPECULAR, "depth_peeling": True},
                "spheres": {"colour": SPHERE_COLOUR, "opacity": SPHERE_OPACITY, "lighting": SPHERE_LIGHT, "radius_vox_at_A_c_max": SPHERE_R_VOX,
                            "radius_rule": "6 voxels * sqrt(min(A_c / A_c_max, 1)); area proportional to activity",
                            "hidden_below_frac": HIDE_FRAC, "full_opacity_from_frac": FULL_FRAC, "A_c_max": run.A_c_max,
                            "position": "cluster habitat centroid snapped to the nearest habitat voxel of that cluster",
                            "shown_in": "simulation segment only (17-53 s and the take-home freeze)"},
                "legend": {"title": LEGEND_TITLE, "sphere_relative_activity": [0.1, 0.4, 1.0], "pore_chip": "median colour over white of the rendered pore-surface pixels in the day-2.4 frame (pore only, no spheres, outline hidden)"}})
    return prm


def cluster_outputs(run, rr):
    """clusters.json: report per soil + sum-vs-curve check + A_c_max."""
    cl = {s: rr.cubes[s].clusters for s in "SV"}
    out = {"A_c_max": run.A_c_max, "A_c_max_details": json.loads((run.base / "render_v3" / "a_c_max.json").read_text()),
           "soils": {name: cl[s].report for s, name in (("S", "Sand"), ("V", "Vertisol"))},
           "checks": cluster_checks(run, cl)}
    (run.base / "render_v3" / "clusters.json").write_text(json.dumps(out, indent=2))
    return out


def compare_sheet(run, opacities=(0.25, 0.35, 0.45)):
    global PORE_OPACITY_V3
    out = run.base / "render_v3"
    cells = []
    for op in opacities:
        PORE_OPACITY_V3 = op
        rr = RendererV3(run)
        row = [rr.frame(t).crop((0, 125, 1080, 730)) for t in (22.76, 35.48)]
        cells.append(row)
        for sc in rr.cubes.values():
            sc.pl.close()
    cw, ch = 900, 504
    sheet = Image.new("RGB", (2 * cw, 3 * (ch + 30)), "white")
    d = ImageDraw.Draw(sheet)
    for i, (op, row) in enumerate(zip(opacities, cells)):
        d.text((10, i * (ch + 30) + 15), f"pore opacity {op:.2f}   (left: day 2.4, right: day 7.7)", font=font(26, True), fill=C["bar"], anchor="lm")
        for j, im in enumerate(row):
            sheet.paste(im.resize((cw, ch), Image.LANCZOS), (j * cw, i * (ch + 30) + 30))
    sheet.save(out / "compare_pore_opacity.png")


VARIANTS = {
    "A": dict(sph="#22C55E", sl=dict(ambient=0.55, diffuse=0.5, specular=0.3), pc="#7FA3C0", pl=(0.35, 0.7, 0.0),
              text="A: spheres #22C55E (amb .55 / dif .5 / spec .3); pore #7FA3C0 as now"),
    "B": dict(sph="#22C55E", sl=dict(ambient=0.55, diffuse=0.5, specular=0.3), pc="#A9BBCB", pl=(0.6, 0.4, 0.0),
              text="B: spheres as A; pore #A9BBCB (amb .6 / dif .4)"),
    "C": dict(sph="#D81B7A", sl=dict(ambient=0.55, diffuse=0.5, specular=0.3), pc="#7FA3C0", pl=(0.35, 0.7, 0.0),
              text="C: spheres #D81B7A magenta (amb .55 / dif .5 / spec .3); pore as now"),
    "D": dict(sph="#D81B7A", sl=dict(ambient=0.55, diffuse=0.5, specular=0.3), pc="#A9BBCB", pl=(0.6, 0.4, 0.0),
              text="D: spheres as C; pore #A9BBCB (amb .6 / dif .4)"),
}


def compare_contrast(run):
    global SPHERE_COLOUR, SPHERE_LIGHT, PORE_COLOUR, AMBIENT, DIFFUSE, SPECULAR
    out = run.base / "render_v3"
    cells, chips = [], {}
    for k, v in VARIANTS.items():
        SPHERE_COLOUR, SPHERE_LIGHT, PORE_COLOUR = v["sph"], v["sl"], v["pc"]
        AMBIENT, DIFFUSE, SPECULAR = v["pl"]
        rr = RendererV3(run)
        cells.append([rr.frame(t).crop((0, 125, 1080, 860)) for t in (22.76, 35.48)])
        chips[k] = {"pore_chip_rgb": list(rr.pore_chip_rgb()), "n_pixels": rr._chip_n}
        for sc in rr.cubes.values():
            sc.pl.close()
    cw, ch = 900, 613
    hh = 36
    sheet = Image.new("RGB", (2 * cw, 4 * (ch + hh)), "white")
    d = ImageDraw.Draw(sheet)
    for i, (k, row) in enumerate(zip(VARIANTS, cells)):
        d.text((10, i * (ch + hh) + hh / 2), VARIANTS[k]["text"] + "   (left: day 2.4, right: day 7.7)", font=font(24, True), fill=C["bar"], anchor="lm")
        for j, im in enumerate(row):
            sheet.paste(im.resize((cw, ch), Image.LANCZOS), (j * cw, i * (ch + hh) + hh))
    sheet.save(out / "compare_contrast.png")
    (out / "compare_contrast.json").write_text(json.dumps({"pore_opacity": PORE_OPACITY_V3, "variants": {k: {kk: vv for kk, vv in v.items() if kk != "text"} | chips[k] for k, v in VARIANTS.items()}}, indent=2))
    print(json.dumps(chips))


def full(run, rr):
    import platform
    import subprocess
    import sys
    import imageio_ffmpeg
    import scipy
    import cupy
    import matplotlib as mpl
    import PIL
    out = run.base / "render_v3"
    mp4, prev, thumb = out / "soil_respiration_sim_v3.mp4", out / "soil_respiration_sim_v3_preview_540x676.mp4", out / "thumbnail_t22.76s.png"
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
    co = cluster_outputs(run, rr)
    man = {"run_id": run.rid, "version": "v3", "v1_v2_untouched": True, "A_c_max": run.A_c_max, "pore_opacity": PORE_OPACITY_V3,
           "clusters_file": "clusters.json", "n_clusters": {k: v["n_clusters"] for k, v in co["soils"].items()},
           "video": {"file": mp4.name, "sha256": V1.sha256_file(mp4), "bytes": mp4.stat().st_size, "size": [W, H], "fps": FPS,
                     "frames": nfr, "seconds": secs, "codec": "H.264 yuv420p crf18 veryfast faststart, no audio"},
           "preview": {"file": prev.name, "sha256": V1.sha256_file(prev), "size": [540, 676]},
           "thumbnail": {"file": thumb.name, "t_s": 22.76, "sha256": V1.sha256_file(thumb)},
           "render_params_file": "qa/render_params.json", "render_seconds": t_render, "work_clone_path": str(V1.Path.cwd()),
           "software": {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__,
                        "scipy": scipy.__version__, "matplotlib": mpl.__version__, "pillow": PIL.__version__,
                        "pyvista": pv.__version__, "vtk": vtk.vtkVersion.GetVTKVersion(), "cupy": cupy.__version__,
                        "ffmpeg": subprocess.run([ff, "-version"], capture_output=True, text=True).stdout.splitlines()[0]}}
    (out / "manifest.json").write_text(json.dumps(man, indent=2))
    print(json.dumps({k: man[k] for k in ("video", "preview", "render_seconds")}, indent=1))


def main():
    global ISO_BALL_R
    ap = argparse.ArgumentParser()
    ap.add_argument("--clusters", action="store_true")
    ap.add_argument("--ball-r", type=int, default=4)
    ap.add_argument("--compare", action="store_true")
    ap.add_argument("--contrast", action="store_true")
    ap.add_argument("--stills", action="store_true")
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    ISO_BALL_R = args.ball_r
    run = V1.Run()
    out = run.base / "render_v3"
    out.mkdir(exist_ok=True)
    if args.clusters:
        cl = {}
        for soil in "SV":
            cfg = json.loads((S23.JOB_CONFIGS / f"{run.keys[soil]}.json").read_text())
            st = S23._load_structure(cfg["structure_id"], np)
            cl[soil] = Clusters(run, soil, st, ISO_BALL_R)
            print(soil, json.dumps(cl[soil].report, indent=1))
        print(cluster_checks(run, cl))
    if args.compare:
        compare_sheet(run)
    if args.contrast:
        compare_contrast(run)
    if args.stills or args.full:
        rr = RendererV3(run)
        cluster_outputs(run, rr)
        if args.stills:
            qa = out / "qa"
            qa.mkdir(exist_ok=True)
            (qa / "render_params.json").write_text(json.dumps(render_params_v3(run), indent=2))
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
