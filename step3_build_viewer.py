"""
STEP 3: Build the interactive 3D picture of the nebula, styled like a photograph.

What this does, in plain words:
  1. DUST (measured): puts dark, light-absorbing specks of dust in 3D. Where on
     the sky, and how much, comes from the fine star-by-star dust map; how far
     away comes from the distance where the dimming starts (step 2). The dust
     lies just behind that near face.
  2. LIGHT (drawn from known physics): hot stars light up the dust around them.
     Very hot "O" stars make the gas glow pink (hydrogen); hot "B" stars make
     dust shine blue (reflected starlight). Light fades with distance squared.
     The hot stars come from nebulae.json (bright, famous ones, with literature
     distances) plus any hot, luminous stars Gaia itself finds in the area.
  3. STARS (measured): real Gaia stars at their real 3D positions, with their
     true (un-dimmed) colours. In the viewer the dust in front of them dims
     them, from whatever angle you look.
  4. Packs everything into ONE web page: viewer/<nebula>.html
     Double-click to open (needs internet only for the three.js 3D library).

Run it with:
  C:\\apps\\nebula\\.venv\\Scripts\\python.exe C:\\apps\\nebula\\step3_build_viewer.py orion
"""

import base64
import json

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import ROOT, load_nebula, nebula_name_from_args, data_dir, output_dir, wrap_l

N_DUST = 200_000
N_GAS = 70_000
N_STARS = 45_000
DUST_DEPTH_PC = 7.0        # typical thickness of the dust layer behind the near face
DUST_SIZE_PC = 1.6         # size of one dust speck (world units)
POS_SCALE = 10             # positions stored as whole numbers of 0.1 pc
EMIS_GAIN = 0.05           # brightness of pink glow on dust per unit of light
REFL_GAIN = 0.15           # brightness of blue reflected light per unit of light
GAS_GAIN = 0.022           # brightness of glowing-gas points
AMBIENT = 0.012            # faint dust colour where no hot star is near
SOFT_PC2 = 3.0             # pc^2: light sources are small clusters, not points
N_HII = 60_000             # points in the glowing gas spheres round O stars
HII_R_PC = 3.5             # sphere radius = HII_R_PC x sqrt(power) parsecs
HII_GAIN = 0.012           # brightness of each sphere point at the centre
VOXEL_PC = 1.0             # grid size for working out shadows
SHADOW_STEPS = 24          # samples along each star-to-speck line
SHADOW_TAU_PER_PC = 1.0    # 1 pc of the thickest dust dims light by a factor e
PINK = np.array([1.0, 0.22, 0.42])      # hydrogen-alpha glow
CORE = np.array([0.95, 0.85, 1.0])      # hot, bright centre of an H II region
BLUE = np.array([0.40, 0.58, 1.0])      # reflected blue starlight
RNG = np.random.default_rng(3)


def xyz(l_deg, b_deg, d):
    l, b = np.radians(l_deg), np.radians(b_deg)
    return np.stack([d * np.cos(b) * np.cos(l), d * np.cos(b) * np.sin(l), d * np.sin(b)], -1)


def hex_to_rgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)], float) / 255


def star_rgb(c0):
    """Rough star colour from its un-reddened Gaia BP-RP colour."""
    stops = np.array([[0.62, 0.72, 1.0], [0.85, 0.9, 1.0], [1.0, 0.97, 0.92],
                      [1.0, 0.85, 0.62], [1.0, 0.62, 0.38]])
    t = np.clip((np.asarray(c0) + 0.3) / 3.0, 0, 1) * (len(stops) - 1)
    i = np.minimum(t.astype(int), len(stops) - 2)
    f = (t - i)[..., None]
    return stops[i] * (1 - f) + stops[i + 1] * f


def b64(arr):
    return base64.b64encode(np.ascontiguousarray(arr).tobytes()).decode()


def nearest(grid_l, grid_b, values, l, b):
    il = np.clip(np.round((np.asarray(l) - grid_l[0]) / (grid_l[1] - grid_l[0])).astype(int), 0, len(grid_l) - 1)
    ib = np.clip(np.round((np.asarray(b) - grid_b[0]) / (grid_b[1] - grid_b[0])).astype(int), 0, len(grid_b) - 1)
    return values[ib, il]


class Shadows:
    """Light from a star to a dust speck is dimmed by the dust in between.

    The dust specks are binned into a 3D grid of VOXEL_PC cubes. For each lit
    speck we step along the straight line from the star to it, add up the dust
    met on the way, and dim the light by exp(-that amount). One parsec of the
    thickest 10% of the cloud dims light by a factor e (SHADOW_TAU_PER_PC)."""

    def __init__(self, dust):
        self._dust_positions = dust
        self.lo = dust.min(axis=0) - 1
        self.shape = np.ceil((dust.max(axis=0) + 1 - self.lo) / VOXEL_PC).astype(int) + 1
        idx = self._index(dust)
        grid = np.zeros(self.shape, np.float32)
        np.add.at(grid, tuple(idx.T), 1.0)
        dense = np.percentile(grid[grid > 0], 90)
        self.kappa = SHADOW_TAU_PER_PC / dense          # optical depth per speck-count per pc
        self.dense = dense
        self.grid = grid

    def density_at(self, x):
        """Dust specks per voxel at positions x; zero outside the grid."""
        f = (x - self.lo) / VOXEL_PC
        ok = np.all((f >= 0) & (f < self.shape), axis=1)
        out = np.zeros(len(x), np.float32)
        out[ok] = self.grid[tuple(f[ok].astype(int).T)]
        return out

    def _index(self, x):
        return np.clip(((x - self.lo) / VOXEL_PC).astype(int), 0, self.shape - 1)

    def transmission(self, star, mask, targets=None):
        """Fraction of the star's light reaching each target (default: the dust specks)."""
        targets = self._dust_positions if targets is None else targets
        t = np.ones(len(mask))
        pts = np.flatnonzero(mask)
        for chunk in np.array_split(pts, max(1, len(pts) // 20000)):
            if len(chunk) == 0:
                continue
            seg = targets[chunk] - star                         # star -> target
            length = np.linalg.norm(seg, axis=1)
            steps = np.linspace(0.05, 1.0, SHADOW_STEPS, endpoint=False) + 0.5 / SHADOW_STEPS
            # stop just short of the speck itself, so it doesn't shade itself
            stop = np.clip(1 - 0.8 / np.maximum(length, 1e-3), 0, 1)
            samples = star + seg[:, None, :] * (steps[None, :, None] * stop[:, None, None])
            dens = self.density_at(samples.reshape(-1, 3)).reshape(len(chunk), -1)
            tau = self.kappa * dens.mean(axis=1) * length * stop
            t[chunk] = np.exp(-tau)
        return t


def get_lights(neb, s, r):
    """Hot stars that light the nebula: from nebulae.json, plus hot luminous Gaia stars."""
    lights = []
    for m in neb.get("lights", []):
        c = SkyCoord(m["ra"], m["dec"], frame="icrs").galactic
        lw, bw = float(wrap_l(c.l.deg, neb)), float(c.b.deg)
        d = float(m["d"])
        # Bright stars' distances are uncertain by tens of pc, about the same as
        # our cloud distance. If the two agree within 40 pc, put the star just in
        # front of the dust it lights (as for M42, a "blister" on the cloud's face).
        d0 = float(nearest(r["fine_l"], r["fine_b"], r["d0_fine"], lw, bw))
        if m.get("kind") == "O" and abs(d - d0) < 40:
            d = d0 - 1.5
        lights.append(dict(name=m["name"], l=lw, b=bw, d=d, kind=m.get("kind", "B"),
                           power=float(m.get("power", 1)), mag=float(m.get("mag", 6)),
                           star_only=bool(m.get("star_only", False)), source="literature"))
    # Gaia's own hot, luminous stars (B-type and hotter) also light the dust.
    dist = 1000 / s["parallax"]
    c0 = s["bp_rp"] - s["ebpminrp"]
    m0 = s["phot_g_mean_mag"] - s["ag"] - 5 * np.log10(dist / 10)
    hot = ((s["parallax"] / s["parallax_error"] > 8) & (c0 < -0.05) & (m0 < -1.0)
           & (dist > neb["d_min"]) & (dist < neb["d_max"]))
    lw = wrap_l(s["l"], neb)
    for i in np.flatnonzero(hot)[np.argsort(m0[hot])][:40]:
        if any(np.hypot(lw[i] - L["l"], s["b"][i] - L["b"]) < 0.08 for L in lights):
            continue
        lights.append(dict(name="Gaia hot star", l=float(lw[i]), b=float(s["b"][i]),
                           d=float(dist[i]), kind="B",
                           power=float(min(1.5, 0.3 * 10 ** (-0.4 * (m0[i] + 1.0)))),
                           mag=None, star_only=False, source="gaia"))
    return lights


def main():
    neb = load_nebula(nebula_name_from_args())
    r = dict(np.load(output_dir(neb) / "dimming.npz"))
    s = dict(np.load(data_dir(neb) / "stars.npz"))
    summary = json.loads((output_dir(neb) / "summary.json").read_text())
    fl, fb, column, d0f = r["fine_l"], r["fine_b"], r["column"], r["d0_fine"]
    fpx = fl[1] - fl[0]

    # ---- 1. dust ------------------------------------------------------------
    FL, FB = np.meshgrid(fl, fb)
    w = np.clip(column, 0, None) ** 1.15 * d0f ** 2          # amount x area at that distance
    w[d0f < neb["d_min"]] = 0
    pick = RNG.choice(w.size, N_DUST, p=(w / w.sum()).ravel())
    pl = FL.ravel()[pick] + RNG.uniform(-fpx / 2, fpx / 2, N_DUST)
    pb = FB.ravel()[pick] + RNG.uniform(-fpx / 2, fpx / 2, N_DUST)
    depth = np.abs(RNG.normal(0, DUST_DEPTH_PC, N_DUST)) - 1.0
    dust_d = d0f.ravel()[pick] + depth
    dust = xyz(pl, pb, dust_d)
    # Specks are sized by distance so each covers the same patch of sky: a speck
    # in the foreground must not turn into a huge dark disc in the Earth view.
    dust_size = DUST_SIZE_PC * np.clip(dust_d / np.median(dust_d), 0.4, 2.5)

    # ---- 2. light -----------------------------------------------------------
    lights = get_lights(neb, s, r)
    lit = [L for L in lights if L["power"] > 0 and not L["star_only"]]
    Lpos = np.array([xyz(L["l"], L["b"], L["d"]) for L in lit]).reshape(-1, 3)
    Lpow = np.array([L["power"] for L in lit])
    Lion = np.array([L["kind"] == "O" for L in lit])
    emis = np.zeros(N_DUST)
    refl = np.zeros(N_DUST)
    per_light = []
    shade = Shadows(dust)
    for p, P, ion in zip(Lpos, Lpow, Lion):
        I = P / (np.sum((dust - p) ** 2, axis=1) + SOFT_PC2)
        I *= shade.transmission(p, I > 1e-4 * P)      # dust between star and speck blocks light
        refl += I * (0.35 if ion else 1.0)
        if ion:
            emis += I
        per_light.append(I)
    # Many specks overlap along each line of sight, so each one is faint.
    ambient = hex_to_rgb(neb["colours"][1]) * AMBIENT
    PINK_ = np.array(neb.get("glow_rgb", PINK))       # colour of glowing hydrogen for this nebula
    CORE_ = np.array(neb.get("core_rgb", CORE))
    dust_rgb = (ambient[None, :] + np.minimum((EMIS_GAIN * emis) ** 0.7, 0.8)[:, None] * PINK_
                + np.minimum((REFL_GAIN * refl) ** 0.7, 0.6)[:, None] * BLUE)
    dust_a = np.full(N_DUST, 1.0)

    # Glowing gas: hot O stars blow bubbles of glowing hydrogen into the dust.
    # Fill the space between each O star and the dust it lights.
    gas, gas_rgb, gas_size = [], [], []
    ion_idx = [k for k in range(len(lit)) if Lion[k]]
    share = Lpow[ion_idx] / Lpow[ion_idx].sum() if ion_idx else []
    for k, frac in zip(ion_idx, share):
        n = int(N_GAS * frac)
        I = per_light[k]
        src = RNG.choice(N_DUST, n, p=np.sqrt(I) / np.sqrt(I).sum())   # spread wider than 1/r^2
        t = RNG.uniform(0.0, 1.0, n) ** 0.5          # fill the whole bubble, densest near the dust
        g = Lpos[k] + (dust[src] - Lpos[k]) * t[:, None] + RNG.normal(0, 0.35, (n, 3))
        rr = np.linalg.norm(g - Lpos[k], axis=1)
        # Gas glows brightest at the cloud's lit face (the "ionisation front"),
        # where the starlight meets the dust, not right around the star.
        bright = np.minimum((GAS_GAIN * I[src] * 8) ** 0.7 * t ** 2, 0.22)
        core = 0.35 * np.exp(-rr / 0.8)[:, None]
        gas.append(g)
        gas_rgb.append((PINK_ * (1 - core) + CORE_ * core) * bright[:, None])
        gas_size.append(np.full(n, 1.3))

    # The glowing ball of gas around each O star (its "Stromgren sphere"): it
    # stops wherever the dust shields the gas from the star. That cut is the
    # sharp bright edge of nebulae like IC 434, with the Horsehead in front.
    if neb.get("hii_spheres", True):
        for k, frac in zip(ion_idx, share):
            R = HII_R_PC * np.sqrt(Lpow[k])
            n = int(N_HII * frac) * 3
            v = RNG.normal(size=(n, 3))
            v *= (1.8 * R * RNG.uniform(0, 1, n) ** (1 / 3) / np.linalg.norm(v, axis=1))[:, None]
            g = Lpos[k] + v
            inside_dust = shade.density_at(g) > 0.5 * shade.dense
            lit_ok = shade.transmission(Lpos[k], ~inside_dust, targets=g) > 0.4
            keep = np.flatnonzero(lit_ok & ~inside_dust)[: n // 3]
            g = g[keep]
            rr = np.linalg.norm(g - Lpos[k], axis=1)
            bright = HII_GAIN * np.exp(-(rr / R) ** 2)     # soft edge, no hard boundary
            gas.append(g)
            gas_rgb.append(PINK_[None, :] * bright[:, None])
            gas_size.append(np.full(len(g), 2.2))
    gas = np.vstack(gas) if gas else np.zeros((0, 3))
    gas_rgb = np.vstack(gas_rgb) if gas_rgb else np.zeros((0, 3))
    gas_size = np.concatenate(gas_size) if gas_size else np.zeros(0)

    # ---- 3. stars -------------------------------------------------------------
    dist = 1000 / s["parallax"]
    ok = ((s["parallax"] / s["parallax_error"] > 8) & (dist > 0.3 * neb["d_min"])
          & (dist < neb["d_max"]) & np.isfinite(s["ag"]))
    sel = RNG.choice(np.flatnonzero(ok), min(N_STARS, ok.sum()), replace=False)
    star = xyz(wrap_l(s["l"][sel], neb), s["b"][sel], dist[sel])
    c0 = np.nan_to_num(s["bp_rp"][sel] - s["ebpminrp"][sel], nan=1.0)
    g0 = np.nan_to_num(s["phot_g_mean_mag"][sel] - s["ag"][sel], nan=18)   # un-dimmed brightness
    sb = np.clip((10 ** (-0.4 * (g0 - 15))) ** 0.4, 0.15, 2.5)
    star_rgb_ = star_rgb(c0) * np.minimum(sb, 1)[:, None]
    star_px = np.clip(1.4 + 1.8 * np.log10(1 + sb * 3), 1.4, 5)
    bright = [L for L in lights if L["source"] == "literature"]
    if bright:
        bstar = np.array([xyz(L["l"], L["b"], L["d"]) for L in bright])
        bmag = np.array([L["mag"] for L in bright])
        bpx = np.clip(5 + (7 - bmag) * 2.2, 4, 18)
        brgb = np.tile([1.0, 1.0, 1.0], (len(bright), 1))
        halo = np.tile([0.22, 0.28, 0.42], (len(bright), 1))      # soft blue glare round bright stars
        star = np.vstack([star, bstar, bstar])
        star_rgb_ = np.vstack([star_rgb_, brgb, halo])
        star_px = np.concatenate([star_px, bpx, np.minimum(bpx * 2.2, 25)])

    # ---- pack ---------------------------------------------------------------
    centre = np.median(dust, axis=0)
    pos = np.vstack([dust, gas, star])
    rgb = np.vstack([dust_rgb, gas_rgb, star_rgb_])
    alpha = np.concatenate([dust_a, np.zeros(len(gas)), np.zeros(len(star))])
    cat = np.concatenate([np.zeros(len(dust)), np.ones(len(gas)), np.full(len(star), 2)])
    # size byte: 0-127 = world size in 0.05 pc steps; 128-255 = screen pixels x5
    size = np.concatenate([np.clip(dust_size / 0.05, 1, 127),
                           gas_size / 0.05,
                           128 + np.clip(star_px * 5, 0, 127)])
    rgba = np.column_stack([np.clip(rgb, 0, 1) * 255, alpha * 255]).astype(np.uint8)
    q = lambda a: np.round((a - centre) * POS_SCALE).astype(np.int16)

    # near face sheet (optional overlay)
    d0s = r["d0_smooth"]
    lc, bc = r["l"], r["b"]
    LL, BB = np.meshgrid(lc, bc)
    verts = xyz(LL, BB, np.nan_to_num(d0s)).reshape(-1, 3)
    valid = np.isfinite(d0s).ravel()
    nb, nl = d0s.shape
    tris = []
    for i in range(nb - 1):
        for j in range(nl - 1):
            a, b_, c, d = i * nl + j, i * nl + j + 1, (i + 1) * nl + j, (i + 1) * nl + j + 1
            for t in ((a, b_, d), (a, d, c)):
                if valid[list(t)].all():
                    z = d0s.ravel()[list(t)]
                    if z.max() - z.min() < 40:
                        tris.append(t)
    tris = np.array(tris, np.uint32).reshape(-1, 3)

    landmarks = []
    for m in neb.get("landmarks", []):
        lw = float(wrap_l(m["l"], neb))
        dd = float(nearest(fl, fb, d0f, lw, m["b"]))
        landmarks.append({"name": m["name"], "dir": xyz(lw, m["b"], 1.0).round(6).tolist(),
                          "d": round(dd, 1)})

    ncp = SkyCoord(ra=0 * u.deg, dec=90 * u.deg, frame="icrs").galactic   # celestial north
    # "View from Earth" frames the lit nebulae (O stars), like a photo of them.
    ostars = [L for L in lights if L["source"] == "literature" and L["kind"] == "O"]
    if ostars:
        ol, ob = np.array([L["l"] for L in ostars]), np.array([L["b"] for L in ostars])
        sky_target = xyz(ol.mean(), ob.mean(), np.median([L["d"] for L in ostars]))
        sky_fov = float(np.clip(1.5 * max(np.ptp(ol), np.ptp(ob)) + 2.0, 4, 40))
    else:
        sky_target = centre
        sky_fov = float(min(60, (neb["b_max"] - neb["b_min"]) * 1.15))
    data = {
        "title": neb["title"], "blurb": neb["blurb"], "summary": summary,
        "colours": neb["colours"], "dMax": neb["d_max"], "scale": POS_SCALE,
        "centre": centre.round(2).tolist(),
        "up": xyz(ncp.l.deg, ncp.b.deg, 1.0).round(6).tolist(),
        "skyFov": round(sky_fov, 2),
        "skyTarget": (sky_target - centre).round(2).tolist(),
        "pts": {"pos": b64(q(pos)), "rgba": b64(rgba), "size": b64(size.astype(np.uint8)),
                "cat": b64(cat.astype(np.uint8))},
        "surf": {"pos": b64(q(verts)), "idx": b64(tris)},
        "landmarks": landmarks,
        "lights": [{"name": L["name"], "dir": xyz(L["l"], L["b"], 1.0).round(6).tolist(),
                    "d": round(L["d"], 1)} for L in lights if L["source"] == "literature"],
    }
    html = (ROOT / "viewer_template.html").read_text(encoding="utf-8-sig")
    html = html.replace("__TITLE__", neb["title"]).replace(
        "__DATA__", json.dumps(data, separators=(",", ":"), ensure_ascii=False))
    out = ROOT / "viewer" / f"{neb['key']}.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print(f"{len(dust):,} dust specks, {len(gas):,} glowing-gas points, {len(star):,} stars, "
          f"{len(lit)} light sources ({sum(L['source'] == 'gaia' for L in lit)} found by Gaia)")
    print(f"Saved {out}  ({out.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()



