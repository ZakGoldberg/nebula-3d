"""
STEP 2: Find where the dimming starts, along every line of sight.

The idea, in plain words:
  Dust is invisible, but it dims and reddens the starlight passing through it.
  Gaia measures, for each star, its distance (from parallax) and how much it
  is dimmed (A_G, in magnitudes). Look along one direction in the sky:
    - stars in FRONT of a dust cloud are barely dimmed,
    - stars BEHIND it are suddenly dimmed a lot.
  So if we line the stars up by distance, the distance where their dimming
  jumps is the distance of the cloud's near face.

What this does:
  1. Lays a fine grid over the nebula's patch of sky (pixel_deg in nebulae.json).
  2. For each grid point, takes the stars within beam_deg of it.
  3. Fits a "step": flat dimming, then a jump to a higher flat level. The
     distance of the jump is where the dimming starts. Re-fits on 30 random
     resamplings of the stars to get an uncertainty.
  4. Also builds a smooth "dimming so far" curve along the sight-line
     (it can only go up with distance) and takes its slope: that slope is
     how much dust there is at each distance. This is what the 3D viewer
     draws as the glowing cloud.
  5. Saves results to output/<nebula>/ plus some check plots.

Run it with:
  C:\\apps\\nebula\\.venv\\Scripts\\python.exe C:\\apps\\nebula\\step2_find_dimming.py orion_a
"""

import json

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter, gaussian_filter1d, distance_transform_edt
from scipy.optimize import isotonic_regression
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from common import load_nebula, nebula_name_from_args, data_dir, output_dir, wrap_l

MIN_PARALLAX_OVER_ERROR = 10   # distances good to ~10% or better
MIN_STARS = 40                 # fewer stars than this in a beam: skip it
MIN_SIDE = 8                   # need at least this many stars in front of AND behind the jump
MIN_JUMP = 0.25                # mag; smaller jumps are not counted as a cloud
MIN_SIGNIFICANCE = 5.0         # jump must be this many times its own noise
N_BOOT = 30
D_STEP = 4.0                   # pc, resolution of the dust-density profile
SMOOTH_PC = 12.0               # pc, smoothing of the dust-density profile
FINE_DEG = 0.04                # deg, pixel size of the fine star-by-star dust map
FINE_R = 0.06                  # deg, radius of each fine patch
RNG = np.random.default_rng(1)


def unit_vectors(l_deg, b_deg):
    l, b = np.radians(l_deg), np.radians(b_deg)
    return np.column_stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])


def best_step(d, a):
    """Least-squares fit of a single step to dimming a(d), d sorted.
    Returns (step distance, level in front, level behind, rms scatter)."""
    n = len(a)
    c1, c2 = np.cumsum(a), np.cumsum(a * a)
    i = np.arange(MIN_SIDE, n - MIN_SIDE + 1)          # first star behind the step
    nl, nr = i, n - i
    sl, sr = c1[i - 1], c1[-1] - c1[i - 1]
    ql, qr = c2[i - 1], c2[-1] - c2[i - 1]
    sse = (ql - sl ** 2 / nl) + (qr - sr ** 2 / nr)
    k = np.argmin(sse)
    j = i[k]
    return 0.5 * (d[j - 1] + d[j]), sl[k] / nl[k], sr[k] / nr[k], np.sqrt(sse[k] / n), j


def dimming_profile(d, a, grid):
    """Smooth, never-decreasing 'dimming so far' curve on the distance grid."""
    k = max(8, len(d) // 40)                            # stars per bin
    nb = len(d) // k
    dm = np.array([np.median(d[i * k:(i + 1) * k]) for i in range(nb)])
    am = np.array([np.median(a[i * k:(i + 1) * k]) for i in range(nb)])
    iso = isotonic_regression(am, increasing=True).x
    prof = np.interp(grid, dm, iso)
    prof = gaussian_filter1d(prof, SMOOTH_PC / D_STEP, mode="nearest")
    return prof


def fill_nearest(a):
    """Fill NaN cells with the value of the nearest filled cell."""
    a = np.asarray(a, float)
    ok = np.isfinite(a)
    if ok.all() or not ok.any():
        return np.nan_to_num(a)
    _, (ii, jj) = distance_transform_edt(~ok, return_indices=True)
    return a[ii, jj]


def smooth_distance(d0, err, sigma=1.0):
    """Uncertainty-weighted Gaussian smoothing over neighbouring sight-lines; NaNs stay NaN."""
    ok = np.isfinite(d0) & np.isfinite(err)
    w = np.where(ok, 1.0 / np.maximum(np.nan_to_num(err), 5.0) ** 2, 0.0)
    num = gaussian_filter(np.where(ok, d0, 0.0) * w, sigma, mode="constant")
    den = gaussian_filter(w, sigma, mode="constant")
    out = num / np.maximum(den, 1e-12)
    return np.where(np.isfinite(d0), out, np.nan)


def map_coarse_to_fine(a, lc, bc, FL, FB):
    """Bilinear interpolation of a filled coarse grid onto fine-grid positions."""
    f = RegularGridInterpolator((bc, lc), a, bounds_error=False, fill_value=None)
    return f(np.column_stack([FB.ravel(), FL.ravel()])).reshape(FL.shape)


def main():
    neb = load_nebula(nebula_name_from_args())
    s = dict(np.load(data_dir(neb) / "stars.npz"))
    out = output_dir(neb)

    good = (s["parallax"] / s["parallax_error"] > MIN_PARALLAX_OVER_ERROR) & np.isfinite(s["ag"])
    dist = 1000.0 / s["parallax"]
    good &= (dist < neb["d_max"])
    l = wrap_l(s["l"][good], neb)
    b = s["b"][good]
    dist, ag = dist[good], s["ag"][good].astype(float)
    print(f"{neb['title']}: {len(dist):,} stars with good distance and dimming")

    tree = cKDTree(unit_vectors(l, b))
    beam = 2 * np.sin(np.radians(neb["beam_deg"]) / 2)   # chord length on unit sphere

    px = neb["pixel_deg"]
    lc = np.arange(neb["l_min"] + px / 2, neb["l_max"], px)
    bc = np.arange(neb["b_min"] + px / 2, neb["b_max"], px)
    grid = np.arange(0, neb["d_max"] + D_STEP, D_STEP)

    n_l, n_b = len(lc), len(bc)
    d0 = np.full((n_b, n_l), np.nan)
    d0_err = np.full_like(d0, np.nan)
    jump = np.full_like(d0, np.nan)
    a_front = np.full_like(d0, np.nan)
    signif = np.full_like(d0, np.nan)
    nstars = np.zeros((n_b, n_l), int)
    density = np.zeros((n_b, n_l, len(grid)), np.float32)
    examples = []

    for ib, bb in enumerate(bc):
        for il, ll in enumerate(lc):
            idx = tree.query_ball_point(unit_vectors([ll], [bb])[0], beam)
            nstars[ib, il] = len(idx)
            if len(idx) < MIN_STARS:
                continue
            idx = np.asarray(idx)
            o = np.argsort(dist[idx])
            d, a = dist[idx][o], ag[idx][o]
            a = np.clip(a, None, np.percentile(a, 99))     # tame a few wild values

            prof = dimming_profile(d, a, grid)
            density[ib, il] = np.clip(np.gradient(prof, D_STEP), 0, None)  # mag per pc

            dj, lo, hi, rms, j = best_step(d, a)
            sig = (hi - lo) / (rms * np.sqrt(1 / j + 1 / (len(a) - j)))
            boots = []
            for _ in range(N_BOOT):
                r = np.sort(RNG.integers(0, len(d), len(d)))
                boots.append(best_step(d[r], a[r])[0])
            a_front[ib, il], jump[ib, il], signif[ib, il] = lo, hi - lo, sig
            if hi - lo >= MIN_JUMP and sig >= MIN_SIGNIFICANCE:
                d0[ib, il] = dj
                d0_err[ib, il] = np.std(boots)
            examples.append((hi - lo, ll, bb, d, a, prof, dj, lo, hi))
        print(f"  row {ib + 1}/{n_b} done", end="\r", flush=True)
    print()

    found = np.isfinite(d0)

    # ---- smooth the near-face distance across the sky ---------------------
    # Neighbouring sight-lines share most of their stars' cloud, so averaging
    # each with its neighbours (weighted by how sure each one is) cuts the
    # +-20 pc jitter without blurring real changes over a degree or more.
    d0_smooth = smooth_distance(d0, d0_err)
    d0_fill = fill_nearest(d0_smooth)
    afront_fill = fill_nearest(np.where(np.isfinite(a_front), a_front, np.nan))

    # ---- fine dust map: star by star ---------------------------------------
    # Every star BEHIND the cloud tells us how much dust lies in front of it
    # at its exact position. Medians of these over tiny patches (FINE_R) give a
    # map much sharper than the sight-line grid: dark lanes, pillars, edges.
    il_s = np.clip(np.round((l - lc[0]) / px).astype(int), 0, n_l - 1)
    ib_s = np.clip(np.round((b - bc[0]) / px).astype(int), 0, n_b - 1)
    behind = dist > d0_fill[ib_s, il_s] + 30
    excess = ag - afront_fill[ib_s, il_s]
    bt = cKDTree(unit_vectors(l[behind], b[behind]))
    ex_b = excess[behind]
    fine_deg = neb.get("fine_deg", FINE_DEG)
    fine_r = neb.get("fine_r", FINE_R)
    fl = np.arange(neb["l_min"] + fine_deg / 2, neb["l_max"], fine_deg)
    fb = np.arange(neb["b_min"] + fine_deg / 2, neb["b_max"], fine_deg)
    FL, FB = np.meshgrid(fl, fb)
    hits = bt.query_ball_point(unit_vectors(FL.ravel(), FB.ravel()),
                               2 * np.sin(np.radians(fine_r) / 2))
    column = np.array([np.median(ex_b[h]) if len(h) >= 3 else np.nan for h in hits])
    nback = np.array([len(h) for h in hits]).reshape(FL.shape)
    column = column.reshape(FL.shape)
    # Patches with too few stars behind them are the thickest dust (Gaia can't
    # see through): give them at least the sight-line jump, and a bit more.
    jfill = fill_nearest(np.where(np.isfinite(jump), jump, 0.0))
    coarse_at_fine = jfill[np.clip(np.round((FB - bc[0]) / px).astype(int), 0, n_b - 1),
                           np.clip(np.round((FL - lc[0]) / px).astype(int), 0, n_l - 1)]
    column = np.where(np.isfinite(column), column, 1.3 * np.maximum(coarse_at_fine, 0.5))
    column = np.clip(gaussian_filter(column, 0.6), 0, None)
    d0_at_fine = map_coarse_to_fine(d0_fill, lc, bc, FL, FB)
    print(f"Fine dust map: {FL.size:,} patches of {fine_deg} deg, "
          f"{(nback < 3).mean():.0%} too thick to see through (filled from the coarse map)")

    summary = {
        "nebula": neb["title"],
        "stars_used": int(len(dist)),
        "sightlines": int((nstars >= MIN_STARS).sum()),
        "sightlines_with_cloud": int(found.sum()),
        "dimming_start_pc_median": float(np.nanmedian(d0)),
        "dimming_start_pc_10th_percentile": float(np.nanpercentile(d0, 10)),
        "dimming_start_pc_90th_percentile": float(np.nanpercentile(d0, 90)),
        "typical_uncertainty_pc": float(np.nanmedian(d0_err)),
        "max_jump_mag": float(np.nanmax(jump)),
    }
    print(json.dumps(summary, indent=2))
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    np.savez_compressed(out / "dimming.npz", l=lc, b=bc, grid=grid, d0=d0, d0_err=d0_err,
                        jump=jump, a_front=a_front, signif=signif, nstars=nstars,
                        density=density, d0_smooth=d0_smooth,
                        fine_l=fl, fine_b=fb, column=column, d0_fine=d0_at_fine)

    # ---- check plots -------------------------------------------------------
    ext = [neb["l_min"], neb["l_max"], neb["b_min"], neb["b_max"]]  # x axis flipped below: l increases to the left
    fig, ax = plt.subplots(3, 1, figsize=(11, 12), constrained_layout=True)
    im = ax[0].imshow(np.where(np.isfinite(jump), jump, np.nan), origin="lower", extent=ext,
                      cmap="magma", aspect="equal")
    fig.colorbar(im, ax=ax[0], label="jump in dimming A_G (mag)")
    ax[0].set_title(f"{neb['title']}: how much the dust dims the stars behind it")
    im = ax[1].imshow(d0, origin="lower", extent=ext, cmap="viridis", aspect="equal")
    fig.colorbar(im, ax=ax[1], label="distance where dimming starts (pc)")
    ax[1].set_title("Distance where the dimming starts")
    for a_ in ax[:2]:
        a_.invert_xaxis()
        a_.set_xlabel("galactic longitude l (deg)")
        a_.set_ylabel("galactic latitude b (deg)")
    LL = np.broadcast_to(lc, d0.shape)
    ax[2].errorbar(LL[found], d0[found], yerr=d0_err[found], fmt=".", ms=3, alpha=0.4,
                   elinewidth=0.5)
    ax[2].invert_xaxis()
    ax[2].set_xlabel("galactic longitude l (deg)")
    ax[2].set_ylabel("dimming starts at (pc)")
    ax[2].set_title("Near-face distance along the cloud")
    fig.savefig(out / "step2_maps.png", dpi=110)

    examples.sort(key=lambda e: -e[0])
    picks = [examples[i] for i in np.linspace(0, len(examples) // 2, 6).astype(int)]
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.5), constrained_layout=True)
    for axx, (jmp, ll, bb, d, a, prof, dj, lo, hi) in zip(axs.flat, picks):
        axx.scatter(d, a, s=3, alpha=0.4, color="0.4")
        axx.plot(grid, prof, color="tab:red", lw=2, label="dimming so far")
        axx.step([0, dj, neb["d_max"]], [lo, hi, hi], where="post", color="tab:blue",
                 lw=1.5, label=f"step at {dj:.0f} pc")
        axx.set_xlim(0, neb["d_max"])
        axx.set_ylim(-0.2, max(1.0, np.percentile(a, 98) + 0.3))
        axx.set_title(f"l={ll % 360:.1f}, b={bb:.1f}  (jump {jmp:.2f} mag)")
        axx.set_xlabel("distance (pc)")
        axx.set_ylabel("A_G (mag)")
        axx.legend(fontsize=8, loc="upper left")
    fig.suptitle("Example sight-lines: each dot is a Gaia star")
    fig.savefig(out / "step2_sightlines.png", dpi=110)

    fig, axx = plt.subplots(figsize=(12, 12 * (fb[-1] - fb[0]) / (fl[-1] - fl[0]) + 1),
                            constrained_layout=True)
    axx.imshow(column, origin="lower", extent=ext, cmap="gray_r", vmin=0,
               vmax=np.percentile(column, 99.5), aspect="equal")
    axx.invert_xaxis()
    axx.set_title("Fine dust map from stars behind the cloud (dark = more dust)")
    axx.set_xlabel("galactic longitude l (deg)")
    axx.set_ylabel("galactic latitude b (deg)")
    fig.savefig(out / "step2_fine_dust.png", dpi=110)
    print(f"Saved results and plots in {out}")


if __name__ == "__main__":
    main()

