"""
STEP 1: Download Gaia DR4 stars towards a nebula.

What this does, in plain words:
  1. Cuts the nebula's patch of sky (from nebulae.json) into small tiles.
  2. For each tile, asks the Gaia archive for every star that has
       - a good parallax (so we know its distance to ~10%),
       - a Gaia estimate of how much dust dims it (A_G, "extinction"),
       - a clean astrometric solution (RUWE < 1.4).
  3. Saves each tile as it arrives, so if anything fails you just run it
     again and it carries on where it stopped.
  4. Joins the tiles into one file: data/<nebula>/stars.npz

Run it with:
  C:\\apps\\nebula\\.venv\\Scripts\\python.exe C:\\apps\\nebula\\step1_download.py orion_a
"""

import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.gaia import Gaia

from common import load_nebula, nebula_name_from_args, data_dir, wrap_l

TILE_DEG = 1.5
PARALLEL_JOBS = 4
MIN_PARALLAX_OVER_ERROR = 8      # step 2 applies a stricter cut; keep a little slack here
COLUMNS = ("source_id, l, b, parallax, parallax_error, ag, ebpminrp, "
           "phot_g_mean_mag, bp_rp")
Gaia.ROW_LIMIT = -1


def tile_query(l_c, b_c, radius, min_parallax):
    c = SkyCoord(l=l_c * u.deg, b=b_c * u.deg, frame="galactic").icrs
    return f"""
        SELECT {COLUMNS}
        FROM gaiadr4.gaia_source
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec),
                           CIRCLE('ICRS', {c.ra.deg:.5f}, {c.dec.deg:.5f}, {radius:.4f}))
          AND parallax > {min_parallax:.4f}
          AND parallax_over_error > {MIN_PARALLAX_OVER_ERROR}
          AND ruwe < 1.4
          AND ag IS NOT NULL
    """


def fetch(query, tries=4):
    for attempt in range(1, tries + 1):
        try:
            return Gaia.launch_job_async(query, verbose=False).get_results()
        except Exception as e:  # the archive sometimes hiccups; wait and retry
            print(f"    archive error ({e.__class__.__name__}: {str(e)[:80]}), "
                  f"retry {attempt}/{tries}", flush=True)
            time.sleep(10 * attempt)
    raise RuntimeError("Gaia archive kept failing; run the script again later.")


def main():
    neb = load_nebula(nebula_name_from_args())
    out = data_dir(neb)
    tiles_dir = out / "tiles"
    tiles_dir.mkdir(exist_ok=True)

    min_parallax = 1000.0 / (neb["d_max"] * 1.15)   # a bit beyond d_max
    ls = np.arange(neb["l_min"], neb["l_max"], TILE_DEG) + TILE_DEG / 2
    bs = np.arange(neb["b_min"], neb["b_max"], TILE_DEG) + TILE_DEG / 2
    radius = TILE_DEG / np.sqrt(2) * 1.02           # circle covering the square tile

    tiles = [(l, b) for b in bs for l in ls]
    print(f"{neb['title']}: {len(tiles)} tiles of {TILE_DEG} deg\n")

    def get_tile(i, l_c, b_c):
        f = tiles_dir / f"tile_{l_c:+08.3f}_{b_c:+07.3f}.npz"
        label = f"[{i}/{len(tiles)}] l={l_c % 360:.2f} b={b_c:+.2f}"
        if f.exists():
            print(f"{label}: already have it", flush=True)
            return
        t = fetch(tile_query(l_c, b_c, radius, min_parallax))
        cols = {}
        for name in t.colnames:
            col = t[name]
            if name == "source_id":
                cols[name] = np.asarray(col, dtype=np.int64)
            else:   # missing values become NaN
                cols[name] = np.ma.filled(np.ma.asarray(col, dtype=float), np.nan)
        np.savez_compressed(f, **cols)
        print(f"{label}: {len(t):,} stars", flush=True)

    # Ask for a few tiles at once: most of the wait is the archive queueing each job.
    with ThreadPoolExecutor(max_workers=PARALLEL_JOBS) as pool:
        for fut in [pool.submit(get_tile, i, l, b) for i, (l, b) in enumerate(tiles, 1)]:
            fut.result()

    # Join tiles, remove duplicates where circles overlap, keep only the box.
    parts = [dict(np.load(f)) for f in sorted(tiles_dir.glob("tile_*.npz"))]
    allcols = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    _, keep = np.unique(allcols["source_id"], return_index=True)
    allcols = {k: v[keep] for k, v in allcols.items()}
    lw = wrap_l(allcols["l"], neb)
    inbox = ((lw >= neb["l_min"]) & (lw <= neb["l_max"]) &
             (allcols["b"] >= neb["b_min"]) & (allcols["b"] <= neb["b_max"]))
    allcols = {k: v[inbox] for k, v in allcols.items()}
    np.savez_compressed(out / "stars.npz", **allcols)
    print(f"\nDone: {inbox.sum():,} stars saved to {out / 'stars.npz'}")


if __name__ == "__main__":
    main()
