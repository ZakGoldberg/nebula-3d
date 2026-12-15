# Nebulae in 3D from Gaia

Builds a rotatable, zoomable 3D model of a dusty nebula from Gaia DR4 stars.

## The idea

Dust can't be seen directly, but it dims the light of stars behind it. Gaia
gives, for each star, a **distance** (from parallax) and how much it is
**dimmed** (A_G, extinction). Along any direction:

- stars in front of the cloud are clear,
- stars behind it are suddenly dimmed.

The distance of that jump is **where the dimming starts**: the near face of
the cloud. Doing this on a grid across the sky gives the cloud's shape in 3D.
Then each star *behind* the cloud says how much dust is in front of it, which
maps the dark lanes far more finely across the sky.

The viewer draws it like an astrophotograph: measured dust absorbs light;
glow is added where the real hot stars would light that dust (pink where O
stars make hydrogen glow, blue where B stars light the dust). The glow is a
physical model, not a measurement, and the page says so.

## Run it

```powershell
C:\apps\nebula\.venv\Scripts\python.exe C:\apps\nebula\run_all.py orion
```

That runs the three steps and opens `viewer\orion.html`. Each step can also be run on its own:

| Step | Script | Makes |
|---|---|---|
| 1 | `step1_download.py <name>` | `data\<name>\stars.npz` (tiled, resumable Gaia archive download) |
| 2 | `step2_find_dimming.py <name>` | `output\<name>\dimming.npz`, `summary.json`, check plots `step2_maps.png`, `step2_sightlines.png` |
| 3 | `step3_build_viewer.py <name>` | `viewer\<name>.html` (one self-contained page) |

## Adding a nebula

Add an entry to `nebulae.json`: a galactic-coordinate box (`l_min`, `l_max`,
`b_min`, `b_max`; `l_min` may be negative to cross l = 0), a distance window
(`d_min`, `d_max`, roughly 0.4x to 2.2x the expected distance), grid sizes, a
colour palette (thin dust to thick dust) and optional landmarks (directions
only). Then run `run_all.py <name>`.

Optionally add `lights` (the hot stars that light the nebula) as in the
`orion` entry.

Done: `orion` (Orion A + B, photo-style, with lights), `orion_a`.
Ready to go: `rho_ophiuchi`, `taurus`, `california`, `lupus`.

## Limits

- Works for **dust** (dark nebulae and the molecular clouds behind bright
  ones) within about 1–1.5 kpc. Further away, Gaia parallaxes are too
  uncertain.
- Single-star distances are good to ~10%; each cloud-face distance combines
  hundreds of stars and is good to about ±20 pc. The dust is placed in a thin
  layer (about 7 pc) behind that face; that thickness is assumed.
- Stars behind very thick dust are too faint for Gaia, so the densest cores
  are under-sampled.

## Figures for Wikipedia

`make_wiki_figure.py <name>` makes a two-panel figure of the measured dust only
(sky map coloured by distance, and a top-down view) in `output\wikimedia\`.
See `publishing\WIKIMEDIA.md` for uploading it.

## Citing and licence

Code: MIT (see `LICENSE`). If you use it, please cite it (see `CITATION.cff`).
Gaia data: ESA/Gaia/DPAC, CC BY-SA 3.0 IGO. This work has made use of data from
the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia),
processed by the Gaia Data Processing and Analysis Consortium (DPAC).

