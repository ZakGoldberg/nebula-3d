# Notes for Claude: making a new nebula

The user asks for "nebula X" with minimal input from them. Do this:

1. Pick the sky box. Look up X's galactic coordinates and approximate distance
   (literature, e.g. Zucker et al. 2019/2020 cloud distances). Make the box
   cover the whole dust complex, not just the bright part. Emission nebulae
   (e.g. M42, NGC 1499) are done through the molecular cloud around/behind them.
2. Add an entry to `nebulae.json` (copy an existing one). `d_min` ~0.4x and
   `d_max` ~2.2x the expected distance. `pixel_deg` 0.2 (~0.25-0.3 for big
   areas over ~150 sq deg, to keep query and run times sane). Pick 4 colours
   dark->bright that suit the object. 2-4 landmarks (directions only).
   For a nebula that glows (emission/reflection), add `lights`: the hot stars
   that light it, with ra/dec, literature distance `d`, V `mag`, `kind` O
   (ionising -> pink) or B (reflection -> blue) and relative `power` (see the
   `orion` entry). O stars within 40 pc of the measured cloud face get snapped
   just in front of it. Without lights, Gaia's own hot stars give blue light only.
   Optional per-nebula keys: `glow_rgb` / `core_rgb` (hydrogen colour; classic
   Ha photos are deep red [1.0,0.13,0.17], default is magenta-pink),
   `hii_spheres` (default true: a glowing gas ball round each O star, carved
   away where dust shades it, which gives sharp ionisation fronts like IC 434;
   `orion` keeps it off because the user liked that look), `fine_deg`/`fine_r`
   (fine dust map resolution; 0.03/0.05 for small targets).
3. Run `.venv\Scripts\python.exe run_all.py <key> --no-open` in the background
   (step 1 is the slow part; it resumes if re-run).
4. Check `output\<key>\step2_maps.png`, `step2_fine_dust.png` and `step2_sightlines.png`: the jumps
   should be clear in the sight-line plots and the median dimming distance
   should be close to the literature value. If too few sight-lines have a
   cloud, lower MIN_SIGNIFICANCE / widen beam_deg; if the dust is too far
   (beyond ~1.5 kpc), tell the user Gaia distances won't support it.
5. Look at the page (serve `viewer\` with `python -m http.server`; file:// does
   not open in the browser pane). "View from Earth" should resemble a photo
   of the object: open a classic photo of it (e.g. its Wikipedia/Commons
   images) and compare colour, where the glow sits relative to the dark cloud,
   and the bright stars. Gaia resolves dust to ~3 arcmin, so features smaller
   than that (e.g. the Horsehead's head) can't appear. Brightness knobs are constants at the top of step 3
   (EMIS_GAIN, REFL_GAIN, GAS_GAIN, AMBIENT); dust darkness is the 0.15 factor
   in the template's fragment shader.
6. Publish `viewer\<key>.html` as a private artifact and give the user the link.

Editing: don't rewrite files with PowerShell Get-Content/Set-Content (5.1 reads
UTF-8 without BOM as ANSI and garbles ·, –, θ). Use the Edit tool or Python.

Rendering: one point cloud, sorted back-to-front every time the camera moves,
premultiplied blending (One, OneMinusSrcAlpha). Dust has alpha (absorbs),
gas and stars have alpha 0 (emit). The dust and stars are measured; the glow
is a model, and the page says so. Lighting has shadows (class Shadows in
step 3: dust in a 1 pc voxel grid, ray-marched from each star), so only cloud
faces that see the star glow; without them you get ring artifacts.

Published: orion -> https://claude.ai/artifact/81444Cog8utVMq9esRJcTp
(built before shadows/HII spheres; rebuilding it changes its look).

Gaia: uses `gaiadr4.gaia_source` (columns parallax, ag, ebpminrp, l, b, ruwe).
The archive occasionally returns HTTP 500 on aggregate queries; plain
row queries per tile work. The venv is `C:\apps\nebula\.venv` (Python 3.15).
