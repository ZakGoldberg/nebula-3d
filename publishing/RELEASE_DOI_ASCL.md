# Getting a DOI (Zenodo) and an ASCL entry

Everything in the repo is ready: `LICENSE` (MIT), `CITATION.cff`, `.zenodo.json`.
What's left needs your accounts, in this order.

## 1. Make the GitHub repo public (Zenodo only archives public repos)

```
gh repo edit ZakGoldberg/nebula-3d --visibility public --accept-visibility-change-consequences
git push origin main
```
Check first that nothing private is committed (data/, output/, viewer/ and
.claude/ are git-ignored).

## 2. Connect Zenodo (one-time, ~3 minutes)

1. https://zenodo.org → "Log in" → "Log in with GitHub".
2. Top-right menu → **GitHub** → flip the switch next to `ZakGoldberg/nebula-3d` to ON.

## 3. Make a release (this is what creates the DOI)

```
gh release create v1.0.0 --title "nebula-3d 1.0.0" --notes "First public release: 3D dust shapes of Orion A, Orion A+B and the Horsehead/Orion B cloud from Gaia DR4, with WebGL viewer."
```
Within a few minutes Zenodo shows the record with a DOI (10.5281/zenodo.NNNNNNN).
Then add the DOI badge and DOI to `README.md` and `CITATION.cff` (`doi:` line).

## 4. Submit to the ASCL (Astrophysics Source Code Library)

ASCL entries get indexed in NASA ADS, so the code becomes citable there.
Rule: the code must be used in, or described in, a refereed or ADS-indexed work
(e.g. an RNAAS note, item 2 on the list). If ASCL replies asking for that,
submit after the RNAAS note is out.

Form: https://ascl.net/code/submit

- **Code name:** nebula-3d
- **Title:** nebula-3d: 3D shapes of nebulae from Gaia star dimming
- **Credit (authors):** Plant, Benjamin
- **Abstract:**
  nebula-3d builds three-dimensional models of nearby dusty nebulae and
  molecular clouds from Gaia DR4 astrometry and extinction. For each
  sight-line on a sky grid, stars are ordered by parallax distance and the
  distance at which their extinction (A_G) jumps marks the near face of the
  cloud; stars behind the cloud then give the dust column at finer angular
  resolution. The code downloads the Gaia data in resumable tiles, finds the
  cloud distances with uncertainties, and writes check plots, a 3D dust grid
  and a self-contained WebGL viewer. The viewer draws the measured dust and
  stars and, separately labelled, a physical model of the glow from the hot
  stars that light the cloud, with dust shadows. It works for clouds within
  about 1-1.5 kpc.
- **Site list:** https://github.com/ZakGoldberg/nebula-3d ; https://doi.org/10.5281/zenodo.NNNNNNN
- **Described/used in:** (the RNAAS note's ADS bibcode, once published)
