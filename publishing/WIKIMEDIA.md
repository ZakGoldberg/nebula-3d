# Uploading the Orion figure to Wikimedia Commons and Wikipedia

File: `publishing/orion_3d_dust_gaia.png` (3000 x 1320). Rebuild with
`.venv\Scripts\python.exe make_wiki_figure.py orion` (writes to `output\wikimedia\`).

Only the **measured** dust is shown (no modelled glow), and the main point
(Orion A is a filament tilted away from us, its Orion Nebula end nearest at
~390 pc and its tail at ~450-470 pc) is already published (Großschedl et al.
2018, A&A 619, A106). That matters: Wikipedia accepts your own images
(WP:OI) but not new, unpublished findings (WP:NOR).

## 1. Upload to Commons (about 5 minutes)

1. Sign in (or create an account) at https://commons.wikimedia.org
2. Open https://commons.wikimedia.org/wiki/Special:UploadWizard
3. Upload `orion_3d_dust_gaia.png`. Choose "This file is my own work", licence
   **CC BY-SA 4.0** (required anyway: the Gaia data are CC BY-SA 3.0 IGO).
4. Title: `Orion A and B molecular clouds 3D dust map from Gaia DR4.png`
5. After upload, click "Edit" on the file page and replace the text with:

```
=={{int:filedesc}}==
{{Information
|description={{en|1=Three-dimensional map of the dust in the Orion A and Orion B molecular clouds, measured from Gaia DR4. For each direction, Gaia stars were ordered by parallax distance; the distance at which their extinction (A<sub>G</sub>) suddenly rises marks the near face of the cloud. '''Left:''' the dust on the sky in galactic coordinates, darker where there is more dust and coloured by the distance of its near face. '''Right:''' the same clouds seen from above, with the Sun at the bottom. Orion A is a long filament tilted away from the Sun: its head around the Orion Nebula (M42) is about 390 pc away, its tail about 450–470 pc, in agreement with Großschedl et al. (2018). 93,568 stars; typical uncertainty of each cloud distance ±26 pc.}}
|date=2026-12-15
|source={{own}}, made with [https://github.com/ZakGoldberg/nebula-3d nebula-3d] from Gaia DR4 data (ESA/Gaia/DPAC, CC BY-SA 3.0 IGO).
|author=Benjamin Plant. Gaia data: ESA/Gaia/DPAC
}}


=={{int:license-header}}==
{{self|cc-by-sa-4.0}}
{{ESA-Gaia-DPAC}}<!-- delete this line if Commons says the template does not exist -->

[[Category:Orion Molecular Cloud Complex]]
[[Category:Gaia (spacecraft)]]
[[Category:Astronomical maps]]
[[Category:Interstellar medium]]
```
(If any category shows red, remove it; HotCat suggestions on the page work too.)

## 2. Add it to Wikipedia

Article: **Orion molecular cloud complex** (en.wikipedia.org). Click "Edit",
find the section about Orion A / structure (or the end of the lead's
infobox area) and add:

```
[[File:Orion A and B molecular clouds 3D dust map from Gaia DR4.png|thumb|upright=2|3D dust map of Orion A and B from Gaia DR4 stars. Left: dust on the sky, coloured by distance. Right: seen from above; Orion A's head near the Orion Nebula is ~390 pc away and its tail ~450–470 pc, so the cloud is tilted away from the Sun.<ref>{{cite journal |last=Großschedl |first=J. E. |display-authors=etal |title=3D shape of Orion A from Gaia DR2 |journal=Astronomy & Astrophysics |volume=619 |pages=A106 |year=2018 |doi=10.1051/0004-6361/201833901}}</ref>]]
```
Edit summary: `Add 3D dust map of Orion A/B from Gaia DR4 (own work, CC BY-SA 4.0); supports existing text on Orion A's tilt`

Also worth trying (one at a time, wait a few days to see the first one stick):
- **Orion Nebula** – in the "Location"/"Physical characteristics" part, a
  shorter caption: "The Orion Nebula lies at the near end of the tilted Orion A cloud".
- Other languages: add the same file on de/fr/es "Orion-Molekülwolkenkomplex" etc.;
  Commons files can be used in every Wikipedia.

Tips: Don't add it to many articles in one go (looks promotional). If someone
reverts, ask on the article's Talk page rather than re-adding.
