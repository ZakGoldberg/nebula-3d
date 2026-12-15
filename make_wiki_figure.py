"""Make a Wikimedia Commons figure from step 2 results (measured data only, no modelled glow).

  .venv\\Scripts\\python.exe make_wiki_figure.py orion

Writes output/wikimedia/<key>_3d_dust_gaia.png and .svg:
  left:  the dust on the sky, coloured by how far away it starts (Gaia DR4)
  right: the same dust seen from above (galactic north), distance from the Sun upwards
"""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, LinearSegmentedColormap

key = sys.argv[1] if len(sys.argv) > 1 else "orion"
root = Path(__file__).parent
cfg = json.loads((root / "nebulae.json").read_text(encoding="utf-8"))[key]
z = np.load(root / "output" / key / "dimming.npz")
S = json.loads((root / "output" / key / "summary.json").read_text(encoding="utf-8"))
out = root / "output" / "wikimedia"; out.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(15, 6.6), gridspec_kw={"width_ratios": [1.45, 1]})

# ---- left: sky map. brightness = dust column, hue = distance of the near face
fl, fb, col, dist = z["fine_l"], z["fine_b"], z["column"], z["d0_fine"]
dmin, dmax = 350, 550
cmap = plt.get_cmap("plasma_r")
rgb = cmap(Normalize(dmin, dmax)(np.nan_to_num(dist, nan=dmax)))[..., :3]
c = np.clip(col / np.nanpercentile(col, 99), 0, 1) ** 0.8
c = np.nan_to_num(c)
img = 1 - c[..., None] * (1 - rgb)              # white background, thick dust = full colour
a1.imshow(img, origin="lower", extent=[fl[0], fl[-1], fb[0], fb[-1]], aspect="equal", interpolation="bilinear")
a1.set_xlim(fl[-1], fl[0])                        # galactic longitude increases to the left (sky view)
a1.set_xlabel("Galactic longitude ℓ (°)"); a1.set_ylabel("Galactic latitude b (°)")
a1.set_title("Dust on the sky, coloured by distance", fontsize=13)
for m in cfg.get("landmarks", []):
    a1.plot(m["l"], m["b"], "o", ms=5, mfc="none", mec="k", mew=1.2)
    a1.annotate(m["name"], (m["l"], m["b"]), xytext=(6, 6), textcoords="offset points", fontsize=9.5,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
sm = plt.cm.ScalarMappable(norm=Normalize(dmin, dmax), cmap=cmap)
cb = fig.colorbar(sm, ax=a1, fraction=0.035, pad=0.02); cb.set_label("Distance where dimming starts (pc)")

# ---- right: top-down view. density summed over latitude, in (x across, y = distance)
l, b, grid, dens = z["l"], z["b"], z["grid"], z["density"]   # dens: (b, l, distance)
l0 = 0.5 * (l[0] + l[-1])
# split Orion A / Orion B by latitude if the box holds both
groups = [("all", np.ones_like(b, bool), "Greys")]
if key in ("orion",):
    groups = [("Orion A", b < -17.5, LinearSegmentedColormap.from_list("a", ["#ffffff00", "#b2182b"])),
              ("Orion B", b >= -17.5, LinearSegmentedColormap.from_list("b", ["#ffffff00", "#2166ac"]))]
L, G = np.meshgrid(np.radians(l - l0), grid)
X, Y = G * np.sin(-L), G * np.cos(L)               # x positive towards smaller l (right on the sky map)
for name, sel, cm in groups:
    m = np.nansum(dens[sel], axis=0).T              # (distance, l)
    m = m / np.nanpercentile(m[m > 0], 99.5)
    m = np.clip((np.clip(m, 0, 1) - 0.12) / 0.88, 0, 1) ** 1.3   # drop the faint smear along each sight-line
    a2.pcolormesh(X, Y, m, cmap=cm, shading="gouraud", vmin=0, vmax=1, rasterized=True)
    if name != "all":
        a2.plot([], [], "s", color=cm(0.9), ms=10, label=name)
if len(groups) > 1:
    a2.legend(loc="upper left", frameon=False)
a2.set_ylim(300, 650); a2.set_xlim(-60, 60)
a2.set_aspect("equal")
a2.set_xlabel("Across the sky (pc)"); a2.set_ylabel("Distance from the Sun (pc)")
a2.set_title("Seen from above: the clouds in depth", fontsize=13)
a2.annotate("Sun ↓ (Earth)", (0, 300), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=9.5)
a2.grid(alpha=0.25)

fig.suptitle(f"{cfg['title']}: 3D dust map from Gaia DR4", fontsize=15, y=0.99)
fig.text(0.5, 0.01, f"Measured from {S['stars_used']:,} Gaia DR4 stars: extinction (A_G) against parallax distance, "
         f"{S['sightlines_with_cloud']:,} sight-lines with a cloud. Median near-face distance "
         f"{S['dimming_start_pc_median']:.0f} pc, typical uncertainty ±{S['typical_uncertainty_pc']:.0f} pc. "
         "Data: ESA/Gaia/DPAC (CC BY-SA 3.0 IGO).", ha="center", fontsize=9, color="#444")
fig.tight_layout(rect=[0, 0.03, 1, 0.97])
for ext in ("png", "svg"):
    fig.savefig(out / f"{key}_3d_dust_gaia.{ext}", dpi=200)
print("wrote", out / f"{key}_3d_dust_gaia.png")
