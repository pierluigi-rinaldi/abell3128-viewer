import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u
R = "/net/texel/data/users/rinaldi/roman_test"
S = Table.read(f"{R}/photoz_v1/sharpness.fits"); C = Table.read(f"{R}/photoz_v1/abell_sex_all_v2.fits"); G = Table.read(f"{R}/ancillary/gaia/gaia_dr3_abell3128.fits")
g = lambda t, c: np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan)
gc = [c for c in G.colnames if c.lower() in ("phot_g_mean_mag",)][0]
cc = SkyCoord(g(C, "ra") * u.deg, g(C, "dec") * u.deg); gg = SkyCoord(g(G, "ra") * u.deg, g(G, "dec") * u.deg)
idx, sep, _ = gg.match_to_catalog_sky(cc); ok = sep.arcsec < 0.3; gi = idx[ok]; gmag = g(G, gc)[ok]
print("Gaia matched:", ok.sum())
Z9 = [97169, 219816, 127220, 127292, 100311, 105749, 169864, 208047, 180473, 104057, 87822, 157858, 175897, 180235, 19460, 220748, 132571, 82131, 174692, 196607, 160362, 303791, 201954]
pos = {int(v): k for k, v in enumerate(np.asarray(S["id"]))}; thr = {}
plt.rcParams.update({"font.size": 18, "font.weight": "bold", "axes.linewidth": 3, "axes.labelweight": "bold"})
fig, ax = plt.subplots(1, 5, figsize=(26, 5.5))
for j, b in enumerate(("F062", "F106", "F146", "F158", "F213")):
    fr = g(S, f"frac2_{b}"); sn = g(C, f"fap_{b.lower()}") / g(C, f"eap_{b.lower()}")
    fs = fr[gi]; m = np.isfinite(fs) & (sn[gi] > 20) & (gmag > 18.5)          # skip saturated bright stars
    p = np.percentile(fs[m], [50, 99, 99.5, 100]); t = round(max(p[2], np.median(fs[m]) + 6 * 1.4826 * np.median(np.abs(fs[m] - np.median(fs[m])))) + 0.03, 2); thr[b] = t
    al = np.isfinite(fr); nfl = int((fr > t).sum())
    print(f"{b}: Gaia stars n={m.sum()} frac2 median {p[0]:.3f} p99 {p[1]:.3f} p99.5 {p[2]:.3f} max {p[3]:.3f} -> thr {t:.2f}; flagged {nfl} of {al.sum()} ({100*nfl/al.sum():.2f}%)")
    a = ax[j]; bins = np.linspace(0, 1.2, 97)
    a.hist(fr[al], bins, histtype="step", lw=3, color="0.4", density=True, label="all S/N>5"); a.hist(fs[m], bins, histtype="step", lw=3, color="tab:blue", density=True, label="Gaia stars")
    a.axvline(t, color="tab:red", lw=3, ls="--"); a.set_yscale("log"); a.set_title(b); a.set_xlabel("flux fraction in brightest 2×2")
    for i in Z9:
        v = fr[pos[i]]
        if np.isfinite(v): a.axvline(v, color="tab:orange", lw=1.5, alpha=0.7)
ax[0].legend(fontsize=14); fig.tight_layout(); fig.savefig(f"{R}/png/sharpness_calib.png", dpi=70)
fl = np.zeros(len(S), bool); worst = np.zeros(len(S))
for b, t in thr.items():
    fr = g(S, f"frac2_{b}"); fl |= fr > t; worst = np.fmax(worst, np.nan_to_num(fr / t))
S["pixart"] = fl; S["sharp_ratio"] = worst.astype(np.float32); S.meta["THRESH"] = str(thr); S.write(f"{R}/photoz_v1/sharpness.fits", overwrite=True)
print("pixart flagged total:", int(fl.sum()), " thresholds", thr)
print("z>9 list flagged:", [i for i in Z9 if fl[pos[i]]]); print("z>9 list kept:", [i for i in Z9 if not fl[pos[i]]])
H = Table.read(f"{R}/photoz_v1/highz_robust_v2.fits"); hf = [int(i) for i in H["id"] if fl[pos[int(i)]]]
print(f"robust 298: flagged {len(hf)}", hf[:40])
