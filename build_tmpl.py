"""Model spectra for the web panel. Lazy model = TEMPL[row at z] (19 templates, IGM + z-dependent SFH included) . coeffs.
1) products_v1/tmpl/z<k>.bin: Float32 [19 x 300], templates at z = k*0.05 (nearest 0.01 row), bin-averaged onto
   300 log-spaced observed wavelengths 0.35-5.5 um (same flux units as the coefficients' product = catalog nJy).
2) cat/*.json rows get r[17] = best-fit coeffs, r[18] = low-z coeffs, sparse [idx, c, idx, c, ...] (4 significant digits).
Checks the rebuilt model against Lazy's own F158 model flux for a sample of sources."""
import json, glob, os, numpy as np
from astropy.io import fits
R = "/net/texel/data/users/rinaldi/roman_test"; f = f"{R}/photoz_v1/lazy_all15v2_results.fits"; O = f"{R}/products_v1/tmpl"; os.makedirs(O, exist_ok=True)
T = fits.getdata(f, "TEMPL"); names = [n for n in T.dtype.names if n != "z"]; zt = np.asarray(T["z"]); w0 = np.asarray(T[names[0]][0], float)
NL = 300; lg = np.linspace(np.log10(0.35), np.log10(5.5), NL + 1); lc = 10 ** (0.5 * (lg[1:] + lg[:-1]))
def rebin(lam, fl):          # mean of f_nu in each log-lambda bin via the cumulative integral; falls back to interpolation in empty bins
    x = np.log10(lam); ci = np.r_[0, np.cumsum(0.5 * (fl[1:] + fl[:-1]) * np.diff(x))]
    I = np.interp(lg, x, ci); m = np.diff(I) / np.diff(lg); fi = np.interp(np.log10(lc), x, fl)
    nin = np.histogram(x, lg)[0]; return np.where(nin >= 2, m, fi)
ZK = np.round(np.arange(0, 15.0001, 0.05), 2)
for k, z in enumerate(ZK):
    it = int(np.argmin(np.abs(zt - z))); lam = w0 * (1 + zt[it]) / 1e4
    A = np.array([rebin(lam, np.asarray(T[n][it], float)) for n in names], np.float32); A[~np.isfinite(A)] = 0
    A.tofile(f"{O}/z{k}.bin")
json.dump({"dz": 0.05, "nz": len(ZK), "ntempl": len(names), "lam": [round(float(x), 5) for x in lc], "names": names}, open(f"{O}/meta.json", "w"))
print("templates written", len(ZK), flush=True)
# verification: rebuilt model at the F158 pivot vs Lazy f158 model flux
S = fits.getdata(f, "SUMMARY"); ids = np.asarray(S["ID"]); C = np.asarray(S["coeffs"], float); CL = np.asarray(S["coeffs_lowz"], float)
rng = np.random.default_rng(0); smp = rng.choice(len(S), 400, replace=False); rat = []
j158 = int(np.argmin(np.abs(lc - 1.577)))
for i in smp:
    z = S["z_best"][i]
    if not np.isfinite(z) or z < 0 or not S["f158"][i] > 0: continue
    A = np.fromfile(f"{O}/z{int(round(z / 0.05))}.bin", np.float32).reshape(len(names), NL); rat.append(float(A[:, j158] @ C[i]) / S["f158"][i])
rat = np.array(rat); print(f"model/Lazy F158: median {np.median(rat):.3f}, 16-84% {np.percentile(rat,16):.3f}-{np.percentile(rat,84):.3f}", flush=True)
# add sparse coefficients to the catalog cells
pos = {int(v): k for k, v in enumerate(ids)}
def sp(c): o = []; [o.extend([int(j), float(f"{c[j]:.4g}")]) for j in np.nonzero(c > 0)[0]]; return o
tot = 0
for fn in glob.glob(f"{R}/products_v1/cat/*_*.json"):
    rows = json.load(open(fn))
    for r in rows:
        k = pos[r[0]]; r[17:] = [sp(C[k]), sp(CL[k])]
    s = json.dumps(rows, separators=(",", ":")); tot += len(s); open(fn, "w").write(s)
print(f"cat cells updated, total {tot/1e6:.0f} MB", flush=True)
