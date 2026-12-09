"""UV properties per source for the catalog/viewer (Dec 9): UV slope beta + M_UV with a rest-UV coverage rule.
Usage: python uv_props.py CAT RES OUT   (defaults: v1 photoz/abell_sex_all_v2.fits, lazy_all15v2_results.fits, photoz/uv_props_v1.fits)
Columns: id, z_best, beta, beta_l68, beta_u68, beta_err, beta_model, beta_chi2, beta_nband, beta_bands, beta_poorfit,
  M_UV_lazy (as fitted by Lazy), M_UV (= M_UV_lazy where >= 1 band with S/N >= 3 has its pivot within rest 1000-2000 A, else NaN), muv_cov.
beta_poorfit = 1 where the photo-z fit is poor (Lazy chi2 > 50, ~chi2/nu > 4 for 13-15 bands): beta at a wrong z is meaningless.

UV slope beta (f_lambda ~ lambda^beta) per source from broad-band photometry, at the Lazy z_best (prototype, Dec 9).
Usable band: whole band redward of Ly-alpha and inside the rest UV window, i.e. blue 50%-transmission edge / (1+z) >= 1250 A and
pivot / (1+z) <= 2600 A (Calzetti+94 window range 1268-2580 A); finite flux and error. Fit f_nu = A lambda_piv^(beta+2) in flux
space (handles low/negative fluxes): chi2 on a beta grid -5..+3 (0.01), A analytic, errors with a 5% floor (= Lazy sys_err);
68% range from chi2_min + 1. Valid (else NaN) only if >= 2 usable bands have S/N >= 3 and their pivots span >= 1.25x in wavelength.
beta_model: same bands, same fit, on the Lazy best-fit model fluxes (template beta through the same filters; no errors).
Inputs: photoz/abell_sex_all_v2.fits + lazy_all15v2_results.fits (v1); filter curves from Lazy.jl. Output: photoz/beta_v1_proto.fits"""
import numpy as np
from astropy.table import Table
FD = "/net/texel/data/users/rinaldi/packages/Lazy.jl/src/filter_files"; R = "/net/texel/data/users/rinaldi/roman_test/photoz"
BANDS = [("decam_g", "DECam/decam_g", "f_g", "e_g"), ("decam_r", "DECam/decam_r", "f_r", "e_r"), ("decam_i", "DECam/decam_i", "f_i", "e_i"),
         ("decam_z", "DECam/decam_z", "f_z", "e_z"), ("f062", "roman/wfi/f062", "f_f062", "e_f062"), ("vis", "euclid/VIS", "f_euc_vis", "e_euc_vis"),
         ("f106", "roman/wfi/f106", "f_f106", "e_f106"), ("nisp_y", "euclid/NISP_Y", "f_euc_y", "e_euc_y"), ("nisp_j", "euclid/NISP_J", "f_euc_j", "e_euc_j"),
         ("f146", "roman/wfi/f146", "f_f146", "e_f146"), ("f158", "roman/wfi/f158", "f_f158", "e_f158"), ("nisp_h", "euclid/NISP_H", "f_euc_h", "e_euc_h"),
         ("f213", "roman/wfi/f213", "f_f213", "e_f213")]
piv, blue = [], []
for _, p, _, _ in BANDS:
    w, t = np.loadtxt(f"{FD}/{p}", usecols=(0, 1), unpack=True); piv.append(np.sqrt(np.trapezoid(t * w, w) / np.trapezoid(t / w, w)))
    blue.append(w[np.argmax(t >= 0.5 * t.max())])
piv, blue = np.array(piv), np.array(blue)
for (n, *_), p, b in zip(BANDS, piv, blue): print(f"{n:8s} pivot {p:7.0f}  blue50 {b:7.0f}")
import sys
CAT, RES, OUT = sys.argv[1:4] if len(sys.argv) > 3 else (f"{R}/abell_sex_all_v2.fits", f"{R}/lazy_all15v2_results.fits", f"{R}/uv_props_v1.fits")
C = Table.read(CAT); L = Table.read(RES, hdu=1)
assert np.array_equal(np.asarray(C["id"]), np.asarray(L["ID"]))
z = np.asarray(L["z_best"], float); N = len(z)
F = np.array([np.asarray(C[b[2]], float) for b in BANDS]).T; E = np.array([np.asarray(C[b[3]], float) for b in BANDS]).T
M = np.array([np.asarray(L[b[0]], float) for b in BANDS]).T
E = np.sqrt(E ** 2 + (0.05 * np.abs(F)) ** 2)
use = (blue[None] / (1 + z[:, None]) >= 1250) & (piv[None] / (1 + z[:, None]) <= 2600) & np.isfinite(F) & np.isfinite(E) & (E > 0) & (z[:, None] > 0)
det = use & (F / E >= 3)
lp = np.where(det, piv[None], np.nan); span = np.nanmax(lp, 1) / np.nanmin(lp, 1)
valid = (det.sum(1) >= 2) & (span >= 1.25)
G = np.arange(-5, 3.0001, 0.01); X = np.log(piv / 1500.0)
beta = np.full(N, np.nan); blo = np.full(N, np.nan); bhi = np.full(N, np.nan); bmod = np.full(N, np.nan); chi = np.full(N, np.nan)
idx = np.where(valid)[0]
for s in range(0, len(idx), 20000):
    ii = idx[s:s + 20000]; u = use[ii]; w = np.where(u, 1 / E[ii] ** 2, 0); f = np.where(u, F[ii], 0); m = np.where(u, M[ii], 0)
    P = np.exp((G[:, None] + 2) * X[None, :])                       # (nG, nb) model shape f_nu ~ lambda^(beta+2)
    Sfp = np.einsum("ob,gb->og", w * f, P); Spp = np.einsum("ob,gb->og", w, P ** 2); Sff = (w * f ** 2).sum(1)[:, None]
    c2 = Sff - Sfp ** 2 / Spp; k = np.argmin(c2, 1); cm = c2[np.arange(len(ii)), k]
    beta[ii] = G[k]; chi[ii] = cm; inside = c2 <= cm[:, None] + 1
    blo[ii] = np.where(inside, G[None], np.inf).min(1); bhi[ii] = np.where(inside, G[None], -np.inf).max(1)
    wm = u.astype(float); Smp = np.einsum("ob,gb->og", wm * m, P); Spm = np.einsum("ob,gb->og", wm, P ** 2)
    c2m = (wm * m ** 2).sum(1)[:, None] - Smp ** 2 / Spm; bmod[ii] = G[np.argmin(c2m, 1)]
edge = (beta <= -4.99) | (beta >= 2.99)
T = Table({"id": C["id"], "z_best": z, "beta": beta, "beta_l68": blo, "beta_u68": bhi, "beta_err": (bhi - blo) / 2, "beta_model": bmod,
           "beta_chi2": chi, "beta_nband": det.sum(1) * valid, "beta_bands": ["+".join(BANDS[j][0] for j in np.where(det[i])[0]) if valid[i] else "" for i in range(N)]})
muv_l = np.asarray(L["M_UV"], float); lr = piv[None] / (1 + z[:, None])
cov = (((lr >= 1000) & (lr <= 2000)) & np.isfinite(F) & (F / E >= 3) & (z[:, None] > 0)).any(1)
T["M_UV_lazy"] = muv_l; T["M_UV"] = np.where(cov, muv_l, np.nan); T["muv_cov"] = cov.astype(np.uint8)
T["beta_poorfit"] = ((np.asarray(L["chi2"], float) > 50) & valid).astype(np.uint8)
T.write(OUT, overwrite=True)
print(f"M_UV kept {np.isfinite(T['M_UV']).sum()} of {np.isfinite(muv_l).sum()} finite; beta valid {valid.sum()}, of which poor fit {T['beta_poorfit'].sum()}")
print(f"\nvalid beta: {valid.sum()} of {N} ({100*valid.mean():.1f}%), at grid edge: {(edge & valid).sum()}")
H = Table.read(sys.argv[4] if len(sys.argv) > 4 else f"{R}/highz_robust_v2.fits"); hz = np.isin(np.asarray(C["id"]), np.asarray(H["id"]))
for lo, hi in [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 10), (10, 15)]:
    s = (z >= lo) & (z < hi); v = s & valid; g = v & (T["beta_err"] < 0.3)
    txt = f"z {lo:2d}-{hi:2d}: N {s.sum():6d}  beta valid {v.sum():6d} ({100*v.sum()/max(s.sum(),1):3.0f}%)  err<0.3 {g.sum():5d}"
    if g.sum() > 5: txt += f"  median beta {np.median(beta[g]):+.2f}  median(beta-beta_model) {np.median((beta-bmod)[g]):+.2f}"
    if v.sum(): txt += f"  typical bands {np.unique(np.asarray(T['beta_bands'])[v], return_counts=True)[0][np.argmax(np.unique(np.asarray(T['beta_bands'])[v], return_counts=True)[1])]}"
    print(txt)
v = hz & valid; print(f"\nhigh-z candidates ({hz.sum()}): beta valid {v.sum()}; beta_err median {np.nanmedian(T['beta_err'][v]):.2f}; beta median {np.nanmedian(beta[v]):+.2f}")
print(T[v]["id", "z_best", "beta", "beta_err", "beta_model", "beta_bands"][:12])
