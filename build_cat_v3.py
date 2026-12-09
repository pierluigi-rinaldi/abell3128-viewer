"""v3 per-sky-cell JSON catalog for the viewer (Dec 9), final row format in one pass (v1 needed build_cat_tiles + repack_pz +
build_tmpl + add_pixart). Inputs (v3/photoz/): abell_sex_all_v2.fits (412,044 rows, flags), lazy_all15v2_results.fits (SUMMARY, PZ;
templates identical to v1 -> products_v1/tmpl reused), uv_props_v3.fits (beta, cleaned M_UV; roman_test/uv_props.py).
Output: products_v3/cat/<ix>_<iy>.json (cell = floor(ra/0.02), floor(dec/0.02)) + meta.json.
Row: [0 id, 1 ra, 2 dec, 3 z_best, 4 z_l68, 5 z_u68, 6 M_UV (NaN without rest-UV data), 7 chi2, 8 z_lowz, 9 chi2_lowz, 10 r50, 11 class_star,
      12 f[15], 13 e[15], 14 model[15], 15 model_lowz[15], 16 pz [i0, v...] (0..61 on z = 0..15 step 0.1, zeros trimmed),
      17 coeffs (sparse [i, c, ...]), 18 coeffs_lowz, 19 flag_artifact (0/1), 20 null (single-pixel sharpness not re-tuned at 0.11"),
      21 beta, 22 beta_err, 23 beta bands (short labels), 24 beta_poorfit (0/1), 25 flag bits (1 = Roman only / not in Euclid H, 2 = single-band spike)]"""
import os, json, numpy as np
from astropy.io import fits
from astropy.table import Table
R = "/net/texel/data/users/rinaldi/roman_test"; V = f"{R}/v3/photoz"; O = f"{R}/products_v3/cat"; os.makedirs(O, exist_ok=True)
BANDS = [("g", "decam_g", 0.48), ("r", "decam_r", 0.64), ("f062", "f062", 0.620), ("euc_vis", "vis", 0.715), ("i", "decam_i", 0.78),
         ("z", "decam_z", 0.92), ("f106", "f106", 1.06), ("euc_y", "nisp_y", 1.081), ("euc_j", "nisp_j", 1.367), ("f146", "f146", 1.464),
         ("f158", "f158", 1.577), ("euc_h", "nisp_h", 1.773), ("f213", "f213", 2.115), ("w1", "wise_w1", 3.37), ("w2", "wise_w2", 4.62)]
LABEL = {"g": "g", "r": "r", "f062": "F062", "euc_vis": "VIS", "i": "i", "z": "z", "f106": "F106", "euc_y": "Y", "euc_j": "J", "f146": "F146",
         "f158": "F158", "euc_h": "H", "f213": "F213", "w1": "W1", "w2": "W2"}
SHORT = {"decam_g": "g", "decam_r": "r", "decam_i": "i", "decam_z": "z", "f062": "F062", "vis": "VIS", "f106": "F106", "nisp_y": "Y",
         "nisp_j": "J", "f146": "F146", "f158": "F158", "nisp_h": "H", "f213": "F213"}
C = Table.read(f"{V}/abell_sex_all_v2.fits"); S = Table.read(f"{V}/lazy_all15v2_results.fits", hdu="SUMMARY"); U = Table.read(f"{V}/uv_props_v3.fits")
idv = np.asarray(C["id"]).astype(int); assert (idv == np.asarray(S["ID"])).all() and (idv == np.asarray(U["id"])).all()
n = len(C); g = lambda t, c: np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan)
F = np.c_[[g(C, "f_" + b) for b, _, _ in BANDS]].T; E = np.c_[[g(C, "e_" + b) for b, _, _ in BANDS]].T
M = np.c_[[g(S, lb) for _, lb, _ in BANDS]].T; ML = np.c_[[g(S, lb + "_lowz") for _, lb, _ in BANDS]].T
CO = np.asarray(S["coeffs"], float); COL = np.asarray(S["coeffs_lowz"], float)
zc = np.round(np.arange(0, 15.01, 0.1), 1); pzs = np.empty(n, object)
with fits.open(f"{V}/lazy_all15v2_results.fits", memmap=True) as h:
    P = h["PZ"].data; zg = np.asarray(P["Pz"][0], float); assert (np.asarray(P["ID"][1:]) == idv).all()
    edges = np.r_[zc - 0.05, zc[-1] + 0.05]; which = np.clip(np.digitize(zg, edges) - 1, 0, len(zc) - 1)
    for i0 in range(0, n, 20000):
        blk = np.nan_to_num(np.asarray(P["Pz"][1 + i0:1 + min(i0 + 20000, n)], float))
        reb = np.zeros((len(blk), len(zc))); np.add.at(reb.T, which, blk.T)
        pk = reb.max(1, keepdims=True); q = np.where(pk > 0, np.round(reb / np.where(pk > 0, pk, 1) * 61), 0).astype(int)
        for k, row in enumerate(q):
            nz = np.nonzero(row)[0]; pzs[i0 + k] = [int(nz[0])] + row[nz[0]:nz[-1] + 1].tolist() if len(nz) else [0]
num = lambda x, fmt="%.3g": None if not np.isfinite(x) else float(fmt % x)
def sp(c): o = []; [o.extend([int(j), float(f"{c[j]:.4g}")]) for j in np.nonzero(c > 0)[0]]; return o
ra, dec = g(C, "ra"), g(C, "dec"); ix = np.floor(ra / 0.02).astype(int); iy = np.floor(dec / 0.02).astype(int)
cols = {c: g(S, c) for c in ("z_best", "z_l68", "z_u68", "chi2", "z_best_lowz", "chi2_lowz")}
muv = np.asarray(U["M_UV"], float); r50, cs = g(C, "r50_det"), g(C, "class_star")
beta = np.asarray(U["beta"], float); berr = np.asarray(U["beta_err"], float)
edge = (beta <= -4.99) | (beta >= 2.99); beta[edge] = np.nan; berr[edge] = np.nan       # pegged at the fit range: unconstrained
bb = np.char.decode(np.asarray(U["beta_bands"]).astype(bytes)) if np.asarray(U["beta_bands"]).dtype.kind == "S" else np.asarray(U["beta_bands"]).astype(str); bpf = np.asarray(U["beta_poorfit"]).astype(int)
fa = np.asarray(C["flag_artifact"]).astype(int); fbits = np.asarray(C["flag_roman_only"]).astype(int) + 2 * np.asarray(C["flag_spike"]).astype(int)
cells = {}
for k in range(n):
    bl = "+".join(SHORT[x] for x in str(bb[k]).split("+") if x) if np.isfinite(beta[k]) else ""
    row = [int(idv[k]), round(float(ra[k]), 6), round(float(dec[k]), 6), num(cols["z_best"][k], "%.2f"), num(cols["z_l68"][k], "%.2f"),
           num(cols["z_u68"][k], "%.2f"), num(muv[k], "%.2f"), num(cols["chi2"][k], "%.1f"), num(cols["z_best_lowz"][k], "%.2f"),
           num(cols["chi2_lowz"][k], "%.1f"), num(r50[k], "%.2f"), num(cs[k], "%.2f"), [num(v) for v in F[k]], [num(v) for v in E[k]],
           [num(v) for v in M[k]], [num(v) for v in ML[k]], pzs[k], sp(CO[k]), sp(COL[k]), int(fa[k]), None,
           num(beta[k], "%.2f"), num(berr[k], "%.2f"), bl, int(bpf[k]) if np.isfinite(beta[k]) else 0, int(fbits[k])]
    cells.setdefault((ix[k], iy[k]), []).append(row)
tot = 0
for (a, b), rows in cells.items():
    s = json.dumps(rows, separators=(",", ":")); tot += len(s); open(f"{O}/{a}_{b}.json", "w").write(s)
json.dump({"cell": 0.02, "bands": [LABEL[b] for b, _, _ in BANDS], "pivot": [p for _, _, p in BANDS], "zgrid": [0, 15, 0.1], "pzmax": 61,
           "pz_format": "[i0, v...]: P on zgrid from index i0, 0..pzmax", "version": "v3",
           "cols": ["id", "ra", "dec", "z_best", "z_l68", "z_u68", "M_UV", "chi2", "z_lowz", "chi2_lowz", "r50", "class_star", "f", "e", "model",
                    "model_lowz", "pz", "coeffs", "coeffs_lowz", "flag_artifact", "sharp_ratio", "beta", "beta_err", "beta_bands", "beta_poorfit", "flag_bits"]},
          open(f"{O}/meta.json", "w"))
print(f"cells {len(cells)}, sources {n}, total {tot/1e6:.0f} MB, flagged {fa.sum()}, beta {np.isfinite(beta).sum()} (edge->NaN {edge.sum()}), M_UV {np.isfinite(muv).sum()}", flush=True)
