"""Per-sky-cell JSON catalog for the web viewer (click any source -> SED + P(z) drawn in the browser).
Input: photoz_v1/abell_sex_all_v2.fits (photometry, nJy, MW-corrected) + photoz_v1/lazy_all15v2_results.fits (SUMMARY: z, models; PZ).
Output: products_v1/cat/<ix>_<iy>.json, cell = floor(ra/0.02), floor(dec/0.02); products_v1/cat/meta.json (bands, pivots, z grid).
Row: [id, ra, dec, z_best, z_l68, z_u68, M_UV, chi2, z_lowz, chi2_lowz, r50, class_star, f[15], e[15], model[15], model_lowz[15], pz]
     pz = P(z) on z = 0..15 step 0.1, peak-normalised to 0-61, packed as one base64 character per point (151 chars)."""
import os, json, numpy as np
from astropy.io import fits
from astropy.table import Table
R = "/net/texel/data/users/rinaldi/roman_test"; O = f"{R}/products_v1/cat"; os.makedirs(O, exist_ok=True)
BANDS = [("g", "decam_g", 0.48), ("r", "decam_r", 0.64), ("f062", "f062", 0.620), ("euc_vis", "vis", 0.715), ("i", "decam_i", 0.78),
         ("z", "decam_z", 0.92), ("f106", "f106", 1.06), ("euc_y", "nisp_y", 1.081), ("euc_j", "nisp_j", 1.367), ("f146", "f146", 1.464),
         ("f158", "f158", 1.577), ("euc_h", "nisp_h", 1.773), ("f213", "f213", 2.115), ("w1", "wise_w1", 3.37), ("w2", "wise_w2", 4.62)]
LABEL = {"g": "g", "r": "r", "f062": "F062", "euc_vis": "VIS", "i": "i", "z": "z", "f106": "F106", "euc_y": "Y", "euc_j": "J", "f146": "F146",
         "f158": "F158", "euc_h": "H", "f213": "F213", "w1": "W1", "w2": "W2"}
C = Table.read(f"{R}/photoz_v1/abell_sex_all_v2.fits"); S = Table.read(f"{R}/photoz_v1/lazy_all15v2_results.fits", hdu="SUMMARY")
assert (np.asarray(C["id"]) == np.asarray(S["ID"])).all()
n = len(C); g = lambda t, c: np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan)
F = np.c_[[g(C, "f_" + b) for b, _, _ in BANDS]].T; E = np.c_[[g(C, "e_" + b) for b, _, _ in BANDS]].T
M = np.c_[[g(S, lb) for _, lb, _ in BANDS]].T; ML = np.c_[[g(S, lb + "_lowz") for _, lb, _ in BANDS]].T
# P(z): row 0 of the PZ table is the z grid; rebin onto 0..15 step 0.1 (sum of the fine grid inside each 0.1 bin)
B64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
zc = np.round(np.arange(0, 15.01, 0.1), 1); pzs = np.empty(n, object)
with fits.open(f"{R}/photoz_v1/lazy_all15v2_results.fits", memmap=True) as h:
    P = h["PZ"].data; zg = np.asarray(P["Pz"][0], float); ids = np.asarray(P["ID"][1:])
    assert (ids == np.asarray(C["id"])).all()
    edges = np.r_[zc - 0.05, zc[-1] + 0.05]; which = np.clip(np.digitize(zg, edges) - 1, 0, len(zc) - 1)
    for i0 in range(0, n, 20000):
        blk = np.asarray(P["Pz"][1 + i0:1 + min(i0 + 20000, n)], float); blk = np.nan_to_num(blk)
        reb = np.zeros((len(blk), len(zc))); np.add.at(reb.T, which, blk.T)
        pk = reb.max(1, keepdims=True); q = np.where(pk > 0, np.round(reb / np.where(pk > 0, pk, 1) * 61), 0).astype(int)
        for k, row in enumerate(q): pzs[i0 + k] = "".join(B64[v] for v in row)
        print("pz", i0 + len(blk), flush=True)
def num(x, fmt="%.3g"):
    return None if not np.isfinite(x) else float(fmt % x)
ra, dec = g(C, "ra"), g(C, "dec"); ix = np.floor(ra / 0.02).astype(int); iy = np.floor(dec / 0.02).astype(int)
cols = {c: g(S, c) for c in ("z_best", "z_l68", "z_u68", "M_UV", "chi2", "z_best_lowz", "chi2_lowz")}
r50, cs = g(C, "r50_det"), g(C, "class_star"); idv = np.asarray(C["id"]).astype(int)
cells = {}
for k in range(n):
    row = [int(idv[k]), round(float(ra[k]), 6), round(float(dec[k]), 6)] + [num(cols[c][k], "%.2f" if c != "chi2" and c != "chi2_lowz" else "%.1f") for c in cols] + \
          [num(r50[k], "%.2f"), num(cs[k], "%.2f"), [num(v) for v in F[k]], [num(v) for v in E[k]], [num(v) for v in M[k]], [num(v) for v in ML[k]], pzs[k]]
    cells.setdefault((ix[k], iy[k]), []).append(row)
tot = 0
for (a, b), rows in cells.items():
    s = json.dumps(rows, separators=(",", ":")); tot += len(s); open(f"{O}/{a}_{b}.json", "w").write(s)
json.dump({"cell": 0.02, "bands": [LABEL[b] for b, _, _ in BANDS], "pivot": [p for _, _, p in BANDS], "zgrid": [0, 15, 0.1], "pzmax": 61, "b64": B64,
           "cols": ["id", "ra", "dec", "z_best", "z_l68", "z_u68", "M_UV", "chi2", "z_lowz", "chi2_lowz", "r50", "class_star", "f", "e", "model", "model_lowz", "pz"]},
          open(f"{O}/meta.json", "w"))
print(f"cells {len(cells)}, sources {n}, total {tot/1e6:.0f} MB, max cell {max(len(v) for v in cells.values())} sources", flush=True)
