"""Add the single-pixel artifact flag to cat/*.json rows: r[19] = 1 if flagged (else 0), r[20] = worst frac2/threshold."""
import json, glob, numpy as np
from astropy.table import Table
R = "/net/texel/data/users/rinaldi/roman_test"; S = Table.read(f"{R}/photoz_v1/sharpness.fits")
fl = dict(zip(np.asarray(S["id"]).astype(int), np.asarray(S["pixart"]))); sr = dict(zip(np.asarray(S["id"]).astype(int), np.asarray(S["sharp_ratio"], float)))
n = 0
for fn in glob.glob(f"{R}/products_v1/cat/*_*.json"):
    rows = json.load(open(fn))
    for r in rows: r[19:] = [int(fl[r[0]]), round(sr[r[0]], 2)]; n += r[19]
    open(fn, "w").write(json.dumps(rows, separators=(",", ":")))
m = json.load(open(f"{R}/products_v1/cat/meta.json")); m["cols"] = m["cols"][:17] + ["coeffs", "coeffs_lowz", "pixart", "sharp_ratio"]; m["pixart_thresh"] = S.meta.get("THRESH", "")
json.dump(m, open(f"{R}/products_v1/cat/meta.json", "w")); print("flagged in cells:", n)
