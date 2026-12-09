import json, glob, os, sys
from astropy.wcs import WCS
import os; R = "/net/texel/data/users/rinaldi/roman_test/" + os.environ.get("PROD", "products_v1") + "/stamps"
idx = {os.path.basename(f)[:-5]: json.load(open(f)) for f in sorted(glob.glob(f"{R}/*.json")) if not f.endswith("index.json")}
json.dump(idx, open(f"{R}/index.json", "w")); print("bands", list(idx))
ra, dec = 52.436052, -52.8196   # list the tiles around a test source
for b, m in idx.items():
    w = m["wcs"]; hdr = {"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN", "CRVAL1": w["crval"][0], "CRVAL2": w["crval"][1], "CRPIX1": w["crpix"][0], "CRPIX2": w["crpix"][1],
           "CD1_1": w["cd"][0][0], "CD1_2": w["cd"][0][1], "CD2_1": w["cd"][1][0], "CD2_2": w["cd"][1][1]}
    X, Y = WCS(hdr).all_world2pix(ra, dec, 1); bn = m["bin"]; x = (X - 1 - (bn - 1) / 2) / bn; y = m["ny"] - 1 - (Y - 1 - (bn - 1) / 2) / bn
    for tx in range(int((x - 60) // 512), int((x + 60) // 512) + 1):
        for ty in range(int((y - 60) // 512), int((y + 60) // 512) + 1): print(f"{b}/{tx}_{ty}.webp")
