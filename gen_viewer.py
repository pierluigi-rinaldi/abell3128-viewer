"""Write viewer/index.html: OpenSeadragon deep-zoom of the Abell 3128 Roman RGB layers, RA/Dec readout,
toggleable markers (F062 dropouts from photoz/f062_dropout_check.fits [true_drop], LRD candidates from
photoz/lrd_candidates_tight.fits). Tile sources are inline so the page works from file://.
Login gate: SHA-256 of "nickname:password" read from viewer_auth.sha256 (kept on texel, not in git).
URL hash #ra=&dec=&zoom=&layer= (zoom = screen px per arcsec) is kept in sync and the view is kept across layer switches."""
import glob, json, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
R = "/net/texel/data/users/rinaldi/roman_test"; D = f"{R}/coadds"
def offs(f):
    h = fits.getheader(f, 1); return int(round(-h["CRPIX1"] + 0.5)), int(round(-h["CRPIX2"] + 0.5)), h
ref = offs(sorted(glob.glob(f"{D}/F158/*_coadd.fits"))[0])
def layer_wcs(files, binf):
    OO = [offs(f)[:2] for f in files]; X0 = min(o[0] for o in OO); Y0 = min(o[1] for o in OO)
    NY = (max(o[1] for o in OO) - Y0 + 5000) // binf
    x, y, h = ref; w = WCS(h).celestial
    crpix1 = h["CRPIX1"] + x - X0; crpix2 = h["CRPIX2"] + y - Y0          # FITS 1-based, full res, y up
    cd = w.pixel_scale_matrix
    return dict(crval=list(map(float, w.wcs.crval)), cd=cd.tolist(), crpix=[float(crpix1), float(crpix2)], bin=binf, ny=int(NY))
press = layer_wcs(sorted(glob.glob(f"{D}/F158/*_coadd.fits")) + sorted(glob.glob(f"{D}/F146/*_coadd.fits")) + sorted(glob.glob(f"{D}/F213/*_coadd.fits")), 2)
drop = layer_wcs(sorted(glob.glob(f"{D}/F062/*_coadd.fits")), 1)
def dzi(name):
    import re; t = open(f"{R}/viewer/{name}.dzi").read()
    W = int(re.search(r'Width="(\d+)"', t).group(1)); H = int(re.search(r'Height="(\d+)"', t).group(1))
    return {"Image": {"xmlns": "http://schemas.microsoft.com/deepzoom/2008", "Url": f"{name}_files/", "Format": re.search(r'Format="(\w+)"', t).group(1), "Overlap": "1", "TileSize": "512", "Size": {"Width": str(W), "Height": str(H)}}}
PUBLISH = ["roman_bs", "euclid", "euclid_roman"]   # new Euclid x Roman layers (WebP); old "press" layer left out to stay under the 1 GB Pages limit (Dec 9)
SHOW_MARKERS = False           # F062 dropout / LRD markers off for now (user Dec 8)
import os
layers = []
def grid_wcs():   # common Euclid x Roman grid (euclid_overlap/raw/grid_header.fits): Roman tangent plane, 0.055" native binned 2x2
    h = fits.getheader(f"{R}/euclid_overlap/raw/F158_idx.fits"); w = WCS(h).celestial
    return dict(crval=list(map(float, w.wcs.crval)), cd=(w.pixel_scale_matrix / 2).tolist(), crpix=[0.5 - h["GX0NAT"], 0.5 - h["GY0NAT"]], bin=2, ny=int(h["NAXIS2"]))
GRID_LAYERS = [("roman_bs", "Roman B=F146 G=F158 R=F213, masked bkg-sub (0.11\"/px)"),
               ("euclid", "Euclid B=VIS G=Y+J R=H, masked bkg-sub (0.11\"/px)"),
               ("euclid_roman", "Euclid+Roman B=VIS G=F158 R=F213, masked bkg-sub (0.11\"/px)")]
gw = grid_wcs() if os.path.exists(f"{R}/euclid_overlap/raw/F158_idx.fits") else None
for name, wc, lab in [(n, gw, l) for n, l in GRID_LAYERS] + [("press", press, "Roman full field, first version (per-skycell sky) B=F146 G=F158 R=F213 (0.11\"/px)"), ("dropout", drop, "Dropout palette: B=F062 G=F106 R=F158+F213 (0.055\"/px)")]:
    if name in PUBLISH and os.path.exists(f"{R}/viewer/{name}.dzi"):
        layers.append({"name": name, "label": lab, "src": dzi(name), "wcs": wc})
mk = {}
if SHOW_MARKERS:
  d = Table.read(f"{R}/photoz/f062_dropout_check.fits"); d = d[d["true_drop"]]
  mk["F062 dropouts (341)"] = [[float(r), float(s), f"id {i}  F062-F106>{l:.1f}"] for r, s, i, l in zip(d["ra"], d["dec"], d["id"], d["lim62_106"])]
  try:
    l = Table.read(f"{R}/photoz/lrd_candidates_tight.fits"); mk[f"LRD candidates ({len(l)})"] = [[float(r), float(s), f"id {i} z={z:.2f}"] for r, s, i, z in zip(l["ra"], l["dec"], l["id"], l["z_best"])]
  except Exception as e:
    print("no LRD table", e)
# clickable high-z candidates with inspection pages (products_v1/pages, made by make_pages_v1.sh); on by default
mk_on = []
try:
  hz = Table.read(f"{R}/photoz_v1/highz_robust_v2.fits"); key = f"high-z candidates ({len(hz)})"
  mk[key] = [[float(r["ra"]), float(r["dec"]), f"id {int(r['id'])}  z={float(r['z_best']):.2f}", f"pages/id{int(r['id'])}.png",
              f"z68 {float(r['z_l68']):.2f}–{float(r['z_u68']):.2f} · F158 {float(r['m158']):.2f} · M_UV {float(r['M_UV']):.1f} · Δχ² {float(r['delta_chi2']):.1f}"
              + (" · compact" if r["compact"] else "") + (" · BD-like" if r["bd_flag"] else "")]
             for r in hz if os.path.exists(f"{R}/products_v1/pages/id{int(r['id'])}.png")]
  mk_on.append(key)
except Exception as e:
  print("no high-z candidate pages", e)
html = open(f"{R}/viewer_template.html").read().replace("__LAYERS__", json.dumps(layers)).replace("__MARKERS__", json.dumps(mk)).replace("__MARKERS_ON__", json.dumps(mk_on)).replace("__AUTH__", open(f"{R}/viewer_auth.sha256").read().strip())
open(f"{R}/viewer/index.html", "w").write(html); print("layers", [x["name"] for x in layers], "markers", {k: len(v) for k, v in mk.items()})
