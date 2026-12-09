"""Single-pixel artifact metric: fraction of the flux within r=0.3" (5.45 px at 0.055") that falls in the brightest 2x2 block
(one 0.11" native pixel = 2x2 mosaic pixels) around the peak. Measured on mosaic_v1 per band for sources with aperture S/N > 5.
Local background = median of the 13x13 cutout border. Output photoz_v1/sharpness.fits: id, frac2_<b>, peak_off_<b>."""
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
R = "/net/texel/data/users/rinaldi/roman_test"
C = Table.read(f"{R}/photoz_v1/abell_sex_all_v2.fits"); n = len(C)
g = lambda c: np.ma.filled(np.ma.asarray(C[c]).astype(float), np.nan)
ra, dec = g("ra"), g("dec"); out = Table({"id": np.asarray(C["id"])}); H = 6
yy, xx = np.mgrid[-H:H + 1, -H:H + 1]
for b in ("F062", "F106", "F146", "F158", "F213"):
    sn = g(f"fap_{b.lower()}") / g(f"eap_{b.lower()}"); fr = np.full(n, np.nan, np.float32); po = np.full(n, -1, np.int8)
    with fits.open(f"{R}/mosaic_v1/{b}_sci.fits", memmap=True) as h:
        d = h[0].data; ny, nx = d.shape; x, y = WCS(h[0].header).celestial.world_to_pixel_values(ra, dec)
        sel = np.where((sn > 5) & np.isfinite(x))[0]; sel = sel[np.argsort(y[sel])]
        for k, i in enumerate(sel):
            xi, yi = int(round(float(x[i]))), int(round(float(y[i])))
            if xi < H + 1 or yi < H + 1 or xi > nx - H - 2 or yi > ny - H - 2: continue
            a = np.asarray(d[yi - H:yi + H + 1, xi - H:xi + H + 1], np.float64)
            if not np.isfinite(a).all(): continue
            bord = np.r_[a[0], a[-1], a[1:-1, 0], a[1:-1, -1]]; a = a - np.median(bord)
            c = a[H - 2:H + 3, H - 2:H + 3]; py, px = np.unravel_index(np.argmax(c), c.shape); py += H - 2; px += H - 2
            blk = max(a[py + dy:py + dy + 2, px + dx:px + dx + 2].sum() for dy in (-1, 0) for dx in (-1, 0))
            tot = a[(xx**2 + yy**2) <= 5.45**2].sum()
            if tot > 0: fr[i] = blk / tot; po[i] = abs(py - H) + abs(px - H)
            if k % 50000 == 0: print(b, k, len(sel), flush=True)
    out[f"frac2_{b}"] = fr; out[f"peakoff_{b}"] = po; print(b, "done", int(np.isfinite(fr).sum()), flush=True)
out.write(f"{R}/photoz_v1/sharpness.fits", overwrite=True); print("SHARP DONE", flush=True)
