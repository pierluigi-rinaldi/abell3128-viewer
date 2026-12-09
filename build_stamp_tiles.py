"""Per-band 8-bit WebP tiles on the common 0.11" grid (euclid_overlap/bkgsub/<B>_sci.fits) for in-browser stamps.
Only tiles inside the Roman F146|F158 footprint (where the catalog is). NISP Y/J/H binned 2x2 (0.22"; PSF ~0.5").
Tile T x T px (in the band's own pixels), row 0 = top of the sky image (FITS flipped). Stretch in units of the sky NMAD s:
u = asinh((v/s + 2)/4) / asinh(62/4): -2s -> 0, ~+60s -> 255; NaN -> 0.
Usage: [SRC=bkgsub_v3] [PROD=products_v3] build_stamp_tiles.py BAND [quality]   Output: <PROD>/stamps/<band>/<tx>_<ty>.webp + <band>.json
BAND=BLUE reads euclid_overlap/stack/BLUE_snr.fits (<=J stack as S/N = sum(w f)/sqrt(sum w), uniform noise; unbinned)."""
import sys, os, json, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image
R = "/net/texel/data/users/rinaldi/roman_test"; B = sys.argv[1]; Q = int(sys.argv[2]) if len(sys.argv) > 2 else 40; T = 512
BIN = 2 if B.startswith("NIR") else 1
SRC = os.environ.get("SRC", "bkgsub"); PROD = os.environ.get("PROD", "products_v1")
O = f"{R}/{PROD}/stamps/{B}"; os.makedirs(O, exist_ok=True)
h = fits.open(f"{R}/euclid_overlap/stack/BLUE_snr.fits" if B == "BLUE" else f"{R}/euclid_overlap/{SRC}/{B}_sci.fits", memmap=True); d = h[0].data; NY, NX = d.shape
# footprint mask per 512-px full-res tile (flipped rows, row 0 = top), from F146|F158 sampled every 16 px
foot = np.zeros((-(-NY // 512), -(-NX // 512)), bool)
for fb in ("F146", "F158"):
    s = np.asarray(fits.open(f"{R}/euclid_overlap/{SRC}/{fb}_sci.fits", memmap=True)[0].data[::-1][::16, ::16])
    g = np.isfinite(s) & (s != 0); k = 32; gg = np.zeros((foot.shape[0] * k, foot.shape[1] * k), bool); gg[:g.shape[0], :g.shape[1]] = g
    foot |= gg.reshape(foot.shape[0], k, foot.shape[1], k).any(axis=(1, 3))
rng = np.random.default_rng(1); ys = rng.integers(0, NY, 400); samp = np.concatenate([d[y, ::7] for y in ys]); samp = samp[np.isfinite(samp) & (samp != 0)]
s = 1.4826 * np.median(np.abs(samp - np.median(samp))) / BIN      # noise of a 2x2 mean ~ s/2 for uncorrelated pixels
A = np.arcsinh(62 / 4); ny, nx = NY // BIN, NX // BIN; FT = T * BIN // 512   # full-res footprint tiles per stamp tile
nt = tot = 0
for ty in range(-(-ny // T)):
    if not foot[ty * FT:(ty + 1) * FT].any(): continue
    y1 = NY - ty * T * BIN; y0 = max(0, y1 - T * BIN)
    strip = np.asarray(d[y0:y1], np.float32)[::-1]
    if BIN > 1:
        m = (np.isfinite(strip) & (strip != 0)).astype(np.float32); v = np.where(m > 0, strip, 0)
        hh, ww = strip.shape[0] // BIN, strip.shape[1] // BIN
        sv = v[:hh * BIN, :ww * BIN].reshape(hh, BIN, ww, BIN).sum((1, 3)); sm = m[:hh * BIN, :ww * BIN].reshape(hh, BIN, ww, BIN).sum((1, 3))
        strip = np.where(sm > 0, sv / np.maximum(sm, 1), np.nan)
    for tx in range(-(-nx // T)):
        if not foot[ty * FT:(ty + 1) * FT, tx * FT:(tx + 1) * FT].any(): continue
        a = strip[:, tx * T:(tx + 1) * T]; good = np.isfinite(a) & (a != 0)
        if not good.any(): continue
        u = np.clip(np.arcsinh((np.where(good, a, -2 * s) / s + 2) / 4) / A, 0, 1)
        im = np.zeros((T, T), np.uint8); im[:a.shape[0], :a.shape[1]] = np.round(u * 255).astype(np.uint8)
        fn = f"{O}/{tx}_{ty}.webp"; Image.fromarray(im, "L").save(fn, "WEBP", quality=Q, method=6); nt += 1; tot += os.path.getsize(fn)
    print(f"row {ty} tiles {nt} {tot/1e6:.0f} MB", flush=True)
w = WCS(h[0].header).celestial
json.dump({"band": B, "tile": T, "nx": nx, "ny": ny, "sigma": float(s), "quality": Q, "bin": BIN,
           "wcs": {"crval": list(map(float, w.wcs.crval)), "cd": w.pixel_scale_matrix.tolist(), "crpix": list(map(float, w.wcs.crpix)), "bin": BIN, "ny": ny}},
          open(f"{R}/{PROD}/stamps/{B}.json", "w"))
print(f"{B} DONE tiles {nt} size {tot/1e6:.0f} MB sigma {s:.5f}", flush=True)
