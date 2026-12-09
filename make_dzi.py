"""Deep-zoom (DZI) tile pyramid from a big JPEG, for OpenSeadragon. 512-px tiles, 1-px overlap, JPEG q=88.
Usage: python make_dzi.py <image.jpg> <outdir> <name>
Env FMT=webp (default jpg) and Q=<quality>: WebP tiles are ~1/2-1/3 the size of JPEG at a similar look (Dec 9, to stay
under the 1 GB GitHub Pages limit). The .dzi records the format; gen_viewer.py reads it from there."""
import os, sys, math
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
src, outdir, name = sys.argv[1:4]
FMT = os.environ.get("FMT", "jpg")
T, OV, Q = 512, 1, int(os.environ.get("Q", 88 if FMT == "jpg" else 80))
KW = {"quality": Q, "method": 4} if FMT == "webp" else {"quality": Q}
im = Image.open(src); im.load(); W, H = im.size
maxl = math.ceil(math.log2(max(W, H)))
os.makedirs(f"{outdir}/{name}_files", exist_ok=True)
open(f"{outdir}/{name}.dzi", "w").write(f'<?xml version="1.0" encoding="UTF-8"?><Image xmlns="http://schemas.microsoft.com/deepzoom/2008" Format="{FMT}" Overlap="{OV}" TileSize="{T}"><Size Width="{W}" Height="{H}"/></Image>')
cur = im
for lvl in range(maxl, -1, -1):
    w, h = cur.size; d = f"{outdir}/{name}_files/{lvl}"; os.makedirs(d, exist_ok=True)
    for ty in range(math.ceil(h / T)):
        for tx in range(math.ceil(w / T)):
            x0 = max(tx * T - OV, 0); y0 = max(ty * T - OV, 0); x1 = min((tx + 1) * T + OV, w); y1 = min((ty + 1) * T + OV, h)
            cur.crop((x0, y0, x1, y1)).save(f"{d}/{tx}_{ty}.{FMT}", **KW)
    if lvl > 0:
        cur = cur.resize((max(1, math.ceil(w / 2)), max(1, math.ceil(h / 2))), Image.LANCZOS)
    print("level", lvl, cur.size, flush=True)
print("done", W, H)
