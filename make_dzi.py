"""Deep-zoom (DZI) tile pyramid from a big JPEG, for OpenSeadragon. 512-px tiles, 1-px overlap, JPEG q=88.
Usage: python make_dzi.py <image.jpg> <outdir> <name>"""
import os, sys, math
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
src, outdir, name = sys.argv[1:4]
T, OV, Q = 512, 1, 88
im = Image.open(src); im.load(); W, H = im.size
maxl = math.ceil(math.log2(max(W, H)))
os.makedirs(f"{outdir}/{name}_files", exist_ok=True)
open(f"{outdir}/{name}.dzi", "w").write(f'<?xml version="1.0" encoding="UTF-8"?><Image xmlns="http://schemas.microsoft.com/deepzoom/2008" Format="jpg" Overlap="{OV}" TileSize="{T}"><Size Width="{W}" Height="{H}"/></Image>')
cur = im
for lvl in range(maxl, -1, -1):
    w, h = cur.size; d = f"{outdir}/{name}_files/{lvl}"; os.makedirs(d, exist_ok=True)
    for ty in range(math.ceil(h / T)):
        for tx in range(math.ceil(w / T)):
            x0 = max(tx * T - OV, 0); y0 = max(ty * T - OV, 0); x1 = min((tx + 1) * T + OV, w); y1 = min((ty + 1) * T + OV, h)
            cur.crop((x0, y0, x1, y1)).save(f"{d}/{tx}_{ty}.jpg", quality=Q)
    if lvl > 0:
        cur = cur.resize((max(1, math.ceil(w / 2)), max(1, math.ceil(h / 2))), Image.LANCZOS)
    print("level", lvl, cur.size, flush=True)
print("done", W, H)
