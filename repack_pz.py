"""Repack cat/*.json P(z): base64 string -> [i0, v0, v1, ...] ints 0-61, leading/trailing zeros trimmed (base64 tripped GitHub secret scanning)."""
import json, glob
O = "/net/texel/data/users/rinaldi/roman_test/products_v1/cat"
m = json.load(open(f"{O}/meta.json")); B = m["b64"]; tot = 0
for f in glob.glob(f"{O}/*_*.json"):
    rows = json.load(open(f))
    for r in rows:
        if isinstance(r[16], str):
            v = [B.index(c) for c in r[16]]; nz = [k for k, x in enumerate(v) if x]
            r[16] = [nz[0]] + v[nz[0]:nz[-1] + 1] if nz else [0]
    s = json.dumps(rows, separators=(",", ":")); tot += len(s); open(f, "w").write(s)
m["pz_format"] = "[i0, v...]: P on zgrid from index i0, 0..pzmax"; m.pop("b64", None); json.dump(m, open(f"{O}/meta.json", "w"))
print(f"repacked, total {tot/1e6:.0f} MB")
