"""Inspection pages v2 (rebuilt catalog): two rows of 5"x5" stamps in wavelength order from the homogeneous mosaics
(Roman mosaic/<band>_sci.fits, native PSF; Euclid DR1 MER BGSUB mosaics), a blue S/N stack (VIS+F062+F106),
SED (observed totals, best-fit + forced low-z Lazy models, model band fluxes) and P(z).
Usage: python obj_pages_v2.py <lazy_results.fits> <catalog.fits (id,ra,dec,...)> <outdir> [tag]"""
import sys, os, glob, numpy as np, matplotlib, matplotlib.ticker; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.stats import sigma_clipped_stats
from astropy.visualization import ZScaleInterval
plt.rcParams.update({"text.usetex": False, "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
  "font.size": 21, "font.weight": "bold", "axes.linewidth": 4.0, "axes.labelweight": "bold", "axes.titleweight": "bold",
  "xtick.labelsize": 20, "ytick.labelsize": 20, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
  "xtick.major.size": 12, "xtick.major.width": 3.5, "ytick.major.size": 12, "ytick.major.width": 3.5,
  "xtick.minor.size": 7, "xtick.minor.width": 2.5, "ytick.minor.size": 7, "ytick.minor.width": 2.5,
  "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white"})
res, incat, outdir = sys.argv[1], sys.argv[2], sys.argv[3]; tag = sys.argv[4] if len(sys.argv) > 4 else ""
os.makedirs(outdir, exist_ok=True)
S = fits.getdata(res, "SUMMARY"); T = fits.getdata(res, "TEMPL"); P = fits.getdata(res, "PZ"); C = Table.read(incat)
names = [n for n in T.dtype.names if n != "z"]; wave0 = T[names[0]][0]; zt = T["z"]; zgrid = P["Pz"][0]
PIV = {"g": ("decam_g", 0.48), "r": ("decam_r", 0.64), "euc_vis": ("vis", 0.715), "i": ("decam_i", 0.78), "z": ("decam_z", 0.92),
       "f062": ("f062", 0.620), "f106": ("f106", 1.06), "euc_y": ("nisp_y", 1.081), "euc_j": ("nisp_j", 1.367), "f146": ("f146", 1.464),
       "f158": ("f158", 1.577), "euc_h": ("nisp_h", 1.773), "f213": ("f213", 2.115), "w1": ("wise_w1", 3.37), "w2": ("wise_w2", 4.62)}
EUCB = {"euc_vis": "VIS", "f062": None, "f106": None, "euc_y": "NISP_Y", "euc_j": "NISP_J", "f146": None, "f158": None, "euc_h": "NISP_H", "f213": None}
abmag = lambda f: -2.5 * np.log10(f) + 31.4
SZ = 2.5; n = len(C); ra, dec = np.asarray(C["ra"], float), np.asarray(C["dec"], float)
st = {}
def cut(data, w, k, pix):
    x, y = w.world_to_pixel_values(ra[k], dec[k]); H = int(round(SZ / pix)); xi, yi = int(round(float(x))), int(round(float(y)))
    if xi - H < 0 or yi - H < 0 or xi + H + 1 > data.shape[1] or yi + H + 1 > data.shape[0]: return None
    a = np.array(data[yi - H:yi + H + 1, xi - H:xi + H + 1], float)
    return None if (~np.isfinite(a) | (a == 0)).mean() > 0.3 else a
MOS = os.environ.get("MOSAIC_DIR", "mosaic")
for b in ["F062", "F106", "F146", "F158", "F213"]:
    with fits.open(f"{MOS}/{b}_sci.fits", memmap=True) as h:
        hdu = h[0] if h[0].data is not None else h[1]; w = WCS(hdu.header)
        for k in range(n): st[(b.lower(), k)] = cut(hdu.data, w, k, 0.055)
EUC = "/net/texel/data/users/rinaldi/Euclid/abell3128/tiles"
for key, eb in [("euc_vis", "VIS"), ("euc_y", "NIR-Y"), ("euc_j", "NIR-J"), ("euc_h", "NIR-H")]:
    for f in sorted(glob.glob(f"{EUC}/*/EUC_MER_BGSUB-MOSAIC-{eb}_TILE*.fits")):
        with fits.open(f, memmap=True) as h:
            hdu = h[0] if h[0].data is not None else h[1]; w = WCS(hdu.header)
            for k in range(n):
                if st.get((key, k)) is None: st[(key, k)] = cut(hdu.data, w, k, 0.1)
def snr(a):
    if a is None: return None
    _, med, sd = sigma_clipped_stats(a[np.isfinite(a)]); return np.nan_to_num((a - med) / sd)
def rebin_to(a, shape):  # nearest resample for the S/N stack (Euclid 0.1" -> Roman 0.055")
    yy = (np.arange(shape[0]) * a.shape[0] / shape[0]).astype(int); xx = (np.arange(shape[1]) * a.shape[1] / shape[1]).astype(int); return a[np.ix_(yy, xx)]
for k in range(n):
    c = C[k]; oid = int(c["id"]); i = np.where(S["ID"] == oid)[0][0]
    fig = plt.figure(figsize=(18, 17.5))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.45, 2.3], hspace=0.12)
    gt = gs[0].subgridspec(2, 5, wspace=0.03, hspace=0.18); gb = gs[1].subgridspec(1, 2, width_ratios=[2.1, 1], wspace=0.28)
    parts = [snr(st[(b, k)]) for b in ("euc_vis", "f062", "f106")]; ref = next((p for p in parts if p is not None and p.shape[0] > 60), None)
    stack = None
    if ref is not None:
        good = [p if p.shape == ref.shape else rebin_to(p, ref.shape) for p in parts if p is not None]
        stack = np.sum(good, axis=0) / np.sqrt(len(good))
    panels = [("VIS", st[("euc_vis", k)]), ("F062", st[("f062", k)]), ("F106", st[("f106", k)]), ("Y", st[("euc_y", k)]), ("VIS+F062+F106", stack),
              ("J", st[("euc_j", k)]), ("F146", st[("f146", k)]), ("F158", st[("f158", k)]), ("H", st[("euc_h", k)]), ("F213", st[("f213", k)])]
    for j, (lab, img) in enumerate(panels):
        ax = fig.add_subplot(gt[j // 5, j % 5]); ax.set_xticks([]); ax.set_yticks([])
        col = "tab:blue" if "+" in lab else ("tab:purple" if lab in ("VIS", "Y", "J", "H") else "k")
        ax.set_title(lab, fontsize=19, color=col)
        for sp in ax.spines.values(): sp.set_linewidth(2.5)
        if img is None: ax.set_facecolor("0.85"); ax.text(0.5, 0.5, "no data", transform=ax.transAxes, ha="center", va="center", fontsize=15, color="0.4"); continue
        im = np.where(np.isfinite(img), img, np.nanmedian(img)); vmin, vmax = ZScaleInterval().get_limits(im)
        ax.imshow(im, origin="lower", cmap="gray_r", vmin=vmin, vmax=vmax, interpolation="nearest")
        Hh = (im.shape[0] - 1) / 2; g = 0.1 * im.shape[0]
        for dx, dy in [(1, 0), (0, 1), (-1, 0), (0, -1)]: ax.plot([Hh + dx * g, Hh + dx * 2 * g], [Hh + dy * g, Hh + dy * 2 * g], color="tab:red", lw=2.5)
        if j == 1:
            p = 0.055; ax.plot([4, 4 + 1 / p], [im.shape[0] - 6] * 2, color="tab:blue", lw=4); ax.text(4 + 0.5 / p, im.shape[0] - 9, '1"', color="tab:blue", ha="center", va="top", fontsize=15)
    # SED
    ax = fig.add_subplot(gb[0])
    bb = [b for b in PIV if f"f_{b}" in C.colnames and np.isfinite(c[f"f_{b}"]) and np.isfinite(c[f"e_{b}"]) and c[f"e_{b}"] > 0]
    lp = np.array([PIV[b][1] for b in bb]); f = np.array([c[f"f_{b}"] for b in bb], float); e = np.array([c[f"e_{b}"] for b in bb], float)
    for zz, co, key, lab, sfx in [(S["z_best"][i], "0.35", "coeffs", f"best z={S['z_best'][i]:.2f}  χ²={S['chi2'][i]:.1f}", ""),
                                  (S["z_best_lowz"][i], "tab:orange", "coeffs_lowz", f"low-z z={S['z_best_lowz'][i]:.2f}  χ²={S['chi2_lowz'][i]:.1f}", "_lowz")]:
        if not np.isfinite(zz) or zz < 0: continue
        it = np.argmin(np.abs(zt - zz)); sed = np.dot(np.array([T[nm][it] for nm in names]).T, S[key][i]); lam = wave0 * (1 + zz) / 1e4
        ok = (lam > 0.35) & (lam < 5.5) & (sed > 0); ax.plot(lam[ok], abmag(sed[ok]), color=co, lw=2.5 if co == "0.35" else 2, alpha=0.9, label=lab, zorder=2)
        mf = np.array([S[PIV[b][0] + sfx][i] for b in bb], float); okm = mf > 0
        ax.plot(lp[okm], abmag(mf[okm]), "s", ms=13, mfc="none", mec=co, mew=2.5, zorder=4)
    det = f > 3 * e; isE = np.array([b.startswith("euc") for b in bb])   # S/N>=3 points, else 3-sigma upper limits (display only)
    for msk, mk, cl, lab in [(~isE, "o", "tab:red", "observed"), (isE, "D", "tab:purple", "Euclid")]:
        m1 = det & msk; m2 = ~det & msk
        if m1.any(): ax.errorbar(lp[m1], abmag(f[m1]), yerr=1.0857 * e[m1] / f[m1], fmt=mk, ms=14 if mk == "o" else 12, color=cl, mec="k", mew=2, elinewidth=3.5, capsize=0, zorder=5, label=lab)
        if m2.any(): ax.errorbar(lp[m2], abmag(3 * e[m2]), yerr=0.25, uplims=True, fmt="v", ms=13, color=cl, mec="k", elinewidth=3, zorder=5)
    ax.set_xscale("log"); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    xt = [0.5, 1, 2, 4] if lp.max() > 3 else [0.5, 1, 2]; ax.set_xticks(xt); ax.set_xticklabels([str(x) for x in xt]); ax.set_xlim(0.4, 5.5 if lp.max() > 3 else 2.6)
    yv = np.r_[abmag(f[det]), abmag(3 * e[~det])]; yv = yv[np.isfinite(yv)]
    ax.set_ylim(min(np.nanmax(abmag(f[det])) + 2.0, np.nanmax(yv) + 0.6), np.nanmin(yv) - 1.3)
    ax.set_xlabel("observed wavelength [µm]", fontsize=24); ax.set_ylabel("AB mag", fontsize=24); ax.legend(fontsize=15, loc="lower right", frameon=False)
    # P(z)
    ax = fig.add_subplot(gb[1]); pz = P["Pz"][np.where(P["ID"] == oid)[0][0]]; pz = pz / np.nanmax(pz)
    ax.fill_between(zgrid, pz, color="tab:blue", alpha=0.35); ax.plot(zgrid, pz, color="tab:blue", lw=3); ax.axvline(S["z_best"][i], color="k", ls="--", lw=2.5)
    ax.set_xlim(0, 15); ax.set_ylim(0, 1.08); ax.set_xlabel("z", fontsize=24); ax.set_ylabel("P(z)", fontsize=24)
    txt = f"68%: {S['z_l68'][i]:.2f}–{S['z_u68'][i]:.2f}\nP(z>6)={S['Pz_gt6'][i]:.2f}\nΔχ²(low-z)={S['delta_chi2'][i]:.1f}\nM_UV={S['M_UV'][i]:.1f}"
    ax.text(0.95, 0.95, txt, transform=ax.transAxes, ha="right", va="top", fontsize=16)
    plp = c["euc_point_like_prob"] if "euc_point_like_prob" in C.colnames else np.nan
    fig.suptitle(f"id {oid}   RA {c['ra']:.5f}  Dec {c['dec']:.5f}   F158={abmag(c['f_f158']):.2f}   r50={c['r50_det']:.2f}\"  CLASS_STAR={c['class_star']:.2f}"
                 + (f"  Euclid PLP={plp:.2f}" if np.isfinite(plp) else "") + f"  {tag}", fontsize=19, y=0.995)
    fig.savefig(f"{outdir}/id{oid}.png", dpi=70, bbox_inches="tight"); plt.close(fig)
print("wrote", n, "pages to", outdir)
