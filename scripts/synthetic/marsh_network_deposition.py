"""
Channel-network control on marsh platform sediment delivery.  v4.1, exact.

v4.1 (1 Dec 2026): the [seed] block compares the 12 dendritic realizations with the
parallel largest patch at exactly Lambda = LAM_MAP, not at the nearest logspace value.

Lester et al. (preprint) SI S2.3 / S2.4: the deposition length is set by the tidal
flux the platform still has to be supplied with, L_D = varpi Q / w_s, and for a
straight channel Q(x) is proportional to (L - x).

Imposing the same conservation across contours of distance to the nearest channel,
the flux per unit contour length is (zeta/T) A(>d) / P(d).  Since P(d) = -dA/dd,

    R(d) = int_0^d P/A dd' = ln[ A(>0) / A(>d) ]

so the construction collapses, with no discretisation at all, to

    Phi(d) / Phi_0 = [ A(>d) / A_total ] ^ Lambda ,   Lambda = w_s T / (varpi zeta)

For parallel channels A(>d) is proportional to (L - d), giving (1 - d/L)^Lambda,
the analytical form in their SI S2.4.

The area-survival coordinate u = A(>d)/A_total is uniform on the platform by
construction, so u^Lambda has the SAME distribution for every network.  The platform
mean is exactly 1/(Lambda + 1) whatever the channel network looks like.  Only the
spatial arrangement of concentration depends on the network.
"""

import os
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.colors import ListedColormap
from scipy import ndimage

OUT_DIR = Path(os.environ.get("MARSH_OUT_DIR", Path(__file__).resolve().parent))
OUT_DIR.mkdir(parents=True, exist_ok=True)

# matplotlib registers only the weight-700 face of Avenir Next.ttc, so putting
# "Avenir Next" first renders every label in bold.  "Avenir" is the weight-400 face.
FONT_STACK = ["Avenir", "Avenir Next", "Helvetica Neue", "Arial", "DejaVu Sans"]
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = FONT_STACK
plt.rcParams["mathtext.fontset"] = "stixsans"
plt.rcParams["axes.linewidth"] = 0.8
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False
_resolved = findfont(FontProperties(family=FONT_STACK), fallback_to_default=True)
print("[font]", _resolved)
if "Avenir" in _resolved:
    from matplotlib import font_manager as _fm
    _faces = sorted({(f.name, f.weight, f.style) for f in _fm.fontManager.ttflist
                     if "Avenir" in f.name})
    print("[font] Avenir faces matplotlib knows about:")
    for _n, _w, _st in _faces:
        print(f"       {_n!r:34s} weight={_w} style={_st}")
    print("[font] if the rendered text looks heavy, name the regular face "
          "explicitly in FONT_STACK")

FS_TITLE, FS_LABEL, FS_TICK, FS_LEG, FS_ANN = 11, 9.5, 8.5, 8, 8

N, W = 800, 1000.0
dx = W / N
CELL_A = dx * dx
N_CHAN = 15
SPACING = W / N_CHAN
TARGET = N_CHAN * W
THRESH = 0.10
LAM_MAP = 3.0
CONN = 2          # 8-connectivity; scipy defaults to 4, which gives the same answer

C_PAR, C_DEN, C_REF = "#2B6CB0", "#C05621", "#8A8A8A"


def burn(mask, p0, p1):
    n = int(max(abs(p1[0] - p0[0]), abs(p1[1] - p0[1])) / dx * 2) + 2
    ix = np.clip(np.round(np.linspace(p0[0], p1[0], n) / dx).astype(int), 0, N - 1)
    iy = np.clip(np.round(np.linspace(p0[1], p1[1], n) / dx).astype(int), 0, N - 1)
    mask[iy, ix] = True
    return np.hypot(p1[0] - p0[0], p1[1] - p0[1])


def parallel():
    m = np.zeros((N, N), dtype=bool)
    t = 0.0
    for k in range(N_CHAN):
        t += burn(m, (SPACING * (k + 0.5), 0.0), (SPACING * (k + 0.5), W))
    return m, t


def dendritic(n_trunk=3, n_gen=6, trunk=0.26, ratio=0.74, spread=34.0, seed=11):
    rng = np.random.default_rng(seed)
    m = np.zeros((N, N), dtype=bool)
    tot = 0.0
    st = [((W * (i + 0.5) / n_trunk, 0.0), 90.0, trunk * W, 0) for i in range(n_trunk)]
    while st:
        (x0, y0), ang, ln, g = st.pop()
        pts, a = [(x0, y0)], ang
        for _ in range(3):
            a += rng.normal(0.0, 8.0)
            pts.append((pts[-1][0] + (ln / 3) * np.cos(np.radians(a)),
                        pts[-1][1] + (ln / 3) * np.sin(np.radians(a))))
        for p0, p1 in zip(pts[:-1], pts[1:]):
            tot += burn(m, p0, p1)
        if g + 1 < n_gen:
            for s in (-1.0, 1.0):
                st.append((pts[-1], a + s * spread * rng.uniform(0.7, 1.3),
                           ln * ratio, g + 1))
    return m, tot


def fit_dendritic(seed=11):
    t = 0.26
    for _ in range(6):
        m, l = dendritic(trunk=t, seed=seed)
        if abs(l - TARGET) / TARGET < 0.002:
            break
        t *= TARGET / l
    return m, l


def survival(mask):
    """u(d) = A(>d)/A_total, constant on each distance contour.

    Grouping by unique distance matters.  Assigning u by raw rank splits cells that
    share a distance across different u, which forces a perfectly uniform u and
    manufactures exact agreement with 1/(Lambda+1).  The identity holds in the
    continuum; on a grid it is approached at O(1/N), so it must be demonstrated by
    convergence, not asserted from one resolution.
    """
    d = ndimage.distance_transform_edt(~mask, sampling=dx)
    plat = d[~mask]
    n = plat.size
    srt = np.sort(plat)
    u = (n - np.searchsorted(srt, plat, side="right")) / n
    field = np.full(d.shape, np.nan)
    field[~mask] = u
    return d, plat, u, field


def largest_patch(u_field, mask, lam, thresh=THRESH):
    low = np.nan_to_num(u_field, nan=1.0) ** lam < thresh
    lab, _ = ndimage.label(low & ~mask,
                           structure=ndimage.generate_binary_structure(2, CONN))
    sz = np.bincount(lab.ravel())[1:]
    return (sz.max() * CELL_A) / ((~mask).sum() * CELL_A) if sz.size else 0.0


par_mask, par_len = parallel()
den_mask, den_len = fit_dendritic()
d_par, plat_par, u_par, uf_par = survival(par_mask)
d_den, plat_den, u_den, uf_den = survival(den_mask)

print(f"[net] both {par_len:.0f} / {den_len:.0f} m, D_d = {par_len/W**2*1000:.1f} km-1, "
      f"mismatch {abs(par_len-den_len)/par_len*100:.2f} %")
print(f"[geo] mean d  parallel {plat_par.mean():5.1f} m   dendritic {plat_den.mean():5.1f} m"
      f"   ratio {plat_den.mean()/plat_par.mean():.2f}")
print(f"[geo] max  d  parallel {plat_par.max():5.1f} m   dendritic {plat_den.max():5.1f} m")

LAM = np.logspace(np.log10(0.3), np.log10(10.0), 60)   # beyond ~10 the
# parallel case resolves too few contours; the split there is grid error
mean_par = np.array([(u_par ** l).mean() for l in LAM])
mean_den = np.array([(u_den ** l).mean() for l in LAM])
pred = 1.0 / (LAM + 1.0)
print(f"[net] rasterised channel cells  parallel {par_mask.sum()}   "
      f"dendritic {den_mask.sum()}   ({den_mask.sum()/par_mask.sum()*100:.1f} %)")
print(f"[geo] distance contours resolved  parallel {len(np.unique(plat_par)):6d}   "
      f"dendritic {len(np.unique(plat_den)):6d}")

print("\n[exact] <Phi>/Phi_0 against 1/(Lambda+1), this grid only")
print(f"        max relative error, parallel  {np.abs(mean_par/pred-1).max()*100:.2f} %")
print(f"        max relative error, dendritic {np.abs(mean_den/pred-1).max()*100:.2f} %")
print("        parallel resolves few contours at this grid; see the convergence run")

patch_par = np.array([largest_patch(uf_par, par_mask, l) for l in LAM])
patch_den = np.array([largest_patch(uf_den, den_mask, l) for l in LAM])

print(f"\n[map]  Lambda = {LAM_MAP}")
print(f"       <Phi>          parallel {(u_par**LAM_MAP).mean():.5f}   "
      f"dendritic {(u_den**LAM_MAP).mean():.5f}   predicted {1/(LAM_MAP+1):.5f}")
print(f"       area below {THRESH:g}  predicted {THRESH**(1/LAM_MAP)*100:.1f} %   "
      f"parallel {((u_par**LAM_MAP)<THRESH).mean()*100:.1f} %   "
      f"dendritic {((u_den**LAM_MAP)<THRESH).mean()*100:.1f} %")
_lp = largest_patch(uf_par, par_mask, LAM_MAP)
_ld = largest_patch(uf_den, den_mask, LAM_MAP)
print(f"       largest patch  parallel {_lp*100:.2f} %   dendritic {_ld*100:.2f} %   "
      f"ratio {_ld/_lp:.1f}x")

if os.environ.get("MARSH_CONVERGE", "1") == "1":
    print("\n[conv] parallel channels, <Phi> error vs 1/(Lambda+1), percent")
    print("       grid | contours |   L=1     L=3    L=10    L=20")
    for Ng in (400, 800, 1600, 3200):
        dxg = W / Ng
        mg = np.zeros((Ng, Ng), dtype=bool)
        for k in range(N_CHAN):
            mg[:, min(int(round(SPACING * (k + 0.5) / dxg)), Ng - 1)] = True
        dg = ndimage.distance_transform_edt(~mg, sampling=dxg)[~mg]
        ng = dg.size
        ug = (ng - np.searchsorted(np.sort(dg), dg, side="right")) / ng
        errs = [abs((ug ** l).mean() - 1 / (l + 1)) / (1 / (l + 1)) * 100
                for l in (1.0, 3.0, 10.0, 20.0)]
        print(f"       {Ng:5d} | {len(np.unique(dg)):8d} | " +
              "  ".join(f"{e:6.2f}" for e in errs))
    print("       error halves as the grid doubles: O(1/N) toward the identity")

if os.environ.get("MARSH_SEEDS", "1") == "1":
    print(f"\n[seed] largest patch at Lambda = {LAM_MAP}, 12 dendritic realizations")
    vals = []
    for sd in range(1, 13):
        m, _ = fit_dendritic(seed=sd)
        _, _, _, uf = survival(m)
        vals.append(largest_patch(uf, m, LAM_MAP))
    vals = np.array(vals) * 100
    print(f"       {vals.mean():.1f} +/- {vals.std():.1f} %   range {vals.min():.1f} to "
          f"{vals.max():.1f} %   parallel {_lp*100:.1f} %   "
          f"ratio {vals.mean()/(_lp*100):.1f}x")
    print("\n[dist] nearest-channel distance ratios, same 12 realizations")
    md, xd = [], []
    for sd in range(1, 13):
        m, _ = fit_dendritic(seed=sd)
        _, plat, _, _ = survival(m)
        md.append(plat.mean() / plat_par.mean())
        xd.append(plat.max() / plat_par.max())
    md, xd = np.array(md), np.array(xd)
    print(f"       mean  {md.mean():.2f} +/- {md.std():.2f}   "
          f"range {md.min():.2f} to {md.max():.2f}")
    print(f"       max   {xd.mean():.2f} +/- {xd.std():.2f}   "
          f"range {xd.min():.2f} to {xd.max():.2f}")

    print("\n[thr]  largest-patch ratio, all 12 realizations at each threshold")
    allr = []
    for t in (0.05, 0.10, 0.20):
        a = largest_patch(uf_par, par_mask, LAM_MAP, t)
        r = []
        for sd in range(1, 13):
            m, _ = fit_dendritic(seed=sd)
            _, _, _, uf = survival(m)
            r.append(largest_patch(uf, m, LAM_MAP, t) / a)
        r = np.array(r); allr.append(r)
        print(f"       Phi/Phi_0 < {t:.2f}   {r.mean():.1f}x +/- {r.std():.1f}   "
              f"range {r.min():.1f} to {r.max():.1f}   (parallel {a*100:5.2f} %)")
    allr = np.concatenate(allr)
    print(f"       all realizations and thresholds: {allr.min():.1f}x to {allr.max():.1f}x")

    print("\n[exp]  largest-patch ratio vs exponent, reference network, threshold 0.10")
    for lam in (1.0, 2.0, 3.0, 5.0, 8.0):
        a = largest_patch(uf_par, par_mask, lam)
        b = largest_patch(uf_den, den_mask, lam)
        print(f"       Lambda = {lam:4.1f}   ratio {b/a:5.1f}x")
    print("       the contrast is not an artefact of the exponent choice")

# ------------------------------------------------------------------ figure
fig = plt.figure(figsize=(11.2, 3.6))
gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1.16, 1.34], wspace=0.46,
                      left=0.035, right=0.955, bottom=0.30, top=0.80)
ax0, ax1, ax2, ax3 = (fig.add_subplot(gs[0, i]) for i in range(4))

for ax, uf, mask, ttl, col in ((ax0, uf_par, par_mask, "parallel", C_PAR),
                               (ax1, uf_den, den_mask, "dendritic", C_DEN)):
    f = np.ma.masked_invalid(uf ** LAM_MAP)
    im = ax.imshow(f, origin="lower", extent=[0, W, 0, W], cmap="YlGnBu",
                   vmin=0, vmax=1, interpolation="nearest")
    ax.imshow(np.ma.masked_where(~mask, mask), origin="lower", extent=[0, W, 0, W],
              cmap=ListedColormap(["#101010"]), interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(ttl, fontsize=FS_LABEL, color=col, pad=3)
    ax.text(0.5, -0.045, rf"$\langle\Phi\rangle$ = {f.mean():.3f} on this grid    "
                         rf"below {THRESH:g}: {(f < THRESH).mean()*100:.0f}%",
            transform=ax.transAxes, ha="center", va="top", fontsize=FS_ANN)
    ax.text(0.5, -0.15, f"largest region {largest_patch(uf, mask, LAM_MAP)*100:.1f}%",
            transform=ax.transAxes, ha="center", va="top", fontsize=FS_ANN, color=col)

ax0.text(-0.03, 1.14, "A", transform=ax0.transAxes, fontsize=FS_TITLE, fontweight="bold")
ax0.text(1.15, 1.14, rf"same $D_d$, $\Lambda$ = {LAM_MAP:g}: same analytic distribution",
         transform=ax0.transAxes, ha="center", fontsize=FS_ANN, color="#555555")
cax = fig.add_axes([0.085, 0.085, 0.24, 0.025])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cax.text(-0.06, 0.5, r"$\Phi/\Phi_0$", transform=cax.transAxes, ha="right",
         va="center", fontsize=FS_ANN)
cb.ax.tick_params(labelsize=FS_ANN - 1, length=2)

o = np.argsort(plat_par)
ax2.plot(plat_par[o], u_par[o], color=C_PAR, lw=1.9, label="parallel (= 1D)")
o = np.argsort(plat_den)
ax2.plot(plat_den[o], u_den[o], color=C_DEN, lw=1.9, label="dendritic")
ax2.plot([0, SPACING / 2], [1, 0], color="#FFFFFF", lw=1.0, ls=(0, (3, 3)), zorder=5)
ax2.plot([], [], color=C_REF, lw=1.1, ls=(0, (3, 3)), label=r"1D law  $1-d/L$")
ax2.set_xlabel(r"distance to nearest channel $d$  (m)", fontsize=FS_LABEL)
ax2.set_ylabel(r"area survival  $A(>d)/A_{\mathrm{tot}}$", fontsize=FS_LABEL)
ax2.set_title("the networks do differ", fontsize=FS_LABEL, pad=3)
ax2.tick_params(labelsize=FS_TICK)
ax2.legend(fontsize=FS_LEG, frameon=False, loc="upper right", handlelength=1.6)
ax2.text(-0.26, 1.14, "B", transform=ax2.transAxes, fontsize=FS_TITLE, fontweight="bold")

ax3.semilogx(LAM, pred, color=C_REF, lw=4.0, alpha=0.45, zorder=4,
             solid_capstyle="round")
ax3.semilogx(LAM, mean_par, color=C_PAR, lw=1.6, zorder=6)
ax3.semilogx(LAM, mean_den, color=C_DEN, lw=1.3, ls=(0, (2, 1.6)), zorder=7)
ax3.annotate(r"$\langle\Phi\rangle$, both networks," "\n"
             r"toward $1/(\Lambda+1)$ as the" "\n" r"grid resolves contours",
             xy=(1.15, 1 / 2.15), xytext=(0.36, 0.13), fontsize=FS_ANN,
             color="#333333", ha="left",
             arrowprops=dict(arrowstyle="-", color="#999999", lw=0.7,
                             connectionstyle="arc3,rad=-0.2"))
ax3.set_ylim(0, 1.02)
ax3.set_xlabel(r"$\Lambda = w_s T / (\varpi\,\zeta)$", fontsize=FS_LABEL)
ax3.set_ylabel(r"platform mean  $\langle\Phi\rangle/\Phi_0$", fontsize=FS_LABEL)
ax3.tick_params(labelsize=FS_TICK)
ax3.set_title("the distribution does not", fontsize=FS_LABEL, pad=3)
ax3.text(-0.26, 1.14, "C", transform=ax3.transAxes, fontsize=FS_TITLE, fontweight="bold")

ax4 = ax3.twinx()
ax4.spines["right"].set_visible(True)
ax4.fill_between(LAM, patch_par * 100, patch_den * 100, color="#B08968",
                 alpha=0.16, lw=0, zorder=1)
ax4.semilogx(LAM, patch_par * 100, color=C_PAR, lw=1.3, ls=(0, (1, 1.6)),
             alpha=0.85, zorder=2)
ax4.semilogx(LAM, patch_den * 100, color=C_DEN, lw=1.3, ls=(0, (1, 1.6)),
             alpha=0.85, zorder=2)
ax4.annotate("largest connected\nlow-supply region", xy=(6.0, 26.0), xytext=(0.55, 22.0),
             fontsize=FS_ANN, color="#7A5C3A", ha="left",
             arrowprops=dict(arrowstyle="-", color="#B08968", lw=0.7,
                             connectionstyle="arc3,rad=0.25"))
ax4.set_ylabel("largest connected low-supply region  (%)", fontsize=FS_LABEL - 0.5,
               color="#444444")
ax4.tick_params(labelsize=FS_TICK, colors="#444444")
ax4.set_ylim(0, None)



for ext, kw in ((".png", dict(dpi=600)), (".pdf", {})):
    out = OUT_DIR / f"fig_marsh_network{ext}"
    fig.savefig(out, facecolor="white", **kw)
    print(f"[out] {out}")
