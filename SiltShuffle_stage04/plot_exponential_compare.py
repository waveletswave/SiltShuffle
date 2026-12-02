"""Power-law q (our closure) vs the exponential decay of Lester et al. (preprint, eq. 7).

  python SiltShuffle_stage04/plot_exponential_compare.py --run results/04_closure_20261201_claude_v2

Both are functions of S alone (per island), so the exponential needs no new run:
  power law   q = S ** L                 (preprint SI eq. S14 generalized to 2-D)
  exponential q = exp(-L * (1 - S))      (preprint eq. 7 with L_D = L_basin / L; 1-D: 1 - S = x / L_basin)
Low supply q < q*:  S < q* ** (1/L)  vs  S < 1 - ln(1/q*) / L.
"""
import os
for _k in ('PROJ_LIB', 'PROJ_DATA'):
    if 'homebrew' in os.environ.get(_k, ''):
        os.environ.pop(_k)
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import rasterio
from rasterio.enums import Resampling

LAM, QS = 3.0, 0.1
INK, INK2 = '#2b2a28', '#52514e'

ap = argparse.ArgumentParser()
ap.add_argument('--run', required=True)
a = ap.parse_args()
run = Path(a.run)
s_pow = QS ** (1 / LAM)
s_exp = 1 - np.log(1 / QS) / LAM

fig = plt.figure(figsize=(13.5, 6.4), constrained_layout=True)
gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1, 1])
ax = fig.add_subplot(gs[0])
x = np.linspace(0, 1, 400)
ax.plot(x, (1 - x) ** LAM, color='#1c5cab', lw=2.2, label='power law  (1 − x/L)³  = S³  (our q; preprint eq. S14)')
ax.plot(x, np.exp(-LAM * x), color='#e56635', lw=2.2, ls='--', label='exponential  exp(−3x/L)  (preprint eq. 7, L_D = L/3)')
ax.axhline(QS, color='#c3c2b7', lw=1)
ax.text(0.01, QS + 0.015, 'q* = 0.1', fontsize=8, color=INK2)
for xc, c, ha, dx in [(1 - s_pow, '#1c5cab', 'right', -0.012), (1 - s_exp, '#e56635', 'left', 0.012)]:
    ax.axvline(xc, color=c, lw=0.9, ls=':')
    ax.text(xc + dx, 0.55, f'x/L = {xc:.3f}\nlow supply beyond:\n{(1 - xc) * 100:.1f} % of the island', fontsize=7.5,
            color=c, ha=ha)
ax.set_xlabel('x / L   (0 = supply bank, 1 = basin divide)', fontsize=9)
ax.set_ylabel('q = C / C₀', fontsize=9)
ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
ax.legend(fontsize=7.5, frameon=False, loc='upper right')
ax.set_title('a  One basin: same near the bank, different near the divide', fontsize=9.5, loc='left', color=INK)
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)

cmap = ListedColormap(['#dfe7ef', '#f3906c', '#8e350e'])
for k, w in enumerate((3, 5)):
    with rasterio.open(run / f'grid_w{w}_q.tif') as src:
        q = src.read(1, out_shape=(src.height // 2, src.width // 2), resampling=Resampling.nearest)
        T = src.transform * src.transform.scale(src.width / q.shape[1], src.height / q.shape[0])
    S = np.cbrt(q)
    code = np.full(q.shape, -1, np.int8)
    ok = np.isfinite(S)
    code[ok] = 0
    code[ok & (S < s_pow)] = 1
    code[ok & (S < s_exp)] = 2
    cm = cmap.copy(); cm.set_under((0, 0, 0, 0))
    ext = (T.c, T.c + q.shape[1] * T.a, T.f + q.shape[0] * T.e, T.f)
    axm = fig.add_subplot(gs[k + 1])
    axm.set_facecolor('#fcfcfb')
    axm.imshow(code, extent=ext, cmap=cm, vmin=-0.5, vmax=2.5, interpolation='nearest')
    xt = np.arange(np.ceil(ext[0] / 1000) * 1000, ext[1], 1000); yt = np.arange(np.ceil(ext[2] / 1000) * 1000, ext[3], 1000)
    axm.set_xticks(xt); axm.set_xticklabels([f'{v/1000:.0f}' for v in xt], fontsize=7)
    axm.set_yticks(yt); axm.set_yticklabels([f'{v/1000:.0f}' for v in yt], fontsize=7)
    axm.set_title(f'{"b" if k == 0 else "c"}  North Inlet, channels ≥ {w} m', fontsize=9.5, loc='left', color=INK)
fig.legend(handles=[Patch(color='#dfe7ef', label=f'q ≥ 0.1 in both forms: S ≥ {s_pow:.3f}'),
                    Patch(color='#f3906c', label=f'low supply only in the power law: {s_exp:.3f} ≤ S < {s_pow:.3f} '
                                                f'({(s_pow - s_exp) * 100:.1f} % of every island)'),
                    Patch(color='#8e350e', label=f'low supply in both forms: S < {s_exp:.3f} ({s_exp * 100:.1f} % of every island)')],
           loc='outside lower center', ncol=3, fontsize=8, frameon=False)
fig.suptitle('Our q (power law) vs the exponential decay of Lester et al.: Λ = 3, q* = 0.1', fontsize=11, color=INK)
fig.savefig(run / 'fig6_powerlaw_vs_exponential.png', dpi=200, bbox_inches='tight')
print('saved', run / 'fig6_powerlaw_vs_exponential.png', f's*_pow={s_pow:.4f} s*_exp={s_exp:.4f}',
      f'mean q pow={1/(LAM+1):.4f} exp={(1-np.exp(-LAM))/LAM:.4f}')
