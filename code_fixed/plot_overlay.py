#!/usr/bin/env python3
"""plot_overlay - predicted structure on top of the measured frequency shift, next to its simulation and the residual.

    python code_fixed/plot_overlay.py RUN_DIR [--rank 1] [--out FILE.png]

RUN_DIR is a pipeline run (has work/grow.out) or a fixed-core run (has work/core.out); both need merged.npz in
RUN_DIR (for a fixed-core run that started from another run's merged.npz, pass it with --merged).
Rows: the three tip heights used in the fit (closest first). Columns: measured with the structure drawn on it,
simulated (density-based model, fitted tip and pose), measured minus simulated.
Needs the engines: AFM_LIBS (folder with colever.so), as for the pipeline."""
import os, sys, json, pickle, argparse, tempfile, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
a = argparse.ArgumentParser(); a.add_argument('run'); a.add_argument('--rank', type=int, default=1)
a.add_argument('--out'); a.add_argument('--merged'); o = a.parse_args()
W = tempfile.mkdtemp() + '/'; os.environ['FDBM_CACHE'] = W + 'fdbm'; os.makedirs(W + 'fdbm')
SO = os.path.join(os.environ.get('AFM_LIBS', HERE), 'colever.so')
import run_pipeline as RP, refine as RF, afmsolve as A, scoring  # noqa: E402
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt  # noqa: E402

run = os.path.abspath(o.run); name = os.path.basename(run)
z = np.load(o.merged or os.path.join(run, 'merged.npz'))
M = (z['x_A'], z['y_A'], z['tip_height_A'], z['df_Hz'].astype(float), z['current'].astype(float), z['n_effective'].astype(float), z['molecule_mask'])
hs = RP.close_height(M); c = RP.cube(M, hs)

# ---- the structure to draw and its fitted tip/pose
if os.path.exists(os.path.join(run, 'work', 'core.out')):
    R = pickle.load(open(os.path.join(run, 'work', 'core.out'), 'rb'))
    mol, p, mis = A.Mol(**R['mol']), R['p'], R['misfit']; label = 'fixed core, final'; smi = R.get('smiles')
else:
    F = pickle.load(open(os.path.join(run, 'work', 'grow.out'), 'rb'))['final']
    S = json.load(open(os.path.join(run, 'structures.json')))['candidates']
    want = S[o.rank - 1]
    hit = [f for f in F if abs(f[0] - want['misfit']) < 5e-5 and [len(q) for q in f[1].R] == want['rings']]
    if not hit: sys.exit('could not match rank %d of structures.json to the search output' % o.rank)
    mis, mol, p = hit[0]; label = 'rank %d, %s' % (o.rank, want['verdict']); smi = want.get('smiles')
el, X = mol.atoms(); Rx = RF.coords(np.array(X, float), p)

xs, ys, Sim, _ = RF.simulate(el, Rx, c, p, SO, step=.3)      # the grid the fit used: the model is not converged in grid step
Sim = RF.sample(xs, ys, Sim, c['x'], c['y']); E = c['E']; Wm = c['W']
shutil.rmtree(W, ignore_errors=True)

# ---- figure
COL = {'C': '#3A3A3A', 'H': '#FFFFFF', 'N': '#2B5FD9', 'O': '#D62728', 'S': '#E69F00', 'Cl': '#8E44AD', 'Br': '#8C564B'}
SIZE = {'H': 10, 'C': 22}
bonds = [(i, j) for i in range(len(el)) for j in range(i + 1, len(el))
         if not (el[i] == 'H' and el[j] == 'H') and np.hypot(*(Rx[i, :2] - Rx[j, :2])) < (1.25 if 'H' in (el[i], el[j]) else 1.75)]
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.titleweight': 'regular', 'axes.titlelocation': 'left'})
n = len(E); fig, axs = plt.subplots(n, 3, figsize=(7.2, 2.25 * n + .5), squeeze=False, constrained_layout=True)
ext = c['box']
for r in range(n):
    e = np.where(Wm & np.isfinite(E[r]), np.nan_to_num(E[r]), np.nan); s = np.where(Wm, Sim[r], np.nan)
    lo, hi = np.nanpercentile(np.r_[e[np.isfinite(e)], s[np.isfinite(s)]], [1, 99])
    d = e - s; lim = np.nanpercentile(np.abs(d), 99)
    em = np.nan_to_num(E[r], nan=np.nanmedian(E[r]))
    axs[r, 0].imshow(em, origin='lower', extent=ext, cmap='gray', vmin=lo, vmax=hi)
    for i, j in bonds: axs[r, 0].plot(Rx[[i, j], 0], Rx[[i, j], 1], color='#F2C94C', lw=1.0, alpha=.9, zorder=2)
    for e_ in sorted(set(el), key=lambda q: q == 'H'):
        k = [i for i, q in enumerate(el) if q == e_]
        axs[r, 0].scatter(Rx[k, 0], Rx[k, 1], s=SIZE.get(e_, 30), c=COL.get(e_, '#17BECF'), edgecolors='#F2C94C', linewidths=.6, zorder=3,
                          label=e_ if r == 0 else None)
    for i, e_ in enumerate(el):
        if e_ not in ('C', 'H'): axs[r, 0].annotate(e_, Rx[i, :2], xytext=(3, 3), textcoords='offset points', color='white', fontsize=7, zorder=4)
    im1 = axs[r, 1].imshow(np.where(Wm, Sim[r], np.nan), origin='lower', extent=ext, cmap='gray', vmin=lo, vmax=hi)
    im2 = axs[r, 2].imshow(d, origin='lower', extent=ext, cmap='RdBu_r', vmin=-lim, vmax=lim)
    cb1 = fig.colorbar(im1, ax=axs[r, :2], shrink=.85, pad=.01); cb1.set_label('Δf (Hz)', fontsize=7); cb1.ax.tick_params(labelsize=7)
    cb2 = fig.colorbar(im2, ax=axs[r, 2], shrink=.85, pad=.01); cb2.set_label('Δf difference (Hz)', fontsize=7); cb2.ax.tick_params(labelsize=7)
    for k, t in enumerate(('Measured, structure drawn', 'Simulated', 'Measured − simulated')):
        if r == 0: axs[r, k].set_title(t)
        axs[r, k].set_xlim(ext[0], ext[1]); axs[r, k].set_ylim(ext[2], ext[3])
        axs[r, k].tick_params(labelsize=7)
        if r == n - 1: axs[r, k].set_xlabel('x (Å)')
        if k: axs[r, k].set_yticklabels([])
    axs[r, 0].set_ylabel('tip height %.2f Å\ny (Å)' % c['z'][r])
    corr = np.corrcoef(e[np.isfinite(e) & np.isfinite(s)], s[np.isfinite(e) & np.isfinite(s)])[0, 1]
    axs[r, 1].text(.03, .03, 'r = %.2f' % corr, transform=axs[r, 1].transAxes, fontsize=7, color='black')
axs[0, 0].legend(loc='lower left', fontsize=7, frameon=False, labelcolor='white', ncol=4, handletextpad=.1, columnspacing=.6, markerscale=.8)
fig.suptitle('%s — %s — misfit %.3f%s' % (name, label, mis, '' if smi else ' — no closed-shell structure'), fontsize=9, x=.01, ha='left')
out = o.out or os.path.join(run, 'overlay_rank%d.png' % o.rank if not os.path.exists(os.path.join(run, 'work', 'core.out')) else 'overlay_core.png')
fig.savefig(out, dpi=200)
print('saved', out)
