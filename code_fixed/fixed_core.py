#!/usr/bin/env python3
"""fixed_core - side groups of a molecule whose core is GIVEN (from the paper, an expert, or a blind run).

    python fixed_core.py INPUT OUT --core "SMILES" [--rounds 2] [--max-sites N] [--groups H,=O,OH,...]

INPUT is a scan folder (merged first, as run_pipeline.py does) or a merged.npz from an earlier run (no re-merge).
The core SMILES fixes the rings, ring hetero atoms and connectivity; any exocyclic atoms in it are dropped, so
every edge position is tested. Steps:
  1. place the core on the image with PPAFM (pose, rotation, mirror, tip height)
  2. fit tip and pose with the density-based model at three heights
  3. for every edge site, try every group with tip and pose refitted; adopt groups that beat the current one by
     more than --margin, refit, repeat (--rounds)
Writes OUT/core_result.json (per-site table for every round, final structure, misfit, SMILES) and OUT/core_final.xyz.
--max-sites limits the number of sites tested (for quick tests only)."""
import os, sys, json, pickle, shutil, subprocess, argparse, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OLD = os.environ.get('AFMSOLVE', HERE); sys.path[:0] = [HERE, OLD]
import run_pipeline as RP


def core_skeleton(r, W, E, A, hold=.5):
    """afmsolve.from_fit, plus: three-connected ring N kept as N ('Nq'), and a map site -> atom index of the SMILES"""
    from rdkit import Chem
    m = Chem.MolFromSmiles(r['smi']); M = A.from_fit(r, W, E, hold)
    if M is None:
        return None, {}
    n = m.GetNumAtoms(); X = np.array(r['X'])[:n, :2]
    # from_fit keeps only rings whose centre lies on the molecule; recover which SMILES atom each site is, by position
    smap = {}
    for k, v in enumerate(M.V):
        d = np.hypot(*(X - v).T); a = int(d.argmin())
        if d[a] < .05: smap[k] = a
    deg = M.deg()
    for k, a in smap.items():
        t = m.GetAtomWithIdx(a)
        if deg[k] == 3 and t.GetSymbol() == 'N': M.G[k] = 'Nq'
    return M, smap


def main():
    a = argparse.ArgumentParser(); a.add_argument('input'); a.add_argument('out'); a.add_argument('--core', required=True)
    a.add_argument('--rounds', type=int, default=2); a.add_argument('--max-sites', type=int, default=0)
    a.add_argument('--groups', default='H,=O,OH,NH2,CH3,Cl,Br,COOH,N,CH2'); a.add_argument('--margin', type=float, default=.005)
    a.add_argument('--exclude', default=''); o = a.parse_args(); os.makedirs(o.out, exist_ok=True); t0 = time.time()
    if o.input.endswith('.npz'):
        z = np.load(o.input); M = (z['x_A'], z['y_A'], z['tip_height_A'], z['df_Hz'].astype(float), z['current'].astype(float), z['n_effective'].astype(float), z['molecule_mask'])
    else:
        M = RP.merge_all(RP.load(o.input, [q for q in o.exclude.split(',') if q]), o.out)
    W = os.path.abspath(o.out) + '/work/'; os.makedirs(W + 'fdbm', exist_ok=True)
    for f in ('PP.so', 'colever.so'): shutil.copy(os.path.join(os.environ.get('AFM_LIBS', HERE), f), W + f)
    nproc = os.cpu_count()
    os.environ.update(PPSO=W + 'PP.so', FDBM_CACHE=W + 'fdbm', OMP_NUM_THREADS=str(max(1, nproc // 2)))
    import afmsolve as A
    hs = RP.close_height(M); print('heights used', np.round(hs, 2).tolist(), flush=True)
    RP.prep(M, hs[0], W + 'img.pkl', A); E = pickle.load(open(W + 'img.pkl', 'rb'))

    # 1. place the core (both mirror images) with PPAFM
    from multiprocessing import Pool
    with Pool(2) as P:
        F = P.map(A.posefit, [dict(name='core', img=W + 'img.pkl', smi=o.core, mirror=mi) for mi in (False, True)])
    for f in F: print('pose fit, mirror=%s: ppafm score %.3f %s' % (f.get('mirror'), f['score'], f.get('err', '')), flush=True)
    best = max(F, key=lambda f: f['score'])
    if best['score'] <= -1: sys.exit('pose fit failed: ' + str(best.get('err')))
    m0, smap = core_skeleton(best, E['W'], E, A)
    if m0 is None: sys.exit('no ring of the core lies on the molecule')
    print('core skeleton: rings', [len(r) for r in m0.R], 'ring hetero atoms', dict(m0.G), flush=True)

    # 2./3. density-based fit and side-group rounds
    c = RP.cube(M, hs); cx = np.average(c['x'], weights=c['W'].sum(0)); cy = np.average(c['y'], weights=c['W'].sum(1))
    tip = dict(V0=9.5, amp=1.76, klat=.62, vdw=1.3, vm=5.5, kz=.5, tx=0., ty=0., qx=0., qy=0., qz=0., th=0.)
    sc = float(np.clip(m0.sc, .935, 1.05))
    mol = dict(V=[(np.array(v) - [cx, cy]) / m0.sc for v in m0.V], B=sorted(m0.B), R=m0.R, G=m0.G)
    p = dict(tip, dx=float(cx), dy=float(cy), sc=sc, zo=float(np.clip(best['par'][3] + .15, 2.9, 4.6)))
    pickle.dump(dict(cube=c, mol=mol, p=p, rounds=o.rounds, groups=o.groups.split(','), margin=o.margin, max_sites=o.max_sites,
                     nproc=nproc, site_map=smap), open(W + 'core.pkl', 'wb'))
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    subprocess.run([sys.executable, HERE + '/core_job.py', HERE, OLD, W, W + 'core.pkl', W + 'core.out'], env=env, check=True)
    R = pickle.load(open(W + 'core.out', 'rb'))
    res = dict(core_smiles=o.core, pose=dict(mirror=best.get('mirror'), ppafm_score=round(best['score'], 4)), heights_A=[float(h) for h in hs],
               final=dict(misfit=round(R['misfit'], 4), groups={int(k): g for k, g in R['mol']['G'].items()}, smiles=R['smiles'], closed_shell=R['smiles'] is not None),
               rounds=R['rounds'], settings=dict(rounds=o.rounds, max_sites=o.max_sites, groups=o.groups, margin=o.margin),
               note='site = index in the skeleton; core_atom = atom index in the input SMILES (None if not matched); xy_A = image coordinates. '
                    'unresolved = best group beats runner-up by less than margin. Misfit 0 = perfect.',
               minutes=round((time.time() - t0) / 60, 1))
    json.dump(res, open(os.path.join(o.out, 'core_result.json'), 'w'), indent=1)
    with open(os.path.join(o.out, 'core_final.xyz'), 'w') as f:
        f.write('%d\nfixed-core result, image coordinates in A\n' % len(R['el']))
        for e, x in zip(R['el'], R['X']): f.write('%-2s %10.4f %10.4f %10.4f\n' % (e, *x))
    print('final misfit %.4f  smiles %s  minutes %.1f' % (R['misfit'], R['smiles'], res['minutes']), flush=True)


if __name__ == '__main__':
    main()
