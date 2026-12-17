#!/usr/bin/env python3
"""rescore - apply the report fixes to a finished run of the ORIGINAL pipeline, without a new search.

    python code_fixed/rescore.py RUN_DIR            -> RUN_DIR/structures_rescored.json

Uses RUN_DIR/merged.npz and RUN_DIR/work/{grow.out,audit.out}. Applies: one cost (with the closed-shell penalty)
for the final order, distinct structures, side-group summary, held-out height score (a few simulations), honest
labels. It cannot apply the valence check *during* the search: that needs a rerun with code_fixed/run_pipeline.py."""
import os, sys, pickle, shutil, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_pipeline as RP, scoring
run = os.path.abspath(sys.argv[1])
z = np.load(os.path.join(run, 'merged.npz'))
M = (z['x_A'], z['y_A'], z['tip_height_A'], z['df_Hz'].astype(float), z['current'].astype(float), z['n_effective'].astype(float), z['molecule_mask'])
hs = RP.close_height(M); print('heights used', np.round(hs, 2).tolist(), flush=True)
W = tempfile.mkdtemp() + '/'; os.makedirs(W + 'fdbm')
for f in ('PP.so', 'colever.so'): shutil.copy(os.path.join(os.environ.get('AFM_LIBS', HERE), f), W + f)
env = dict(os.environ, PPSO=W + 'PP.so', FDBM_CACHE=W + 'fdbm', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
G = pickle.load(open(os.path.join(run, 'work', 'grow.out'), 'rb'))
F = scoring.distinct(sorted(G['final'], key=lambda t: scoring.cost(t[0], t[1])), 6)
print(len(G['final']), 'final candidates in the run,', len(F), 'distinct structures', flush=True)
RP.finish(M, hs, W, F, env, os.cpu_count(), run, 'structures_rescored.json', os.path.join(run, 'work', 'audit.out'))
shutil.rmtree(W, ignore_errors=True)
