#!/usr/bin/env python3
"""mc_studies.py -- runs every Monte Carlo study of Chapter 1, writes figures + results."""
import json
import math
import subprocess
import sys
import os
_LEC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # lecture_codes/ (portable, no absolute paths)
import time
sys.path.insert(0, os.path.join(_LEC, 'code'))
sys.path.insert(0, os.path.join(_LEC, 'code/mc'))
import numpy as np
from plotstyle import plt, C, MK, INK2, save
import mc_keff, mc_fixed, vmc_h
from rng import LCG48, BadLCG

MC = os.path.join(_LEC, 'code/mc/')
RES = {}


def fort(prog, *args):
    t0 = time.time()
    out = subprocess.run([MC + prog] + [str(a) for a in args], capture_output=True, text=True).stdout
    return out, time.time() - t0


# 3. source convergence: uniform vs edge start in a thick slab ------------------------------
thick = 60.0
_, _, ks_u, H_u, _ = mc_keff.run('slab', thick, 'PUb', 2000, 150, 2, start='uniform', seed=11)
_, _, ks_e, H_e, _ = mc_keff.run('slab', thick, 'PUb', 2000, 150, 2, start='edge', seed=11)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
axs[0].plot(ks_u, color=C[0], lw=1.2, label='uniform start')
axs[0].plot(ks_e, color=C[1], lw=1.2, label='start at x = 0.98a')
axs[0].set_xlabel('generation'); axs[0].set_ylabel(r'$k_{gen}$'); axs[0].legend()
axs[1].plot(H_u, color=C[0], lw=1.2, label='uniform start')
axs[1].plot(H_e, color=C[1], lw=1.2, label='start at x = 0.98a')
axs[1].set_xlabel('generation'); axs[1].set_ylabel('Shannon entropy  H  [bits]'); axs[1].legend()
fig.suptitle(f'Pitfall: unconverged fission source (PUb slab, half-thickness {thick} cm)', fontsize=10)
save(fig, 'mc_source_convergence')
RES['source_conv'] = dict(k_edge_first10=float(np.mean(ks_e[:10])), k_unif_last50=float(np.mean(ks_u[-50:])))

# 4. cycle-to-cycle correlation: apparent vs real standard deviation ------------------------
reps, app, lreps, lapp, rho1 = [], [], [], [], []
for sd_ in range(30):
    m_, s_, *_ = mc_keff.run('slab', thick, 'PUb', 500, 60, 200, seed=1000 + 17 * sd_)
    reps.append(m_); app.append(s_)
    loc = np.array([g_[1] for g_ in mc_keff.GEN_FLUX])      # local tally: 2nd of 20 bins (near the face)
    lreps.append(loc.mean()); lapp.append(loc.std(ddof=1) / math.sqrt(len(loc)))
    d_ = loc - loc.mean(); rho1.append(float(np.sum(d_[1:] * d_[:-1]) / np.sum(d_ * d_)))
RES['correlation'] = dict(k_real_sd=float(np.std(reps, ddof=1)), k_apparent_sd=float(np.mean(app)),
                          k_ratio=float(np.std(reps, ddof=1) / np.mean(app)),
                          loc_real_sd=float(np.std(lreps, ddof=1)), loc_apparent_sd=float(np.mean(lapp)),
                          loc_ratio=float(np.std(lreps, ddof=1) / np.mean(lapp)), loc_lag1=float(np.mean(rho1)))
print('correlation', RES['correlation'])


import json as _j
old=_j.load(open(os.path.join(_LEC, 'out/mc_results.json')))
old['source_conv']=RES['source_conv']; old['correlation']=RES['correlation']
_j.dump(old, open(os.path.join(_LEC, 'out/mc_results.json'),'w'), indent=1)
print(RES)
