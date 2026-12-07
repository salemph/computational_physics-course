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


# 1. production k-eigenvalue runs (Fortran) + Python identity check ---------------------
cases = [('slab', 2.256751, 'PUb', 'PUb-1-0-SL (#6)'), ('sphere', 6.082547, 'PUb', 'PUb-1-0-SP (#8)'),
         ('slab', 2.872934, 'Ua', 'Ua-1-0-SL (#12)'), ('sphere', 7.428998, 'Ua', 'Ua-1-0-SP (#14)')]
RES['keff'] = []
for g, s, m, lab in cases:
    out, t = fort('mc_keff', g, s, m, 20000, 100, 500)
    k, sd = [float(v) for v in out.split('k_eff =')[1].split()[::2][:2]]
    RES['keff'].append(dict(case=lab, geom=g, size=s, mat=m, k=k, sd=sd, time=t,
                            dev_sigma=(k - 1) / sd))
    print(lab, k, sd, f"{t:.1f}s")
outF, _ = fort('mc_keff', 'sphere', 7.428998, 'Ua', 2000, 20, 100)
mean, sd, ks, Hs, flux = mc_keff.run('sphere', 7.428998, 'Ua', 2000, 20, 100)
RES['identity'] = dict(fortran=outF.split('k_eff =')[1].split()[0], python=f"{mean:.6f}")

# 2. flux shape of Ua sphere vs diffusion and per-volume normalisation ----------------------
mean, sd, ks, Hs, flux = mc_keff.run('sphere', 7.428998, 'Ua', 4000, 50, 300, nbins=20)
R = 7.428998
re = np.linspace(0, R, 21)
vol = (re[1:] ** 3 - re[:-1] ** 3)
fl = np.array(flux) / vol
fl /= fl[0]
rc = 0.5 * (re[1:] + re[:-1])
sys.path.insert(0, os.path.join(_LEC, 'code/det'))
import diff1d
diff1d.set_material('Ua')
kd, phid, _ = diff1d.power('sphere', R, 2.70, 200)
rd = (np.arange(200) + 0.5) * R / 200
fig, ax = plt.subplots(figsize=(5.2, 3.2))
ax.plot(rc, fl, 'o', color=C[0], label='Monte Carlo (collision estimator)')
ax.plot(rd, np.array(phid) / phid[0], '-', color=C[1], label=f'Diffusion (k = {kd:.4f})')
ax.set_xlabel('r  [cm]'); ax.set_ylabel(r'$\phi(r)/\phi(0)$')
ax.set_title('Ua-1-0-SP: fundamental-mode scalar flux')
ax.legend(); save(fig, 'mc_sphere_flux')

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
reps, app = [], []
for sd_ in range(30):
    m_, s_, *_ = mc_keff.run('slab', thick, 'PUb', 500, 60, 100, seed=1000 + 17 * sd_)
    reps.append(m_); app.append(s_)
RES['correlation'] = dict(real_sd=float(np.std(reps, ddof=1)), mean_apparent_sd=float(np.mean(app)),
                          ratio=float(np.std(reps, ddof=1) / np.mean(app)))
print('correlation', RES['correlation'])

# 5. N^{-1/2} convergence (pure absorber, exact answer) ------------------------------------
Ns = [100, 300, 1000, 3000, 10000, 30000, 100000]
T = 2.0
rms, est = [], []
for N in Ns:
    e2, s2 = 0.0, 0.0
    for sd_ in range(20):
        m_, s_, _, _ = mc_fixed.run(T, 0.0, N, 'analog', seed=555 + 101 * sd_)
        e2 += (m_ - math.exp(-T)) ** 2; s2 += s_
    rms.append(math.sqrt(e2 / 20)); est.append(s2 / 20)
p = np.polyfit(np.log(Ns), np.log(rms), 1)[0]
fig, ax = plt.subplots(figsize=(5.0, 3.2))
ax.loglog(Ns, rms, 'o-', color=C[0], label=f'RMS error, 20 seeds (slope {p:.3f})')
ax.loglog(Ns, est, 's--', color=C[1], label='mean estimated  σ')
ax.loglog(Ns, rms[0] * (np.array(Ns) / Ns[0]) ** -0.5, ':', color=INK2, label='theory  N^(-1/2)')
ax.set_xlabel('histories N'); ax.set_ylabel('error in transmission')
ax.set_title('Observed vs theoretical order: Monte Carlo'); ax.legend()
save(fig, 'mc_convergence')
RES['mc_order'] = float(p)

# 6. variance reduction: analog vs implicit capture, FOM --------------------------------
RES['fom'] = []
for T_, c_ in [(2.0, 0.9), (5.0, 0.9), (10.0, 0.9), (10.0, 0.5)]:
    row = dict(T=T_, c=c_)
    for mode in ('analog', 'implicit'):
        out, t = fort('mc_fixed', T_, c_, 1000000, mode)
        line = out.split('transmission =')[1].split()
        m_, s_ = float(line[0]), float(line[2])
        R2 = (s_ / m_) ** 2 if m_ > 0 else float('inf')
        row[mode] = dict(T=m_, sd=s_, time=t, FOM=1.0 / (R2 * t) if m_ > 0 else 0.0)
    RES['fom'].append(row)
    print(row)

# 7. bad random number generator (Kalos & Whitlock Eq. 9.22) --------------------------------
g, b = LCG48(), BadLCG()
xa = [g.next() for _ in range(6001)]
xb = [b.next() for _ in range(6001)]
fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.1))
axs[0].plot(xa[:-1], xa[1:], '.', ms=1.2, color=C[0]); axs[0].set_title('48-bit LCG, g = 5^19')
axs[1].plot(xb[:-1], xb[1:], '.', ms=1.2, color=C[1]); axs[1].set_title('Kalos-Whitlock Eq. 9.22 (bad)')
for a_ in axs:
    a_.set_xlabel(r'$\xi_n$'); a_.set_ylabel(r'$\xi_{n+1}$'); a_.set_aspect('equal'); a_.grid(False)
save(fig, 'mc_bad_rng')
# effect on a 2-D integral: P(xi1^2 + xi2^2 < 1) = pi/4
def pi_est(gen, n):
    hit = 0
    for _ in range(n):
        x, y = gen.next(), gen.next()
        hit += (x * x + y * y < 1.0)
    return 4.0 * hit / n
RES['pi'] = dict(good=pi_est(LCG48(7), 200000), bad=pi_est(BadLCG(), 200000))

# 8. VMC hydrogen: E(alpha), Var(E_L), blocking ---------------------------------------
alphas = [0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4]
Ev, Ee, Vv = [], [], []
for a_ in alphas:
    m_, be, nv, var, acc, _ = vmc_h.run(a_, 1.0, 100000, 10000, 50)
    Ev.append(m_); Ee.append(be); Vv.append(var)
aa = np.linspace(0.55, 1.45, 100)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0))
axs[0].errorbar(alphas, Ev, yerr=Ee, fmt='o', color=C[0], label='VMC (blocking errors)')
axs[0].plot(aa, aa ** 2 / 2 - aa, '-', color=C[1], label=r'exact $\alpha^2/2-\alpha$')
axs[0].axhline(-0.5, color=INK2, ls=':', lw=1); axs[0].set_xlabel(r'$\alpha$')
axs[0].set_ylabel(r'$E_{var}$ [hartree]'); axs[0].legend()
axs[1].plot(alphas, Vv, 's-', color=C[2], label='Var(E_L)')
axs[1].set_xlabel(r'$\alpha$'); axs[1].set_ylabel(r'Var($E_L$)  [hartree$^2$]'); axs[1].legend()
fig.suptitle('Variational MC for hydrogen: bound and zero-variance property', fontsize=10)
save(fig, 'vmc_alpha')
RES['vmc'] = [dict(alpha=a_, E=e_, err=ee, var=v_) for a_, e_, ee, v_ in zip(alphas, Ev, Ee, Vv)]
# blocking analysis (small step => strong correlation)
_, _, naive, var, acc, smp = vmc_h.run(0.9, 0.2, 200000, 10000, 50)
smp = np.array(smp)
bsz = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000]
berr = []
for B in bsz:
    nb = len(smp) // B
    bm = smp[: nb * B].reshape(nb, B).mean(axis=1)
    berr.append(bm.std(ddof=1) / math.sqrt(nb))
fig, ax = plt.subplots(figsize=(5.0, 3.1))
ax.semilogx(bsz, berr, 'o-', color=C[0], label=f'step δ = 0.2 (acceptance {acc:.2f})')
ax.axhline(berr[0], color=INK2, ls=':', lw=1, label='naive (block size 1)')
ax.set_xlabel('block size'); ax.set_ylabel('error of mean energy'); ax.legend()
ax.set_title('Pitfall: correlated Metropolis samples (blocking analysis)')
save(fig, 'vmc_blocking')
RES['blocking'] = dict(naive=berr[0], plateau=float(np.mean(berr[-4:])), acc=acc)
json.dump(RES, open(os.path.join(_LEC, 'out/mc_results.json'), 'w'), indent=1)
print(json.dumps(RES, indent=1)[:3000])
