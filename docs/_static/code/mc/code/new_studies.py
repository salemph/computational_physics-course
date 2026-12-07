#!/usr/bin/env python3
"""new_studies.py -- runs the studies of Chapters 3-6 (recurrences, resonance, iterations,
convergence) with the Fortran executables, cross-checks with Python, writes figures + JSON."""
import json
import math
import subprocess
import sys
import os
_LEC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # lecture_codes/ (portable, no absolute paths)
import time
for p in ('', '/mc', '/det', '/rec', '/res', '/iter', '/conv'):
    sys.path.insert(0, os.path.join(_LEC, 'code') + p)
import numpy as np
from plotstyle import plt, C, MK, INK2, save
import rec_demo, resonance, iter_demo, conv_demo, diff1d

B = os.path.join(_LEC, 'code/')
RES = {}


def run(prog, *args):
    t0 = time.time()
    out = subprocess.run([B + prog] + [str(a) for a in args], capture_output=True, text=True).stdout
    return out, time.time() - t0


# =============================================================== Chapter 3: recurrences
# (a) E_n forward/backward stability
fig, ax = plt.subplots(figsize=(5.4, 3.2))
for x, col, mk in ((0.5, C[0], 'o'), (5.0, C[2], '^'), (20.0, C[1], 's')):
    Ef = rec_demo.expint_forward(x, 30)
    Eb = rec_demo.expint_backward(x, 30, Ef[30] * (1 + 1e-10))
    from scipy.special import expn
    n = np.arange(1, 31)
    ef = [abs(Ef[k] - expn(k, x)) / expn(k, x) + 1e-17 for k in n]
    eb = [abs(Eb[k] - expn(k, x)) / expn(k, x) + 1e-17 for k in n]
    ax.semilogy(n, ef, mk + '-', color=col, ms=3.5, lw=1.4, label=f'forward, x = {x:g}')
    ax.semilogy(n, eb, mk + '--', color=col, ms=3.5, lw=1.0, mfc='none', label=f'backward, x = {x:g}')
ax.set_xlabel('order n'); ax.set_ylabel('relative error of E_n(x)')
ax.set_title('Recurrence direction decides stability (backward start error 1e-10)')
ax.legend(fontsize=7, ncol=2)
save(fig, 'rec_expint')

# (b) Neumann series: MC vs CP recurrence, collision order by order
T, c = 2.0, 0.9
Td = rec_demo.cp_neumann(T, c, 200, 40)
Tm = rec_demo.mc_neumann(T, c, 1000000, 40)
N = 1000000
sd = [math.sqrt(max(v * (1 - v), 1e-300) / N) for v in Tm]
ratios = [Td[n + 1] / Td[n] for n in range(5, 40)]
# spectral radius of the collision-to-collision operator c P^T (eigenvalue of the recurrence)
h = T / 200
E3 = rec_demo.E3
Pd = [1.0 - (0.5 - E3(h)) / h] + [(E3((d - 1) * h) - 2 * E3(d * h) + E3((d + 1) * h)) / (2 * h) for d in range(1, 200)]
P = np.array([[Pd[abs(i - j)] for j in range(200)] for i in range(200)])
rho = float(max(abs(np.linalg.eigvals(c * P.T))))
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.0))
n = np.arange(41)
axs[0].semilogy(n, Td, '-', color=C[1], label='CP recurrence (200 regions)')
axs[0].errorbar(n, Tm, yerr=sd, fmt='o', color=C[0], ms=3, label='Monte Carlo, 10⁶ histories')
axs[0].set_xlabel('number of collisions n'); axs[0].set_ylabel('T_n'); axs[0].legend(fontsize=7)
axs[1].plot(np.cumsum(Td), '-', color=C[1], label='Σ T_n (CP recurrence)')
axs[1].plot(np.cumsum(Tm), 'o', color=C[0], ms=3, label='Σ T_n (Monte Carlo)')
axs[1].axhline(0.356501, color=INK2, ls=':', lw=1, label='S₂₅₆ total 0.356501')
axs[1].set_xlabel('collisions included'); axs[1].set_ylabel('partial sum'); axs[1].legend(fontsize=7)
fig.suptitle(f'Neumann series, T = 2 mfp, c = 0.9: ratio T_n+1/T_n → ρ(cPᵀ) = {rho:.4f}', fontsize=10)
save(fig, 'rec_neumann')
RES['neumann'] = dict(Td=Td[:11], Tm=Tm[:11], sd=sd[:11], rho=rho, ratio_tail=ratios[-1],
                      sum_cp=float(sum(Td)), sum_mc=float(sum(Tm)))
o1, _ = run('rec/rec_demo', 'neumann', 2.0, 0.9, 200000, 200)
RES['neumann_fortran_vs_python'] = o1.split('\n')[1]

# (c) skip-ahead timing
t0 = time.time(); x = 19073486328125
for _ in range(10 ** 6):
    x = rec_demo.mulmod48(rec_demo.G, x)
t_step = time.time() - t0
t0 = time.time(); xs = rec_demo.skip_ahead(19073486328125, 10 ** 6); t_skip = time.time() - t0
RES['skip'] = dict(equal=(x == xs), t_step=t_step, t_skip=t_skip)
# (d) Legendre via generating function: error vs lmax
RES['legendre'] = [(L, abs(sum(p * 0.5 ** l for l, p in enumerate(rec_demo.legendre_forward(0.7, L)))
                          - 1 / math.sqrt(1 - 2 * 0.7 * 0.5 + 0.25))) for L in (5, 10, 20, 40, 60)]

# =============================================================== Chapter 4: resonance
tabs = {T: resonance.xs_table(T) for T in (0, 300, 1000)}
E = tabs[0][0]
win = (E > 6.4) & (E < 6.95)
fig, ax = plt.subplots(figsize=(5.4, 3.1))
for (T, (E_, du, sg, sn)), col, ls in zip(tabs.items(), (C[0], C[1], C[2]), ('-', '--', '-.')):
    ax.semilogy(E_[win], sg[win], ls, color=col, label=f'T = {T} K')
ax.set_xlabel('E [eV]'); ax.set_ylabel('σ_γ(E) [b]')
ax.set_title('U-238 6.67 eV capture resonance: Doppler broadening')
ax.legend()
save(fig, 'res_xs')
# collision density dip (self-shielding)
fig, ax = plt.subplots(figsize=(5.4, 3.1))
for sd_, col in ((10, C[0]), (100, C[2]), (1000, C[1])):
    p, Eg, F = resonance.p_det(sd_, 300, tab=tabs[300])
    m = (Eg > 5.5) & (Eg < 8.0)
    ax.plot(Eg[m], (F * Eg)[m] / (F * Eg)[np.argmin(abs(Eg - 8.0))], '-', color=col,
            label=f'σ_d = {sd_} b  (p = {p:.4f})')
ax.set_xlabel('E [eV]'); ax.set_ylabel('E·F(E), normalised at 8 eV')
ax.set_title('Self-shielding: collision density in the resonance (300 K)')
ax.legend(fontsize=7)
save(fig, 'res_flux')
# p table (Fortran MC 10^6 histories) and figure
RES['p'] = []
for T in (0, 300, 1000):
    for sd_ in (10, 30, 100, 300, 1000, 3000):
        o, t = run('res/resonance', sd_, T, 1000000)
        g = lambda key: float(o.split(key)[1].split()[0])
        RES['p'].append(dict(T=T, sd=sd_, mc=g('p_MC ='), mc_sd=g('+/-'), det=g('p_det ='),
                             nr=g('p_NR ='), wr=g('p_WR ='), Inr=g('I_NR =')))
o_f, _ = run('res/resonance', 100, 300, 100000)
o_p = subprocess.run(['python3', B + 'res/resonance.py', '100', '300', '100000'], capture_output=True, text=True).stdout
RES['res_identity'] = (o_f.split('p_MC =')[1].split()[0], o_p.split('p_MC =')[1].split()[0])
fig, ax = plt.subplots(figsize=(5.6, 3.2))
rows = [r for r in RES['p'] if r['T'] == 300]
sds = [r['sd'] for r in rows]
ax.semilogx(sds, [1 - r['det'] for r in rows], '-', color=INK2, lw=1.2, label='deterministic slowing-down')
ax.errorbar(sds, [1 - r['mc'] for r in rows], yerr=[r['mc_sd'] for r in rows], fmt='o', color=C[0], label='Monte Carlo')
ax.semilogx(sds, [1 - r['nr'] for r in rows], 's--', color=C[1], label='NR approximation')
ax.semilogx(sds, [1 - r['wr'] for r in rows], '^:', color=C[2], label='WR (infinite mass)')
ax.set_yscale('log'); ax.set_xlabel('dilution σ_d [b per U atom]'); ax.set_ylabel('absorption probability 1 − p')
ax.set_title('Resonance absorption at 300 K: four methods'); ax.legend(fontsize=7)
save(fig, 'res_p')
# Bondarenko self-shielded group capture cross section (4-10 eV group, NR weighting)
fig, ax = plt.subplots(figsize=(5.4, 3.1))
sdg = np.logspace(0, 5, 26)
RES['bondarenko'] = {}
for (T, (E_, du, sg, sn)), col, mk in zip(tabs.items(), (C[0], C[1], C[2]), ('o', 's', '^')):
    g = (E_ >= 4.0) & (E_ <= 10.0)
    vals = []
    for s in sdg:
        phi = 1.0 / (E_[g] * (sg[g] + sn[g] + resonance.SIGP + s))
        vals.append(float(np.sum(sg[g] * phi * E_[g]) / np.sum(phi * E_[g])))     # du weights: dE = E du
    ax.loglog(sdg, vals, mk + '-', color=col, ms=3, label=f'T = {T} K')
    RES['bondarenko'][T] = (vals[0], vals[-1])
ax.set_xlabel('background σ_0 [b]'); ax.set_ylabel('group σ_γ [b] (4–10 eV)')
ax.set_title('Bondarenko self-shielding factor curve'); ax.legend()
save(fig, 'res_bondarenko')

# =============================================================== Chapter 5: iterations
RES['wielandt'] = []
for a in (10, 30, 100):
    o, _ = run('iter/iter_demo', 'wielandt', a, 0.05)
    lam, _ = diff1d.spectrum('slab', a, 2.70, 300, 2) if diff1d.set_material('Ua') else (None, None)
    RES['wielandt'].append(dict(a=a, DR=float(lam[1] / lam[0]),
                                power=int(o.split('iterations =')[1].split()[0]),
                                wiel=int(o.split('iterations =')[2].split()[0]),
                                k=float(o.split('k =')[1].split()[0])))
res100 = iter_demo.wielandt(100, 0.05)
fig, ax = plt.subplots(figsize=(5.2, 3.1))
for key, col, lab in (('power', C[0], 'power iteration'), ('wielandt', C[1], 'Wielandt, k_e = k + 0.05')):
    ax.semilogy(range(1, len(res100[key][2]) + 1), res100[key][2], 'o-', ms=2.5, color=col, label=lab)
ax.set_xlabel('outer iteration'); ax.set_ylabel('|k⁽ⁿ⁾ − k⁽ⁿ⁻¹⁾|')
ax.set_title(f'Ua slab a = 100 cm, dominance ratio {RES["wielandt"][2]["DR"]:.3f}'); ax.legend()
save(fig, 'iter_wielandt')
RES['krylov'] = []
for c_ in (0.9, 0.99, 0.999):
    og, _ = run('iter/iter_demo', 'gmres', 100, c_, 8, 1000, 20)
    od, _ = run('det/sn_slab', 'fixed', 100, c_, 8, 1000, 'dsa')
    RES['krylov'].append(dict(c=c_, si=int(og.split('SI sweeps =')[1].split()[0]),
                              si_phi=float(og.split('phi(mid) =')[1].split()[0]),
                              gm=int(og.split('sweeps =')[2].split()[0]),
                              gm_phi=float(og.split('phi(mid) =')[2].split()[0]),
                              dsa=int(od.split('iterations=')[1].split()[0])))
deltas = [0.1, 0.2, 0.5, 1, 2, 3, 4, 6, 8]
taus, accs = [], []
for d in deltas:
    o, _ = run('iter/iter_demo', 'autocorr', 0.9, d, 200000)
    taus.append(float(o.split('tau_int =')[1].split()[0])); accs.append(float(o.split('acceptance =')[1].split()[0]))
RES['autocorr'] = dict(delta=deltas, tau=taus, acc=accs)
fig, ax = plt.subplots(figsize=(5.2, 3.1))
ax.loglog(deltas, taus, 'o-', color=C[0], label='τ_int (Sokal window)')
for d, t_, a_ in zip(deltas, taus, accs):
    ax.annotate(f'{a_:.2f}', (d, t_), textcoords='offset points', xytext=(0, 6), fontsize=6.5, color=INK2, ha='center')
ax.set_xlabel('Metropolis step δ [bohr]'); ax.set_ylabel('integrated autocorrelation time')
ax.set_title('VMC chain: τ_int vs step (labels: acceptance ratio)'); ax.legend()
save(fig, 'iter_autocorr')

# =============================================================== Chapter 6: convergence
cases = [(2.0, 0.0, 1000, 1000, math.exp(-2.0), 'analog'), (2.0, 0.9, 1000, 1000, 0.356501, 'analog'),
         (5.0, 0.9, 1000, 1000, 0.076650, 'analog'), (5.0, 0.9, 1000, 1000, 0.076650, 'implicit'),
         (10.0, 0.0, 2000, 1000, math.exp(-10.0), 'analog')]
RES['coverage'] = []
for T, c_, N_, R_, ref, gm in cases:
    o, _ = run('conv/conv_demo', 'coverage', T, c_, N_, R_, repr(ref), gm)
    g = lambda key: float(o.split(key)[1].split()[0])
    RES['coverage'].append(dict(T=T, c=c_, N=N_, R=R_, mode=gm, p1=g('P(|err|<1s) ='), p2=g('P(|err|<2s) ='),
                                rel=g('mean rel.err ='), vov=g('mean VOV ='), zero=g('zero-score replicas =')))
exact, rows = conv_demo.stability(4.0, 0.5)
fig, ax = plt.subplots(figsize=(5.4, 3.2))
nx = [r[0] for r in rows]
for k, lab, col, mk in ((2, 'explicit Euler', C[1], 'o'), (3, 'implicit (step)', C[2], '^'), (4, 'diamond difference', C[0], 's')):
    ax.loglog(nx, [abs(r[k] - exact) / exact + 1e-16 for r in rows], mk + '-', color=col, label=lab)
ax.axvspan(0.8, 4.0, color='#fde2cf', alpha=0.6, lw=0)
ax.text(1.0, 2e-3, 'τ/μ ≥ 2:\nexplicit unstable', fontsize=7, color=INK2)
ax.set_xlabel('cells across the slab'); ax.set_ylabel('relative error of exit flux')
ax.set_title('Lax equivalence: consistency + stability ⇒ convergence'); ax.legend(fontsize=7)
save(fig, 'conv_lax')
RES['lax'] = rows
# grid convergence index for S_N (Roache) from Chapter 2 data
d = json.load(open(os.path.join(_LEC, 'out/det_results.json')))['sn_spatial']
k1, k2, k3 = d['k'][-1], d['k'][-2], d['k'][-3]
p_ = math.log(abs(k3 - k2) / abs(k2 - k1)) / math.log(2)
gci = 1.25 * abs((k1 - k2) / k1) / (2 ** p_ - 1)
RES['gci'] = dict(k_fine=k1, p=p_, gci=gci)
json.dump(RES, open(os.path.join(_LEC, 'out/new_results.json'), 'w'), indent=1, default=float)
print(json.dumps(RES, indent=1, default=float)[:6000])
