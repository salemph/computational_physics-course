#!/usr/bin/env python3
"""det_studies.py -- runs every deterministic study of Chapter 2 and the comparison
studies of Chapter 4; writes figures and results."""
import json
import math
import subprocess
import sys
import os
_LEC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # lecture_codes/ (portable, no absolute paths)
import time
sys.path.insert(0, os.path.join(_LEC, 'code'))
sys.path.insert(0, os.path.join(_LEC, 'code/det'))
import numpy as np
from plotstyle import plt, C, MK, INK2, save
import diff1d, cp_slab, fd_hydrogen, numerov_h, sn_slab

DET = os.path.join(_LEC, 'code/det/')
MCD = os.path.join(_LEC, 'code/mc/')
RES = {}


def run(prog, *args, d=DET):
    t0 = time.time()
    out = subprocess.run([d + prog] + [str(a) for a in args], capture_output=True, text=True).stdout
    return out, time.time() - t0


def kof(out):
    return float(out.split('k_eff =')[1].split()[0])


# 1. S_N angular convergence: Gauss-Legendre vs double-Gauss ------------------------------
Nset = [2, 4, 8, 16, 32, 64, 128]
gl, dg = [], []
for N in Nset:
    gl.append(abs(kof(run('sn_slab', 'keff', 2.256751, N, 1600, 'gl', 'PUb')[0]) - 1))
    if N >= 4:
        dg.append(abs(kof(run('sn_slab', 'keff', 2.256751, N, 1600, 'dgl', 'PUb')[0]) - 1))
pg = np.polyfit(np.log(Nset[2:]), np.log(gl[2:]), 1)[0]
fig, ax = plt.subplots(figsize=(5.0, 3.2))
ax.loglog(Nset, gl, 'o-', color=C[0], label=f'Gauss–Legendre (slope {pg:.2f})')
ax.loglog(Nset[1:], dg, 's-', color=C[1], label='double-Gauss')
ax.set_xlabel('quadrature order N'); ax.set_ylabel(r'$|k_{S_N}-1|$')
ax.set_title('PUb-1-0-SL: angular convergence of S_N (1600 cells)'); ax.legend()
save(fig, 'sn_angular')
RES['sn_angular'] = dict(N=Nset, gl=gl, dgl=dg, gl_slope=float(pg))

# 2. S_N spatial convergence (diamond difference) -----------------------------------------
nxs = [5, 10, 20, 40, 80, 160, 320, 640]
ks = [kof(run('sn_slab', 'keff', 2.872934, 16, nx, 'dgl', 'Ua')[0]) for nx in nxs]
diffs = [abs(ks[i + 1] - ks[i]) for i in range(len(ks) - 1)]
p_obs = [math.log2(diffs[i] / diffs[i + 1]) for i in range(len(diffs) - 1)]
k_rich = ks[-1] + (ks[-1] - ks[-2]) / 3.0
h = [2.872934 / n for n in nxs]
fig, ax = plt.subplots(figsize=(5.0, 3.2))
ax.loglog(h, [abs(k - k_rich) for k in ks], 'o-', color=C[0], label='|k(h) − k_Richardson|')
ax.loglog(h, abs(ks[0] - k_rich) * (np.array(h) / h[0]) ** 2, ':', color=INK2, label='theory  O(h²)')
ax.set_xlabel('cell width h [cm]'); ax.set_ylabel('discretisation error in k')
ax.set_title('Ua-1-0-SL, S16 double-Gauss, diamond difference'); ax.legend()
save(fig, 'sn_spatial')
RES['sn_spatial'] = dict(nx=nxs, k=ks, p_obs=p_obs, k_rich=k_rich)

# flux ratios vs Sood Table 8 (PUb-1-0-SL)
out, _ = run('sn_slab', 'keff', 2.256751, 32, 1600, 'dgl', 'PUb')
RES['flux_ratios'] = dict(sn=[float(v) for v in out.split(':')[-1].split()],
                          sood=[0.9701734, 0.8810540, 0.7318131, 0.4902592])

# 3. source iteration vs DSA: spectral radius vs c ---------------------------------------
cs = [0.5, 0.8, 0.9, 0.95, 0.99, 0.999]
si_r, si_it, ds_r, ds_it = [], [], [], []
for c in cs:
    o, _ = run('sn_slab', 'fixed', 200, c, 8, 2000)
    si_it.append(int(o.split('iterations=')[1].split()[0])); si_r.append(float(o.split('~')[1].split()[0]))
    o, _ = run('sn_slab', 'fixed', 200, c, 8, 2000, 'dsa')
    ds_it.append(int(o.split('iterations=')[1].split()[0])); ds_r.append(float(o.split('~')[1].split()[0]))
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0))
cc = np.linspace(0.45, 1.0, 50)
axs[0].plot(cs, si_r, 'o', color=C[0], label='SI measured'); axs[0].plot(cc, cc, '-', color=C[0], lw=1, label='SI theory  ρ = c')
lam_ = np.linspace(1e-5, 60, 200001); A_ = np.arctan(lam_) / lam_
rho_dsa = [np.abs(c_ * A_ - c_ * (1 - c_ * A_) / (lam_ ** 2 / 3 + 1 - c_)).max() for c_ in cc]
axs[0].plot(cs, ds_r, 's', color=C[1], label='DSA measured'); axs[0].plot(cc, rho_dsa, '-', color=C[1], lw=1, label='DSA theory, Eq. (2.10)')
axs[0].set_xlabel('scattering ratio c'); axs[0].set_ylabel('spectral radius ρ'); axs[0].legend(fontsize=7)
axs[1].semilogy(cs, si_it, 'o-', color=C[0], label='source iteration')
axs[1].semilogy(cs, ds_it, 's-', color=C[1], label='SI + DSA')
axs[1].set_xlabel('scattering ratio c'); axs[1].set_ylabel('iterations to 1e-8'); axs[1].legend()
fig.suptitle('200-mfp slab, S8, Δx = 0.1 mfp: Fourier theory vs measurement', fontsize=10)
save(fig, 'sn_dsa')
RES['dsa'] = dict(c=cs, si_rho=si_r, si_it=si_it, dsa_rho=ds_r, dsa_it=ds_it)
# DSA degradation with optically thick cells (inconsistent discretisation)
thick = []
for dx in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0]:
    nx = int(400 / dx)
    o, _ = run('sn_slab', 'fixed', 400, 0.999, 8, nx, 'dsa')
    thick.append(dict(dx=dx, it=int(o.split('iterations=')[1].split()[0]), rho=float(o.split('~')[1].split()[0])))
RES['dsa_thick'] = thick
print('dsa thick', thick)

# 4. negative angular flux of diamond difference (pure absorber, thick cells) -------------
mu = 0.2133  # a small S8 Gauss ordinate region
taus = np.linspace(0, 3, 301)
ratio = (1 - taus / (2 * mu)) / (1 + taus / (2 * mu))
fig, ax = plt.subplots(figsize=(5.0, 3.1))
ax.plot(taus, np.exp(-taus / mu), '-', color=C[0], label=r'exact  $e^{-\tau/\mu}$')
ax.plot(taus, ratio, '--', color=C[1], label=r'diamond difference  $(1-\tau/2\mu)/(1+\tau/2\mu)$')
ax.axhline(0, color=INK2, lw=0.8); ax.axvline(2 * mu, color=INK2, ls=':', lw=1)
ax.text(2 * mu + 0.05, 0.6, r'$\tau = 2\mu$', color=INK2)
ax.set_xlabel(r'cell optical thickness  $\tau=\Sigma_t\Delta x$'); ax.set_ylabel(r'$\psi_{out}/\psi_{in}$')
ax.set_title(f'Pitfall: negative DD fluxes (μ = {mu})'); ax.legend()
save(fig, 'sn_negative')

# 5. ray effects: 2-D S_N in a pure absorber with a small central source -------------------
def sn2d(nphi, npol=2, n=81, L=20.0, sig=0.05):
    dx = L / n
    xm = (np.arange(n) + 0.5) * dx - L / 2
    q = np.zeros((n, n))
    src = (np.abs(xm)[:, None] < 0.75) & (np.abs(xm)[None, :] < 0.75)
    q[src] = 1.0
    pm, pw = np.polynomial.legendre.leggauss(2 * npol)
    pm, pw = pm[npol:], pw[npol:]                       # polar cosines in (0,1)
    phi = np.zeros((n, n))
    for xi_, wp in zip(pm, pw):
        st = math.sqrt(1 - xi_ ** 2)
        for k in range(4 * nphi):
            om = (k + 0.5) * 2 * math.pi / (4 * nphi)
            mx, my = st * math.cos(om), st * math.sin(om)
            w = wp * (2 * math.pi / (4 * nphi)) * 2          # both hemispheres (z-symmetry)
            ix = range(n) if mx > 0 else range(n - 1, -1, -1)
            iy = list(range(n)) if my > 0 else list(range(n - 1, -1, -1))
            ax_, ay_ = 2 * abs(mx) / dx, 2 * abs(my) / dx
            psx = np.zeros(n)                                  # incoming x-face flux per row
            psy = np.zeros(n)                                  # incoming y-face flux per column
            for i in ix:
                for j in iy:
                    pc = (q[i, j] / (4 * math.pi) + ax_ * psx[j] + ay_ * psy[i]) / (sig + ax_ + ay_)
                    psx[j] = 2 * pc - psx[j]
                    psy[i] = 2 * pc - psy[i]
                    phi[i, j] += w * pc
    return xm, phi

maps = {}
for nphi in (2, 12):
    xm, phi = sn2d(nphi)
    maps[nphi] = phi
fig, axs = plt.subplots(1, 3, figsize=(8.6, 2.9))
for a_, nphi in zip(axs[:2], (2, 12)):
    im = a_.imshow(np.log10(maps[nphi].T + 1e-12), origin='lower', extent=[-10, 10, -10, 10],
                   cmap='Blues', vmin=-4.5, vmax=-1)
    a_.set_title(f'{4 * nphi * 2 * 2} directions'); a_.grid(False); a_.set_xlabel('x [cm]')
axs[0].set_ylabel('y [cm]')
th = np.linspace(0, 2 * np.pi, 361)
for nphi, col, mk in ((2, C[0], '-'), (12, C[1], '--')):
    phi = maps[nphi]
    vals = []
    for t in th:
        x, y = 7 * math.cos(t), 7 * math.sin(t)
        i, j = int((x + 10) / (20 / 81)), int((y + 10) / (20 / 81))
        vals.append(phi[i, j])
    vals = np.array(vals)
    axs[2].plot(np.degrees(th), vals / vals.mean(), mk, color=col, lw=1.4,
                label=f'{4 * nphi * 2 * 2} directions')
axs[2].axhline(1, color=INK2, ls=':', lw=1)
axs[2].set_xlabel('angle on circle r = 7 cm [deg]'); axs[2].set_ylabel(r'$\phi/\bar\phi$'); axs[2].legend(loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=2)
fig.suptitle('Pitfall: ray effects (log10 scalar flux, pure absorber Σ = 0.05 cm⁻¹)', fontsize=10)
save(fig, 'sn_ray_effects')

# 6. diffusion: mesh convergence and eigen-spectrum ----------------------------------------
diff1d.set_material('Ua')
ke, B = diff1d.exact('slab', 2.872934, 2.70)
errs = []
cells = [10, 20, 40, 80, 160, 320]
for nx in cells:
    k, _, _ = diff1d.power('slab', 2.872934, 2.70, nx)
    errs.append(abs(k - ke))
pd = np.polyfit(np.log(cells), np.log(errs), 1)[0]
lam, vec = diff1d.spectrum('slab', 2.872934 * 6, 2.70, 300, 4)   # larger slab: visible modes
xs = (np.arange(300) + 0.5) * 2.872934 * 6 / 300
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0))
axs[0].loglog(cells, errs, 'o-', color=C[0], label=f'|k_FV − k_exact|  (slope {pd:.2f})')
axs[0].loglog(cells, errs[0] * (np.array(cells) / cells[0]) ** -2.0, ':', color=INK2, label='O(h²)')
axs[0].set_xlabel('cells'); axs[0].set_ylabel('error in k (diffusion model)'); axs[0].legend()
for m in range(3):
    v = vec[:, m] / np.max(np.abs(vec[:, m]))
    if v[0] < 0:
        v = -v
    axs[1].plot(xs, v, ['-', '--', '-.'][m], color=C[m], label=f'mode {m}: k = {lam[m]:.4f}')
axs[1].axhline(0, color=INK2, lw=0.6)
axs[1].set_xlabel('x [cm]  (half-slab, symmetry at 0)'); axs[1].set_ylabel('eigenfunction'); axs[1].legend(fontsize=7)
fig.suptitle('One-group diffusion: convergence and eigenfunctions cos(B_n x)', fontsize=10)
save(fig, 'diff_modes')
RES['diffusion'] = dict(slope=float(pd), k_exact=ke, B=B, modes=[float(v) for v in lam],
                        dominance=float(lam[1] / lam[0]))

# 7. method comparison table (4 Sood problems) ---------------------------------------------
comp = []
for geom, size, mat, lab in [('slab', 2.256751, 'PUb', 'PUb-1-0-SL'), ('sphere', 6.082547, 'PUb', 'PUb-1-0-SP'),
                             ('slab', 2.872934, 'Ua', 'Ua-1-0-SL'), ('sphere', 7.428998, 'Ua', 'Ua-1-0-SP')]:
    row = dict(case=lab)
    o, _ = run('diff1d', geom, size, mat, 800)
    row['diffusion'] = float(o.split('k_FV =')[1].split()[0])
    if geom == 'slab':
        row['sn'] = kof(run('sn_slab', 'keff', size, 32, 1600, 'dgl', mat)[0])
        row['cp'] = float(cp_slab.keff(size, mat, 400)[0])
    comp.append(row)
RES['compare'] = comp

# 8. hydrogen FD: order of accuracy, eigenfunctions, box pitfall ---------------------------
Ns = [125, 250, 500, 1000, 2000, 4000]
eh = {1: [], 2: [], 3: []}
hs = []
for N in Ns:
    r, hh, E, U = fd_hydrogen.solve(0, 40.0, N, 3)
    hs.append(hh)
    for n in (1, 2, 3):
        eh[n].append(abs(E[n - 1] + 0.5 / n ** 2))
ph = np.polyfit(np.log(hs[2:]), np.log(eh[1][2:]), 1)[0]
r, hh, E, U = fd_hydrogen.solve(0, 40.0, 2000, 3)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0))
for n in (1, 2, 3):
    axs[0].loglog(hs, eh[n], MK[n - 1] + '-', color=C[n - 1], label=f'n = {n}')
axs[0].loglog(hs, eh[1][0] * (np.array(hs) / hs[0]) ** 2, ':', color=INK2, label='O(h²)')
axs[0].set_xlabel('h [bohr]'); axs[0].set_ylabel('|E_FD − E_exact|  [hartree]'); axs[0].legend()
for n in (1, 2, 3):
    axs[1].plot(r, U[:, n - 1], '-', color=C[n - 1], lw=1.6, label=f'u_{n}0 (FD)')
    axs[1].plot(r[::60], fd_hydrogen.u_exact(n, 0, r[::60]), MK[n - 1], color=C[n - 1], ms=3.5,
                mfc='none', label=f'exact' if n == 1 else None)
axs[1].set_xlim(0, 25); axs[1].set_xlabel('r [bohr]'); axs[1].set_ylabel('u(r) = rR(r)'); axs[1].legend(fontsize=7)
fig.suptitle(f'Hydrogen by finite differences (observed order {ph:.2f})', fontsize=10)
save(fig, 'h_fd')
box = []
for Rm in (10, 20, 40, 80):
    r, hh, E, U = fd_hydrogen.solve(0, Rm, int(Rm / 0.02), 4)
    box.append(dict(R=Rm, E=[float(e) for e in E]))
RES['hydrogen'] = dict(order=float(ph), h=hs, err={str(k): v for k, v in eh.items()}, box=box)

# Numerov (Appendix B): naive vs series start
Nn = [750, 1500, 3000, 6000, 12000]
nv, sr = [], []
for N in Nn:
    nv.append(abs(numerov_h.eigen(1, 0, 60, N, 'naive') + 0.5))
    sr.append(abs(numerov_h.eigen(1, 0, 60, N) + 0.5))
hN = [60 / N for N in Nn]
p_nv = np.polyfit(np.log(hN), np.log(nv), 1)[0]; p_sr = np.polyfit(np.log(hN), np.log(sr), 1)[0]
fig, ax = plt.subplots(figsize=(5.0, 3.1))
ax.loglog(hN, nv, 'o-', color=C[0], label=f'naive start (slope {p_nv:.2f})')
ax.loglog(hN, sr, 's-', color=C[1], label=f'series start (slope {p_sr:.2f})')
ax.loglog(hN, sr[0] * (np.array(hN) / hN[0]) ** 4, ':', color=INK2, label='O(h⁴)')
ax.set_xlabel('h [bohr]'); ax.set_ylabel('|E_1 − (−1/2)|'); ax.legend()
ax.set_title('Numerov for hydrogen 1s: the Coulomb singularity')
save(fig, 'h_numerov')
RES['numerov'] = dict(h=hN, naive=nv, series=sr, p_naive=float(p_nv), p_series=float(p_sr))

# 9. cost vs accuracy: MC vs S_N for Ua-1-0-SL (Fortran timings) ---------------------------
mc_pts = []
for N in (1000, 4000, 16000, 64000):
    o, t = run('mc_keff', 'slab', 2.872934, 'Ua', N, 50, 200, d=MCD)
    sd = float(o.split('+/-')[1].split()[0])
    mc_pts.append(dict(N=N, sd=sd, time=t))
sn_pts = []
for N, nx in ((4, 20), (8, 40), (8, 80), (16, 160), (16, 320), (32, 640)):
    t0 = time.time()
    for _ in range(5):
        o, _ = run('sn_slab', 'keff', 2.872934, N, nx, 'dgl', 'Ua')
    t = (time.time() - t0) / 5
    sn_pts.append(dict(N=N, nx=nx, err=abs(kof(o) - 1), time=t))
fig, ax = plt.subplots(figsize=(5.0, 3.2))
ax.loglog([p['time'] for p in mc_pts], [p['sd'] for p in mc_pts], 'o-', color=C[0], label='Monte Carlo: 1σ')
ax.loglog([p['time'] for p in sn_pts], [p['err'] for p in sn_pts], 's-', color=C[1], label='S_N (DG, DD): |k − 1|')
ax.set_xlabel('wall time [s] (incl. process start-up)'); ax.set_ylabel('error in k')
ax.set_title('Cost vs accuracy, Ua-1-0-SL (one group, 1-D)'); ax.legend()
save(fig, 'cmp_cost')
RES['cost'] = dict(mc=mc_pts, sn=sn_pts)

json.dump(RES, open(os.path.join(_LEC, 'out/det_results.json'), 'w'), indent=1)
print(json.dumps(RES, indent=1)[:4000])
