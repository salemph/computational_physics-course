#!/usr/bin/env python3
"""Concept illustrations for the lecture notes (no data: explanatory drawings)."""
import math
import sys
import os
_LEC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # lecture_codes/ (portable, no absolute paths)
sys.path.insert(0, os.path.join(_LEC, 'code'))
sys.path.insert(0, os.path.join(_LEC, 'code/mc'))
import numpy as np
import matplotlib.patches as P
from plotstyle import plt, C, INK2, save
from rng import LCG48

# 1. neutron random walks in a slab ------------------------------------------------------
def history(r, y0, T=3.0, c=0.9):
    x, y, mu, phi = 0.0, y0, 1.0, 0.0
    xs, ys, coll = [-0.6, 0.0], [y0, y0], []
    while True:
        s_ = -math.log(r.next())
        st = math.sqrt(max(0.0, 1 - mu * mu))
        xn = x + s_ * mu
        if xn >= T or xn <= 0:
            t = ((T if xn >= T else 0) - x) / mu
            xs += [x + t * mu, x + (t + 0.5) * mu]
            ys += [y + t * st * math.cos(phi), y + (t + 0.5) * st * math.cos(phi)]
            return xs, ys, coll, ('transmitted' if xn >= T else 'reflected')
        x, y = xn, y + s_ * st * math.cos(phi)
        xs.append(x); ys.append(y); coll.append((x, y))
        if r.next() > c:
            return xs, ys, coll, 'absorbed'
        mu, phi = 2 * r.next() - 1, 2 * math.pi * r.next()

want = {'transmitted': 2, 'reflected': 2, 'absorbed': 2}
chosen, r = [], LCG48(777)
k = 0
while sum(want.values()) and k < 4000:
    k += 1
    y0 = -2.3 + 0.92 * len(chosen)
    h = history(r, y0)
    if want[h[3]] > 0 and len(h[2]) >= 2 and max(abs(v - y0) for v in h[1]) < 1.0:
        want[h[3]] -= 1; chosen.append(h)
fig, ax = plt.subplots(figsize=(6.6, 3.4))
ax.add_patch(P.Rectangle((0, -3), 3, 6, color='#eef5fd', ec=C[0], lw=1.2))
ax.text(1.5, 3.15, 'slab  0 < x < 3 mfp,  c = 0.9', ha='center', fontsize=8, color=C[0])
for (xs, ys, coll, fate), col in zip(chosen, C):
    ax.plot(xs, ys, '-', color=col, lw=1.3)
    ax.plot([p[0] for p in coll], [p[1] for p in coll], 'o', color=col, ms=3.5)
    if fate == 'absorbed':
        ax.plot(xs[-1], ys[-1], 'x', color=INK2, ms=7, mew=2)
    ax.text(xs[-1] + (0.12 if fate != 'reflected' else -0.12), ys[-1], fate, fontsize=7, color=INK2,
            ha='left' if fate != 'reflected' else 'right', va='center')
ax.annotate('incident beam', xy=(-0.05, -2.3), xytext=(-1.9, -2.95), fontsize=8, color=INK2,
            arrowprops=dict(arrowstyle='->', color=INK2))
ax.plot([], [], 'o', color=INK2, ms=3.5, label='collision')
ax.plot([], [], 'x', color=INK2, ms=7, mew=2, label='absorption')
ax.legend(loc='upper left', bbox_to_anchor=(1.0, 1.0))
ax.set_xlim(-2.1, 4.8); ax.set_ylim(-3.3, 3.5); ax.set_aspect('equal'); ax.axis('off')
ax.set_title('Analog Monte Carlo: transmitted, reflected and absorbed histories')
save(fig, 'ill_random_walk')

# 2. power iteration: source shape converging over generations ---------------------------
x = np.linspace(-1, 1, 200)
fig, ax = plt.subplots(figsize=(5.4, 3.0))
s = np.exp(-((x - 0.8) / 0.12) ** 2)
for g, col in zip((0, 2, 5, 10, 30), [C[1], C[3], C[4], C[2], C[0]]):
    a1 = 0.6 ** g
    shape = np.cos(np.pi * x / 2) + a1 * 2.2 * np.sin(np.pi * x) + a1 ** 2 * 1.5 * s
    shape = np.clip(shape, 0, None); shape /= np.trapezoid(shape, x)
    ax.plot(x, shape, color=col, lw=1.8, label=f'generation {g}')
ax.set_xlabel('position x/a'); ax.set_ylabel('fission source (normalised)')
ax.set_title('Power iteration: higher modes decay as (k₁/k₀)^g')
ax.legend(fontsize=7)
save(fig, 'ill_power_iteration')

# 3. discrete ordinates: quadrature directions and the diamond-difference cell -----------
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={'width_ratios': [1, 1.25]})
a = axs[0]
mu, w = np.polynomial.legendre.leggauss(8)
for m_, w_ in zip(mu, w):
    th = math.acos(m_)
    a.annotate('', xy=(math.cos(th), math.sin(th)), xytext=(0, 0),
               arrowprops=dict(arrowstyle='->', color=C[0] if m_ > 0 else C[1], lw=1 + 6 * w_))
a.add_patch(P.Arc((0, 0), 2, 2, theta1=0, theta2=180, color=INK2, lw=0.6, ls=':'))
a.axhline(0, color=INK2, lw=0.6)
a.text(1.02, -0.12, 'μ = +1', fontsize=7, color=INK2, ha='center'); a.text(-1.02, -0.12, 'μ = −1', fontsize=7, color=INK2, ha='center')
a.set_xlim(-1.25, 1.25); a.set_ylim(-0.25, 1.15); a.set_aspect('equal'); a.axis('off')
a.set_title('S8 Gauss–Legendre directions\n(arrow width ∝ weight)', fontsize=9)
b = axs[1]
b.add_patch(P.Rectangle((0, 0), 2, 1.2, color='#eef5fd', ec=C[0], lw=1.2))
b.plot([0, 0], [0, 1.2], color=C[0], lw=2.5); b.plot([2, 2], [0, 1.2], color=C[0], lw=2.5)
b.annotate('', xy=(-0.05, 0.6), xytext=(-0.9, 0.6), arrowprops=dict(arrowstyle='->', color=C[1], lw=2))
b.annotate('', xy=(2.9, 0.6), xytext=(2.05, 0.6), arrowprops=dict(arrowstyle='->', color=C[1], lw=2))
b.text(-0.5, 0.75, r'$\psi_{i-1/2}$', ha='center', fontsize=10)
b.text(2.5, 0.75, r'$\psi_{i+1/2}$', ha='center', fontsize=10)
b.text(1.0, 0.72, r'$\psi_i=\frac{1}{2}(\psi_{i-1/2}+\psi_{i+1/2})$', ha='center', fontsize=9)
b.text(1.0, 0.35, r'$q_i,\ \Sigma_t,\ \Delta_i$', ha='center', fontsize=9, color=INK2)
b.text(1.0, -0.25, 'sweep direction (μ > 0) →', ha='center', fontsize=8, color=INK2)
b.set_xlim(-1.1, 3.1); b.set_ylim(-0.45, 1.4); b.set_aspect('equal'); b.axis('off')
b.set_title('Diamond-difference cell', fontsize=9)
save(fig, 'ill_sn')

# 4. hydrogen: Coulomb and effective potentials with levels --------------------------------
rr = np.linspace(0.05, 30, 800)
fig, ax = plt.subplots(figsize=(5.6, 3.2))
ax.plot(rr, -1 / rr, color=C[0], label='V(r) = −1/r  (l = 0)')
ax.plot(rr, -1 / rr + 1 / rr ** 2, color=C[1], ls='--', label='V_eff, l = 1')
for n in (1, 2, 3, 4):
    E = -0.5 / n ** 2
    ax.hlines(E, 0, 30, color=INK2, lw=0.8, ls=':')
    ax.text(30.3, E, f'n = {n}', va='center', fontsize=7, color=INK2)
ax.set_ylim(-0.6, 0.15); ax.set_xlim(0, 33)
ax.set_xlabel('r  [bohr]'); ax.set_ylabel('energy  [hartree]')
ax.set_title('Hydrogen: potentials and bound levels E_n = −1/(2n²)')
ax.legend(loc='center right', bbox_to_anchor=(0.97, 0.38))
save(fig, 'ill_hydrogen')

# 5. MC vs deterministic: what each discretises -------------------------------------------
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
a = axs[0]
for i in range(9):
    a.axvline(i * 0.5, color=C[0], lw=0.7)
for xx in np.arange(0.25, 4.0, 0.5):
    for m_ in mu:
        th = math.acos(m_)
        a.annotate('', xy=(xx + 0.2 * math.cos(th), 0.5 + 0.2 * math.sin(th)), xytext=(xx, 0.5),
                   arrowprops=dict(arrowstyle='->', color=C[1], lw=0.7))
a.set_xlim(-0.1, 4.1); a.set_ylim(0.2, 0.9); a.set_aspect('equal'); a.axis('off')
a.set_title('Deterministic: fixed mesh × fixed directions', fontsize=9)
b = axs[1]
r2 = LCG48(99)
for _ in range(25):
    x0, y0 = 4 * r2.next(), 0.3 + 0.5 * r2.next()
    th = 2 * math.pi * r2.next(); l = 0.15 + 0.3 * r2.next()
    b.plot([x0, x0 + l * math.cos(th)], [y0, y0 + 0.4 * l * math.sin(th)], '-', color=C[2], lw=1)
    b.plot(x0, y0, 'o', color=C[2], ms=2)
b.set_xlim(-0.1, 4.1); b.set_ylim(0.2, 0.9); b.set_aspect('equal'); b.axis('off')
b.set_title('Monte Carlo: random positions and directions', fontsize=9)
save(fig, 'ill_mc_vs_det')
print('illustrations done')
