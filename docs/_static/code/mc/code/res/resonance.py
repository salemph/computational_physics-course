#!/usr/bin/env python3
"""resonance.py -- resonance absorption in an infinite homogeneous H + U-238 mixture (Chapter 4).

One single-level Breit-Wigner (SLBW) capture resonance of U-238 at E0 = 6.674 eV, Doppler
broadened with the psi function (Duderstadt & Hamilton 1976, Ch. 8 Sec. II):
    sigma_g(E)   = sigma0 (Gamma_g/Gamma) sqrt(E0/E) psi(x, xi)
    sigma_n,r(E) = sigma0 (Gamma_n/Gamma) psi(x, xi)           (interference term neglected)
    psi(x, xi)   = xi/(2 sqrt(pi)) Int exp(-xi^2 (x-y)^2/4) / (1+y^2) dy,
    x = 2(E-E0)/Gamma,  xi = Gamma/Delta,  Delta = sqrt(4 E0 kT / A).
Moderator: hydrogen (alpha = 0), dilution sigma_d = N_H sigma_H / N_U barns per U atom.
Source: 1 neutron at E_s = 50 eV; "escaped" = slowed below E_c = 4 eV.

Three ways to obtain the resonance escape probability p:
  mc   : analog Monte Carlo slowing down (collision by collision)
  det  : deterministic solution of the slowing-down integral equation on a fine energy grid,
         marched downwards in energy (a recurrence: each F_i uses only higher energies)
  nr/wr: narrow-resonance and wide-resonance (infinite-mass) approximations
usage: python3 resonance.py 100 300 200000      (sigma_d [b], T [K], MC histories)
"""
import math
import sys
import os
_LEC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # lecture_codes/ (portable, no absolute paths)
import numpy as np
sys.path.insert(0, os.path.join(_LEC, 'code/mc'))
from rng import LCG48

# ---- resonance data (U-238, 6.67 eV)  [VERIFY against an evaluated file, e.g. ENDF/B-VIII.0]
E0, GN, GG, A, SIGP = 6.674, 1.476e-3, 23.0e-3, 238.0508, 10.6
GAM = GN + GG
SIG0 = 2.6056e6 * ((A + 1) / A) ** 2 * (GN / GAM) / E0       # peak total resonance xs, barns
KB = 8.617333e-5
ES, EC, NE = 50.0, 4.0, 25001
ALPHA = ((A - 1) / (A + 1)) ** 2


def psi(x, xi):
    """Doppler-broadened line shape; xi = inf (T = 0) -> Lorentzian."""
    if xi is None:
        return 1.0 / (1.0 + x * x)
    if abs(x) > 200.0:
        return 1.0 / (1.0 + x * x)
    W = 12.0 / xi
    y = np.linspace(x - W, x + W, 4001)
    f = np.exp(-xi * xi * (x - y) ** 2 / 4.0) / (1.0 + y * y)
    return xi / (2.0 * math.sqrt(math.pi)) * float(np.sum((f[1:] + f[:-1]) * 0.5) * (y[1] - y[0]))


def xs_table(T):
    """Cross-section table on a logarithmic energy grid E_i = ES exp(-i du), i = 0..NE-1."""
    du = math.log(ES / EC) / (NE - 1)
    E = ES * np.exp(-du * np.arange(NE))
    xi = None if T == 0 else GAM / math.sqrt(4.0 * E0 * KB * T / A)
    ps = np.array([psi(2.0 * (e - E0) / GAM, xi) for e in E])
    sg = SIG0 * (GG / GAM) * np.sqrt(E0 / E) * ps
    sn = SIG0 * (GN / GAM) * ps
    return E, du, sg, sn


def interp(tab, E, du):
    t = math.log(ES / E) / du
    i = min(int(t), NE - 2)
    f = t - i
    return tab[i] + f * (tab[i + 1] - tab[i])


def p_mc(sd, T, N, seed=97531, tab=None):
    E_, du, sg, sn = tab if tab is not None else xs_table(T)
    sgl, snl = sg.tolist(), sn.tolist()
    r = LCG48(seed)
    esc = 0
    for _ in range(N):
        E = ES
        while True:
            g = interp(sgl, E, du)
            su = SIGP + interp(snl, E, du)
            st = g + su + sd
            xi1 = r.next()
            if xi1 < g / st:
                break                                   # captured in the resonance
            if xi1 < (g + su) / st:
                E *= ALPHA + (1.0 - ALPHA) * r.next()   # elastic scatter on U-238
            else:
                E *= r.next()                           # elastic scatter on hydrogen
            if E < EC:
                esc += 1
                break
    p = esc / N
    return p, math.sqrt(p * (1 - p) / N)


def p_det(sd, T, tab=None):
    """March F(E) (collision density per unit energy) down the grid with the trapezoid rule."""
    E, du, sg, sn = tab if tab is not None else xs_table(T)
    su = SIGP + sn
    st = sg + su + sd
    cH, cU, cg = sd / st, su / st, sg / st
    gH = np.zeros(NE); gU = np.zeros(NE); F = np.zeros(NE)
    CH = np.zeros(NE); CU = np.zeros(NE)              # cumulative integrals from ES downward
    shift = math.log(1.0 / ALPHA) / du                # index offset of E/alpha
    A_abs = cg[0]                                     # first collision at ES captured
    for i in range(1, NE):
        w = E[i - 1] - E[i]
        # source: first collisions at ES scatter into [0, ES) (H) or [alpha ES, ES) (U)
        S1 = cH[0] / ES + (cU[0] / ((1 - ALPHA) * ES) if E[i] >= ALPHA * ES else 0.0)
        accH = CH[i - 1] + 0.5 * w * gH[i - 1]
        top = i - shift                                # fractional index of E_i/alpha
        if top <= 0:
            CUtop = 0.0
        else:
            j = int(top); f = top - j
            CUtop = CU[j] + f * (CU[j + 1] - CU[j]) if j + 1 < i else CU[j]
        accU = CU[i - 1] + 0.5 * w * gU[i - 1] - CUtop
        denom = 1.0 - 0.5 * w * (cH[i] + cU[i] / (1 - ALPHA)) / E[i]
        F[i] = (S1 + accH + accU / (1 - ALPHA)) / denom
        gH[i] = cH[i] * F[i] / E[i]
        gU[i] = cU[i] * F[i] / E[i]
        CH[i] = CH[i - 1] + 0.5 * w * (gH[i - 1] + gH[i])
        CU[i] = CU[i - 1] + 0.5 * w * (gU[i - 1] + gU[i])
    a = cg * F
    A_abs += float(np.sum(0.5 * (a[1:] + a[:-1]) * (E[:-1] - E[1:])))
    return 1.0 - A_abs, E, F


def p_nr_wr(sd, T, tab=None):
    E, du, sg, sn = tab if tab is not None else xs_table(T)
    sb = sd + SIGP
    xiU = 1.0 + ALPHA * math.log(ALPHA) / (1.0 - ALPHA)
    fnr = sg * sb / (sg + sn + sb)
    fwr = sg * sd / (sg + sd)
    I_nr = float(np.sum(0.5 * (fnr[1:] + fnr[:-1])) * du)      # Int ... dE/E = Int ... du
    I_wr = float(np.sum(0.5 * (fwr[1:] + fwr[:-1])) * du)
    return math.exp(-I_nr / (sd + xiU * SIGP)), math.exp(-I_wr / sd), I_nr, I_wr


if __name__ == '__main__':
    DEFAULT_ARGS = '100 300 200000'   # used when no command-line arguments are given (e.g. in the browser)
    if len(sys.argv) < 2:
        sys.argv += DEFAULT_ARGS.split()
    sd, T, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    tab = xs_table(T)
    pm, sm = p_mc(sd, T, N, tab=tab)
    pd, _, _ = p_det(sd, T, tab=tab)
    pnr, pwr, Inr, Iwr = p_nr_wr(sd, T, tab=tab)
    print(f"sigma_d={sd:g} b T={T:g} K  sigma0={SIG0:.0f} b: p_MC = {pm:.5f} +/- {sm:.5f}   "
          f"p_det = {pd:.5f}   p_NR = {pnr:.5f}   p_WR = {pwr:.5f}   I_NR = {Inr:.3f} b")
