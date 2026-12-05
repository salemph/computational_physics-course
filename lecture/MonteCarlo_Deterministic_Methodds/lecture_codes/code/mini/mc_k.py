# mc_k.py -- Monte Carlo k-eigenvalue of a bare slab.   Memory hook: FLY - HIT - CHOOSE - SCORE
import numpy as np
nu, sf, sc, ss = 2.70, 0.065280, 0.013056, 0.248064       # Ua one-group data (Sood et al.)
st, a = sf + sc + ss, 2.872934                              # critical half-thickness -> exact k = 1
rng = np.random.default_rng(1)
N, inactive, active = 4000, 20, 100
bank, k, ks = rng.uniform(-a, a, N), 1.0, []
for g in range(inactive + active):                          # generations = power iteration
    new, score = [], 0.0
    for x in bank:
        mu = 2*rng.random() - 1                             # isotropic birth
        while True:
            x += mu * (-np.log(rng.random()) / st)          # FLY  s = -ln(xi)/Sigma_t
            if abs(x) > a: break                            #      leaked
            score += nu*sf/st                               # SCORE (collision estimator)
            r = rng.random()*st                             # HIT
            if r < ss: mu = 2*rng.random() - 1; continue    # CHOOSE: scatter
            if r < ss + sf: new += [x]*int(nu/k + rng.random())   # fission -> bank
            break                                           #         capture or fission ends
    k = score / len(bank); bank = rng.choice(new, N)        # next generation, N sites
    if g >= inactive: ks.append(k)
print(f"k = {np.mean(ks):.5f} +- {np.std(ks)/np.sqrt(active):.5f}   (exact 1)")
