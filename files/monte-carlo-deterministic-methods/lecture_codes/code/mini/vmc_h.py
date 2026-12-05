# vmc_h.py -- variational Monte Carlo for hydrogen, psi = exp(-alpha r).  Hook: STEP - TEST - ACCEPT - AVERAGE
import numpy as np
rng = np.random.default_rng(1)
def vmc(alpha, steps=100_000, delta=2.0):
    r, E = np.array([1.0, 0.0, 0.0]), np.empty(steps)
    for n in range(steps):
        rn = r + delta*(rng.random(3) - 0.5)                     # STEP
        ratio = np.exp(-2*alpha*(np.linalg.norm(rn) - np.linalg.norm(r)))   # TEST |psi'|^2/|psi|^2
        if rng.random() < ratio: r = rn                          # ACCEPT
        E[n] = -alpha**2/2 + (alpha - 1)/np.linalg.norm(r)       # local energy E_L
    blocks = E[5000:].reshape(95, -1).mean(axis=1)               # AVERAGE with blocking
    return blocks.mean(), blocks.std()/np.sqrt(len(blocks))
for alpha in (0.8, 1.0, 1.2):
    E, dE = vmc(alpha)
    print(f"alpha={alpha:.1f}  E={E:.4f} +- {dE:.4f}   exact {alpha**2/2 - alpha:.4f}")
