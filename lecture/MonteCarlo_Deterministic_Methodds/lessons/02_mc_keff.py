# %% [markdown]
# # Lesson 02 — Monte Carlo criticality of a bare slab
#
# **Reference model:** one-group PUb benchmark data attributed in the course
# engine to Sood, Forster & Parsons (2003), Tables 5 and 11.
#
# This notebook is the teaching layer. The transport engine is imported
# unchanged from \`mc_keff.py\`; its random-number generator is \`rng.py\`.
#
# ## 1. Physical model
#
# A one-speed neutron population moves in a homogeneous bare slab
# \(-a < x < a\). Scattering and fission are isotropic; both boundaries are
# vacuum. The one-group eigenvalue transport equation is
#
# \[
# \mu\frac{\partial\psi}{\partial x}+\Sigma_t\psi
# =\frac{1}{2}\left(\Sigma_s+\frac{\nu\Sigma_f}{k}\right)
# \int_{-1}^{1}\psi(x,\mu')\,d\mu'.
# \]
#
# The incoming angular flux vanishes at each surface:
# \[
# \psi(-a,\mu>0)=0,\qquad \psi(a,\mu<0)=0.
# \]
#
# The material data define
# \[
# \Sigma_a=\Sigma_c+\Sigma_f,\qquad
# c=\frac{\Sigma_s+\nu\Sigma_f}{\Sigma_t},\qquad
# k_\infty=\frac{\nu\Sigma_f}{\Sigma_a}.
# \]
#
# Here \(c\) is the expected number of secondary neutrons per collision in
# this analog model, while \(k_\infty\) is the infinite-medium multiplication
# factor. Leakage reduces the multiplication in a finite bare slab.
#
# %%
import math
import matplotlib.pyplot as plt
from mc_keff import run, MATERIALS

m = MATERIALS["PUb"]
Sigma_a = m["sc"] + m["sf"]
c = (m["ss"] + m["nu"] * m["sf"]) / m["st"]
k_inf = m["nu"] * m["sf"] / Sigma_a

a_crit = 2.256751  # course benchmark half-thickness [cm]

print(f"Sigma_a       = {Sigma_a:.6f} cm^-1")
print(f"c             = {c:.6f}")
print(f"k_infinity    = {k_inf:.6f}")
print(f"a * Sigma_t   = {a_crit * m['st']:.4f} mean free paths")

# %% [markdown]
# **Interpretation.** The supplied PUb data give \(c=1.4\) and
# \(k_\infty\approx2.29\). Yet the half-thickness is only about 0.74
# total-collision mean free paths. Leakage is therefore important: this is
# a transport problem, and the diffusion approximation must be examined
# rather than assumed to be accurate.
#
# ## 2. Algorithm — power iteration on the fission source
#
# For each generation, the engine:
#
# 1. Starts from \(N\) source sites in the slab.
# 2. Samples a free-flight distance \(s=-\ln\xi/\Sigma_t\).
# 3. Records leakage if the sampled flight crosses a vacuum boundary.
# 4. At a collision, samples scattering, fission or capture.
# 5. Creates fission sites using the current estimate of \(k\).
# 6. Resamples the fission bank to \(N\) sites and repeats.
#
# The collision estimator follows from the collision density
# \(\Sigma_t\phi\):
# \[
# \nu\Sigma_f\phi
# =\frac{\nu\Sigma_f}{\Sigma_t}\,(\Sigma_t\phi).
# \]
# Thus each collision contributes \(\nu\Sigma_f/\Sigma_t\) to the
# generation estimate. The implementation and random-number consumption
# order remain in the original Python engine and its Fortran counterpart.
#
# %%
N = 2_000
n_inactive = 50
n_active = 250

k, sd, ks, Hs, flux = run(
    "slab", a_crit, "PUb",
    N=N, n_inact=n_inactive, n_act=n_active
)

print(f"k_eff = {k:.6f} +/- {sd:.6f}")
print("Reference criticality target: k_eff = 1")

# %% [markdown]
# ## 3. Exercise — locate the critical half-thickness
#
# Change the half-thickness \(a\). A thicker slab generally leaks less and
# therefore has a larger multiplication factor. The task is to locate the
# point where \(k_{\mathrm{eff}}\) crosses unity, accounting for statistical
# uncertainty.
#
# %%
thicknesses = [1.5, 2.0, a_crit, 2.5, 3.0]
results = []

for a in thicknesses:
    k_a, sd_a, *_ = run(
        "slab", a, "PUb", N=2_000, n_inact=40, n_act=150
    )
    results.append((a, k_a, sd_a))
    print(f"a={a:8.4f} cm   k={k_a:.5f} +/- {sd_a:.5f}")

plt.errorbar(
    [r[0] for r in results],
    [r[1] for r in results],
    yerr=[r[2] for r in results],
    fmt="o-",
    capsize=3
)
plt.axhline(1.0, linestyle="--", color="black", label="criticality")
plt.axvline(a_crit, linestyle=":", color="tab:red", label="reference half-thickness")
plt.xlabel("Slab half-thickness a [cm]")
plt.ylabel("Monte Carlo $k_{eff}$")
plt.grid(alpha=0.25)
plt.legend()
plt.show()

# %% [markdown]
# ## 4. Exercise — statistical convergence
#
# For independent histories, the familiar Monte Carlo scaling is
# \(\sigma\propto N^{-1/2}\). Doubling the number of histories does not
# halve the uncertainty: a factor of 100 in histories is needed for a
# factor of 10 in standard error, all else equal.
#
# %%
for histories in [500, 2_000, 8_000]:
    _, sigma, *_ = run(
        "slab", a_crit, "PUb",
        N=histories, n_inact=40, n_act=150
    )
    print(f"N={histories:>6}   reported generation-based sigma={sigma:.6f}")

# %% [markdown]
# ## 5. Exercise — source convergence and Shannon entropy
#
# The source entropy is
# \[
# H=-\sum_i p_i\log_2p_i,
# \]
# where \(p_i\) is the fraction of source sites in spatial bin \(i\).
# Compare a uniform initial source with a source concentrated near the
# right-hand surface. The entropy history is a diagnostic; it is not by
# itself proof that the fission source has converged.
#
# %%
_, _, _, H_uniform, _ = run(
    "slab", a_crit, "PUb", 2_000, 100, 100, start="uniform"
)
_, _, _, H_edge, _ = run(
    "slab", a_crit, "PUb", 2_000, 100, 100, start="edge"
)

generations = range(1, len(H_uniform) + 1)
plt.plot(generations, H_uniform, label="uniform initial source")
plt.plot(generations, H_edge, label="edge initial source")
plt.xlabel("Generation")
plt.ylabel("Source entropy [bits]")
plt.grid(alpha=0.25)
plt.legend()
plt.show()

# %% [markdown]
# **Question:** how many inactive generations are needed before the two
# source histories become statistically indistinguishable? Test more than
# one random seed before drawing a conclusion.
#
# ## 6. Exercise — compare uncertainty estimates
#
# The generation estimates are correlated because each fission source is
# produced by the preceding generation. The engine's reported uncertainty
# treats active-generation values as independent. Batch means provide a
# useful diagnostic: divide the *active* generations into non-overlapping
# batches, calculate each batch mean, and estimate the uncertainty from
# those means.
#
# This is a diagnostic comparison, not a universal guarantee that the
# batch estimate is exact. Try several batch sizes.
#
# %%
n_inactive = 50
n_active = 400
_, sigma_engine, ks_corr, _, _ = run(
    "slab", a_crit, "PUb", 2_000, n_inactive, n_active
)

active_k = ks_corr[n_inactive:]
mean_active = sum(active_k) / len(active_k)
sigma_naive = math.sqrt(
    sum((value - mean_active) ** 2 for value in active_k)
    / (len(active_k) - 1)
    / len(active_k)
)

batch_size = 40
batches = [
    active_k[i:i + batch_size]
    for i in range(0, len(active_k), batch_size)
]
batch_means = [sum(batch) / len(batch) for batch in batches if len(batch) == batch_size]
mean_batches = sum(batch_means) / len(batch_means)
sigma_batch = math.sqrt(
    sum((value - mean_batches) ** 2 for value in batch_means)
    / (len(batch_means) - 1)
    / len(batch_means)
)

print(f"Engine reported sigma       = {sigma_engine:.6f}")
print(f"Naive active-generation SE = {sigma_naive:.6f}")
print(f"Batch-means SE (size {batch_size}) = {sigma_batch:.6f}")
print(f"Number of complete batches = {len(batch_means)}")

# %% [markdown]
# ## 7. Exercise — where does diffusion theory break down?
#
# For isotropic scattering, \(\Sigma_{tr}=\Sigma_t\), so the diffusion
# coefficient is \(D=1/(3\Sigma_t)\). A simple bare-slab estimate uses
# \(d=0.7104/\Sigma_{tr}\), \(B=\pi/[2(a+d)]\), and
# \[
# k_{\mathrm{diff}}=
# \frac{k_\infty}{1+B^2D/\Sigma_a}.
# \]
#
# This is an approximate diffusion-model prediction. Compare it with the
# Monte Carlo transport calculation as the slab thickness changes.
#
# %%
D = 1.0 / (3.0 * m["st"])
L2 = D / Sigma_a
d_extrap = 0.7104 / m["st"]

print(" half-thickness       k_MC          k_diff       k_diff - k_MC")
for a, k_mc, sigma_mc in results:
    B = math.pi / (2.0 * (a + d_extrap))
    k_diff = k_inf / (1.0 + B * B * L2)
    print(f"{a:12.5f}   {k_mc:10.5f}   {k_diff:10.5f}   {k_diff-k_mc:+12.5f}")

# %% [markdown]
# **Interpretation task:** explain why the diffusion approximation changes
# relative to transport as the slab becomes optically thicker. Discuss the
# assumptions behind diffusion theory, especially the angular-flux
# approximation near vacuum boundaries.
#
# ## 8. Benchmark check
#
# This check is statistical: it asks whether the sampled result is within
# the larger of an absolute tolerance and five reported standard errors.
# It is not a substitute for checking convergence, independent seeds and
# agreement with the Fortran implementation.
#
# %%
tolerance = max(0.02, 5.0 * sd)
assert abs(k - 1.0) < tolerance, (
    f"Benchmark check failed: k_eff={k:.6f}, tolerance={tolerance:.6f}"
)
print("Benchmark consistency check passed.")
