# Part 0 — Common foundations

## What a “special function” is

Special functions are functions that have established names and notations because of their importance in analysis, physics and engineering; the term is defined by consensus rather than formally. In the narrow sense used here they are the *special functions of mathematical physics*: solutions of the ordinary differential equations obtained when a partial differential equation (Laplace, Helmholtz, Schrödinger, wave, heat) is solved by separation of variables \[EoM; DLMF Ch. 10, 14, 18; Lebedev 1965\]. The standard modern reference is the DLMF, the online version of the *NIST Handbook of Mathematical Functions* (Olver et al. 2010), which continues Abramowitz & Stegun (1964).

<figure>
<img src="docs/special-functions/media/media/image1.png" style="width:5.83333in;height:1.925in" alt="Separation of variables leads from the Schrödinger equation to the four families of this course." />
<figcaption aria-hidden="true"><p>Separation of variables leads from the Schrödinger equation to the four families of this course.</p></figcaption>
</figure>

## Sturm–Liouville structure

All four ordinary differential equations are of Sturm–Liouville form

$$
- \left( p(x)\, y' \right)' + q(x)\, y = \lambda\, w(x)\, y,
$$python

with a positive weight $`w`$. On an interval with suitable boundary conditions the eigenfunctions are **orthogonal** with weight $`w`$, the eigenvalues are real and simple, and the $`n`$-th eigenfunction has $`n`$ nodes (Sturm oscillation theorem). Orthogonality is therefore a built-in verification tool for every numerical solution in this course.

| **Family** | 
$$
p(x)
$$ | 
$$
w(x)
$$ | **interval** | **singular points** |
|----|----|----|----|----|
| Laguerre $`L_{n}^{(\alpha)}`$ | 
$$
x^{\alpha + 1}e^{- x}
$$ | 
$$
x^{\alpha}e^{- x}
$$ | 
$$
\lbrack 0,\infty)
$$ | regular at 0, irregular at $`\infty`$ |
| Legendre $`P_{l}^{m}`$ | 
$$
1 - x^{2}
$$ | 1 | 
$$
\lbrack - 1,1\rbrack
$$ | regular at $`\pm 1`$ |
| Bessel $`J_{m}(kr)`$ | 
$$
r
$$ | 
$$
r
$$ | 
$$
\lbrack 0,a\rbrack
$$ | regular at 0 |
| spherical Bessel $`j_{l}(kr)`$ | 
$$
r^{2}
$$ | 
$$
r^{2}
$$ | 
$$
\lbrack 0,a\rbrack
$$ | regular at 0 |

## Liouville normal form — the bridge to Numerov

Numerov’s method (first course, Part I) integrates equations of the form $`u'' = - k^{2}(x)\, u`$ without a first-derivative term. A Sturm–Liouville equation is brought to this form by a change of the dependent variable; in all our cases it is a multiplication by a power of the coordinate:

| **Equation** | **Substitution** | **Normal form** |
|----|----|----|
| hydrogen, radial | 
$$
u = rR
$$ | 
$$
u'' = \left\lbrack \frac{l(l + 1)}{r^{2}} - \frac{2}{r} - 2E \right\rbrack u
$$ |
| polar angle | 
$$
u = \sqrt{\sin\theta}\,\Theta
$$ | 
$$
u'' = - \left\lbrack \lambda + \frac{1}{4} + \frac{1/4 - m^{2}}{\sin^{2}\theta} \right\rbrack u
$$ |
| cylindrical radial | 
$$
u = \sqrt{r}\, R
$$ | 
$$
u'' = - \left\lbrack 2E - \frac{m^{2} - 1/4}{r^{2}} \right\rbrack u
$$ |
| spherical radial | 
$$
u = rR
$$ | 
$$
u'' = - \left\lbrack 2E - \frac{l(l + 1)}{r^{2}} \right\rbrack u
$$ |

The two “square-root” transformations were verified symbolically (sympy residual = 0). They are exact, but they have a hidden cost discussed below: they make the solution **non-analytic** at the singular point.

## Three-term recurrences and their stability

Every family in this course satisfies a three-term recurrence in its index, for example

$$
J_{n + 1}(x) = \frac{2n}{x}J_{n}(x) - J_{n - 1}(x),\quad\quad(l + 1)P_{l + 1} = (2l + 1)xP_{l} - lP_{l - 1}.
$$python

Recurrences are the fastest and usually the most accurate way to compute special functions — *provided they are run in the right direction*. A second-order difference equation has two independent solutions $`f_{n}`$, $`g_{n}`$. If $`f_{n}/g_{n} \rightarrow 0`$ as $`n \rightarrow \infty`$, $`f`$ is called **minimal** and $`g`$ **dominant**. Round-off errors excite the dominant solution, so (Gautschi 1967; DLMF §3.6):

- a **dominant** solution can be computed **forwards** (Legendre $`P_{l}`$, Laguerre $`L_{n}`$, $`Y_{n}`$, $`y_{l}`$);
- a **minimal** solution must be computed **backwards**. $`J_{n}(x)`$ and $`j_{l}(x)`$ are minimal once $`n > x`$. **Miller’s algorithm** (Miller 1952; error analysis Olver 1964) starts far above the wanted index with arbitrary values, recurs downwards (the wanted solution grows in that direction), and fixes the scale with a known value or sum.

<figure>
<img src="docs/special-functions/media/media/image2.png" style="width:5.83333in;height:2.1in" alt="Minimal and dominant solutions of the Bessel recurrence, and the resulting rule." />
<figcaption aria-hidden="true"><p>Minimal and dominant solutions of the Bessel recurrence, and the resulting rule.</p></figcaption>
</figure>

<figure>
<img src="docs/special-functions/media/media/image3.png" style="width:3.20833in;height:3.68525in" alt="Logic chart: choosing the direction of a recurrence; Miller’s algorithm." />
<figcaption aria-hidden="true"><p>Logic chart: choosing the direction of a recurrence; Miller’s algorithm.</p></figcaption>
</figure>

## Gaussian quadrature

The zeros of orthogonal polynomials are the nodes of Gaussian quadrature: an $`n`$-point rule $`\int w(x)f(x)\, dx \approx \sum_{i}^{}w_{i}f\left( x_{i} \right)`$ is exact for polynomials of degree $`\leq 2n - 1`$ (DLMF §3.5(v)). Nodes are found either by Newton’s method on $`p_{n}`$ with good initial guesses, or as eigenvalues of the symmetric tridiagonal Jacobi matrix built from the recurrence coefficients (Golub & Welsch 1969). We use Newton (in both languages) and Golub–Welsch (Python) as an independent check. Gauss rules converge **exponentially** for analytic integrands — a property we use both as a verification and as an example of error analysis.

<figure>
<img src="docs/special-functions/media/media/image4.png" style="width:2.625in;height:4.1727in" alt="Logic chart of the Gauss-rule generator." />
<figcaption aria-hidden="true"><p>Logic chart of the Gauss-rule generator.</p></figcaption>
</figure>

## Numerov near a regular singular point: the Frobenius start and the start fault

Near $`r = 0`$ the solutions of the normal-form equations behave like $`r^{s}`$, where $`s`$ solves the indicial equation:

| **Problem** | **regular solution** | **irregular solution** | $`u`$ **analytic at 0?** |
|----|----|----|----|
| hydrogen / spherical well | 
$$
r^{l + 1}
$$ | 
$$
r^{- l}
$$ | **yes** |
| circular well (index $`m`$) | 
$$
r^{m + 1/2}
$$ | $`r^{- m + 1/2}`$ (or $`r^{1/2}\ln r`$ for $`m = 0`$) | **no** |
| polar angle (index $`m`$) | 
$$
\theta^{m + 1/2}
$$ | $`\theta^{- m + 1/2}`$ (log for $`m = 0`$) | **no** |

**Frobenius start.** Inserting $`u = r^{s}\sum_{k}^{}a_{k}r^{k}`$ into the equation gives a recurrence for the $`a_{k}`$; with 25–40 terms the series is accurate to machine precision for small $`r`$. The series values provide the starting values that Numerov needs (fault no. 2 of the first course).

**The start fault.** A useful way to understand what goes wrong near $`r = 0`$ is the following argument. Suppose that near $`r \approx h`$ the computation makes a *relative* error $`\delta`$. Such a local error adds a small multiple of the **irregular** solution to the computed one, with amplitude

$$
\alpha\mspace{6mu} \sim \mspace{6mu}\delta\mspace{6mu}\frac{u_{\text{reg}}(h)}{u_{\text{irr}}(h)}\mspace{6mu} = \mspace{6mu}\delta\, h^{\, s_{\text{reg}} - s_{\text{irr}}},
$$

and the error in the eigenvalue is proportional to $`\alpha`$. Two mechanisms produce an $`h`$-independent $`\delta`$:

1.  **Non-analytic solution, start at the first grid nodes.** For $`u \propto r^{m + 1/2}`$, the Numerov stencil centred at node $`j`$ has a relative defect that depends on $`j`$ but **not on** $`h`$ (figure below, panel b), because $`u^{(6)} \propto r^{m - 11/2}`$. Hence $`\delta = O(1)`$ and the eigenvalue error is $`O\left( h^{2m} \right)`$: **no convergence for** $`m = 0`$**, second order for** $`m = 1`$**, fourth order only for** $`m \geq 2`$**.**
2.  **Analytic solution, “naive” textbook start** $`u_{0} = 0,\ u_{1} = h^{l + 1}`$ with $`c_{0}u_{0}`$ taken as $`0`$. The correct value of $`c_{0}u_{0} = \lim_{r \rightarrow 0}\left( u + \frac{h^{2}}{12}k^{2}u \right)`$ is *not* zero when $`k^{2}u`$ has a finite limit at $`r = 0`$ — this happens for the Coulomb term with $`l = 0`$ and for the centrifugal term with $`l = 1`$. The resulting defect gives order $`h^{2}`$ (hydrogen s states) and $`h^{3}`$ (p states).

**The cure** is simple: evaluate the Frobenius series on $`\left\lbrack 0,r_{s} \right\rbrack`$ for a *fixed* $`r_{s}`$ (independent of $`h`$; we use $`r_{s} = 1/8`$, $`\theta_{s} = 0.4`$ or $`r_{s} = 0.25`$) and start Numerov from there. The solution is then smooth on the Numerov interval and fourth order is restored in every case. This “start fault and its cure” is the central numerical lesson of this course; each chapter demonstrates it.

<figure>
<img src="docs/special-functions/media/media/image5.png" style="width:5.83333in;height:1.70513in" alt="(a) Regular and irregular solutions for m=0. (b) Relative defect of the Numerov stencil applied to the exact solution near the origin: for \sqrt r J_m it does not decrease with h (curves for h=0.02 and 0.005 coincide), for the analytic r j_1 it is tiny. (c) The cure: Frobenius series up to a fixed r_s, Numerov beyond." />
<figcaption><p>(a) Regular and irregular solutions for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>m</mi><mo>=</mo><mn>0</mn></mrow><annotation encoding="application/x-tex">m = 0</annotation></semantics></math>. (b) Relative defect of the Numerov stencil applied to the exact solution near the origin: for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><msqrt><mi>r</mi></msqrt><msub><mi>J</mi><mi>m</mi></msub></mrow><annotation encoding="application/x-tex">\sqrt{r}J_{m}</annotation></semantics></math> it does not decrease with <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mi>h</mi><annotation encoding="application/x-tex">h</annotation></semantics></math> (curves for <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>h</mi><mo>=</mo><mn>0.02</mn></mrow><annotation encoding="application/x-tex">h = 0.02</annotation></semantics></math> and <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mn>0.005</mn><annotation encoding="application/x-tex">0.005</annotation></semantics></math> coincide), for the analytic <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><mrow><mi>r</mi><msub><mi>j</mi><mn>1</mn></msub></mrow><annotation encoding="application/x-tex">rj_{1}</annotation></semantics></math> it is tiny. (c) The cure: Frobenius series up to a fixed <math display="inline" xmlns="http://www.w3.org/1998/Math/MathML"><semantics><msub><mi>r</mi><mi>s</mi></msub><annotation encoding="application/x-tex">r_{s}</annotation></semantics></math>, Numerov beyond.</p></figcaption>
</figure>

## Verification and error-analysis toolkit

Each program applies the following checks, which the student should regard as compulsory for any numerical work on special functions:

| **Check** | **What it tests** |
|----|----|
| comparison with a 50-digit reference (mpmath) | absolute accuracy of the function values |
| independent identity (Jacobi–Anger, cross product, $`\sum w_{i}`$, closed forms) | correctness without any reference software |
| comparison with SciPy / Fortran intrinsic `bessel_jn` | independent implementation |
| normalisation $`\int u^{2} = 1`$ (Simpson) | eigenfunction scale; Simpson has $`O\left( h^{4} \right)`$ error, consistent with Numerov |
| comparison with the exact eigenfunction built from Part A | shape of the numerical solution |
| orthogonality, parity, node count | Sturm–Liouville structure |
| expectation values ($`\langle r\rangle`$, $`\langle r^{2}\rangle`$, $`\langle\cos^{2}\theta\rangle`$, virial theorem) | physics content of the wavefunction |
| observed order $`p`$ from a sequence of grids | correct implementation of a 4th-order method |
| Richardson extrapolation $`E_{R} = \left( 16E_{h/2} - E_{h} \right)/15`$ | consistency of the $`h^{4}`$ error model |
| round-off floor, box-size truncation | limits of attainable accuracy |
