# Liouville normal form — the bridge to Numerov

Numerov's method [15; 1, Part I] integrates equations of the form $u'' = -k^2(x)\,u$ without a first-derivative term. A Sturm–Liouville equation is brought to this form by a change of the dependent variable; in all our cases it is a multiplication by a power of the coordinate [13, ch. V; 16]:

| Equation | Substitution | Normal form |
|---|---|---|
| hydrogen, radial | $u = rR$ | $u'' = \big[\tfrac{l(l+1)}{r^2} - \tfrac{2}{r} - 2E\big]u$ |
| polar angle | $u = \sqrt{\sin\theta}\,\Theta$ | $u'' = -\big[\lambda + \tfrac14 + \tfrac{1/4-m^2}{\sin^2\theta}\big]u$ |
| cylindrical radial | $u = \sqrt{r}\,R$ | $u'' = -\big[2E - \tfrac{m^2-1/4}{r^2}\big]u$ |
| spherical radial | $u = rR$ | $u'' = -\big[2E - \tfrac{l(l+1)}{r^2}\big]u$ |

The two "square-root" transformations were verified symbolically (SymPy [6] residual = 0). They are exact, but they have a hidden cost discussed below: they make the solution **non-analytic** at the singular point.
