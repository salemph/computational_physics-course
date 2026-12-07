# Three-term recurrences and their stability

Every family in this course satisfies a three-term recurrence in its index [2, §10.6, §14.10, §18.9], for example

$$
J_{n+1}(x) = \frac{2n}{x}J_n(x) - J_{n-1}(x),\qquad (l+1)P_{l+1} = (2l+1)xP_l - lP_{l-1}.
$$

Recurrences are the fastest and usually the most accurate way to compute special functions — *provided they are run in the right direction*. A second-order difference equation has two independent solutions $f_n$, $g_n$. If $f_n/g_n \to 0$ as $n\to\infty$, $f$ is called **minimal** and $g$ **dominant**. Round-off errors excite the dominant solution, so [17; 2, §3.6; 18, ch. 4]:

* a **dominant** solution can be computed **forwards** (Legendre $P_l$, Laguerre $L_n$, $Y_n$, $y_l$);
* a **minimal** solution must be computed **backwards**. $J_n(x)$ and $j_l(x)$ are minimal once $n > x$. **Miller's algorithm** [19; error analysis 20] starts far above the wanted index with arbitrary values, recurs downwards (the wanted solution grows in that direction), and fixes the scale with a known value or sum.

```{figure} /special-functions/_img/figures-fig_recurrence_stability.png
:alt: Minimal and dominant solutions of the Bessel recurrence, and the resulting rule.
:width: 100%
:align: center

Minimal and dominant solutions of the Bessel recurrence, and the resulting rule.
```

```{figure} /special-functions/_img/figures-flow_recurrence.png
:alt: Logic chart: choosing the direction of a recurrence; Miller's algorithm.
:width: 55%
:align: center

Logic chart: choosing the direction of a recurrence; Miller's algorithm.
```
