# The Numerov Method

Interactive lesson: run the cells **in order** — they share their variables like the cells of a Jupyter notebook.

An interactive introduction to the Numerov algorithm for second-order linear differential equations. This lesson combines the mathematical recurrence with a Python implementation that runs in the browser.

## 1. Problem and recurrence

Consider the homogeneous equation

$$y''(x)=q(x)y(x).$$

For a uniform grid $x_n=x_0+nh$, the Numerov recurrence is

$$y_{n+1}=\frac{2\left(1+\frac{5h^2}{12}q_n\right)y_n-\left(1-\frac{h^2}{12}q_{n-1}\right)y_{n-1}}{1-\frac{h^2}{12}q_{n+1}}.$$

The method is sixth-order accurate for sufficiently smooth solutions of this equation. It is especially useful when the equation contains no first-derivative term.

## 2. A test problem

Use $y''=-y$, so $q(x)=-1$. With $y(0)=0$ and $y(h)=\sin h$, the exact solution is $y(x)=\sin x$. This lets us measure the numerical error directly.

```{runcode} python
:session: numerov-method

import math

def numerov(q, x0, y0, y1, h, n_steps):
    """Integrate y'' = q(x)y on a uniform grid using Numerov's method."""
    xs = [x0 + i*h for i in range(n_steps + 1)]
    ys = [0.0] * (n_steps + 1)
    ys[0], ys[1] = y0, y1
    for i in range(1, n_steps):
        qm = q(xs[i-1])
        q0 = q(xs[i])
        qp = q(xs[i+1])
        numerator = 2*(1 + 5*h*h*q0/12)*ys[i] - (1 - h*h*qm/12)*ys[i-1]
        denominator = 1 - h*h*qp/12
        ys[i+1] = numerator / denominator
    return xs, ys
```

## 3. Run the calculation

Change the step size or the interval, then run the cell again. The error reported below is the maximum absolute difference from the exact solution.

```{runcode} python
:session: numerov-method

length = 2*math.pi
steps = 200
h = length / steps
x, y = numerov(lambda z: -1.0, 0.0, 0.0, math.sin(h), h, steps)
max_error = max(abs(yi - math.sin(xi)) for xi, yi in zip(x, y))
print(f"Grid points: {len(x)}")
print(f"Step size:   {h:.6g}")
print(f"Max error:   {max_error:.6e}")
print(f"At x = pi:   numerical={y[steps//2]:.10f}, exact={math.sin(math.pi):.10f}")
```

## 4. Explore convergence

A useful numerical method should become more accurate as the grid is refined. Run this experiment to compare errors at several step sizes. The observed order is estimated from consecutive error ratios.

```{runcode} python
:session: numerov-method

previous_error = None
for n in (25, 50, 100, 200, 400):
    step = length / n
    xx, yy = numerov(lambda z: -1.0, 0.0, 0.0, math.sin(step), step, n)
    error = max(abs(value - math.sin(position)) for position, value in zip(xx, yy))
    if previous_error is None:
        print(f"N={n:4d}  h={step:.5e}  error={error:.5e}")
    else:
        order = math.log(previous_error/error, 2)
        print(f"N={n:4d}  h={step:.5e}  error={error:.5e}  observed order={order:.2f}")
    previous_error = error
```

## 5. Exercises

1. Replace $q(x)=-1$ by $q(x)=-4$. Use the exact solution $y(x)=\sin(2x)/2$ with consistent initial values.
2. Investigate what happens when the interval is made much longer while keeping the same step size.
3. Modify the routine to return the maximum error at each grid point, then plot or tabulate the error profile.

**Scope note:** This is the first executable Numerov lesson and a test-problem implementation. The original course PDFs and existing source-code examples still need to be reconciled lesson-by-lesson before this can be considered a complete conversion of the course.
