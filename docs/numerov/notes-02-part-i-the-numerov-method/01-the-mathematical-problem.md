# The mathematical problem

Numerov's method [1; 9] integrates second-order linear ODEs **without a first-derivative term**,

$$
y''(x) = -g(x)\,y(x) + s(x),
$$

which is exactly the structure of the one-dimensional (or radial) Schrödinger equation with $g = k^2$, $s = 0$. It is a three-point, two-step, **fourth-order** method that costs essentially the same as the simplest second-order finite-difference scheme [2; 3; 4, app. A].
