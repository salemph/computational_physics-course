# Numerical scheme

* **Backward integration** [4, ch. 2; 3, ch. 3]. Because the solution on the right contains only one wave, we fix $F = 1$ and start there:
$$\psi_N = e^{ikx_N},\qquad \psi_{N-1} = e^{ikx_{N-1}} \quad(\text{exact starting values}).$$
The recursion is run backwards with **complex** arithmetic,
$$\psi_{j-1} = \frac{(12-10c_j)\,\psi_j - c_{j+1}\psi_{j+1}}{c_{j-1}},\qquad j = N-1,\dots,1 .$$
No energy search is needed: every $E>0$ is allowed (continuous spectrum).
* **Extracting $A$ and $B$.** On the two leftmost nodes, which lie in the free region,
$$\begin{pmatrix} e^{ikx_0} & e^{-ikx_0}\\ e^{ikx_1} & e^{-ikx_1}\end{pmatrix}\begin{pmatrix}A\\B\end{pmatrix} = \begin{pmatrix}\psi_0\\ \psi_1\end{pmatrix}, \qquad T = \frac{1}{|A|^2},\quad R = \frac{|B|^2}{|A|^2}.$$
* **The discontinuity (fault no. 3).** Numerov's $O(h^4)$ accuracy assumes that $\psi^{(6)}$ exists. At a step in $V$, $\psi''$ jumps and $\psi'''$ jumps by $-[k^2]\psi'$. Three treatments are compared:
    1. *misaligned grid* — the edges fall inside a cell;
    2. *aligned grid* — the edges are grid nodes and $V$ there is set to the mean value $V_0/2$;
    3. *corrected scheme* — aligned grid, plus (a) every stencil centred **off** an edge uses the one-sided value of $V$ at a neighbouring edge node (the value on its own side), and (b) the stencil centred **on** an edge node $x_e$ receives the jump correction derived by repeating the Taylor expansion of Part I with one-sided derivatives:
$$\delta = -\frac{h^3}{12}\,[k^2]_e\,\psi'(x_e),\qquad [k^2]_e = k^2(x_e^+) - k^2(x_e^-),$$
added to the right-hand side of the recursion. $\psi'(x_e)$ is needed only to $O(h^2)$ and is taken from the already computed side: $\psi'(x_e) \approx (-3\psi_e + 4\psi_{e+1} - \psi_{e+2})/2h$.

Derivation of (b) in one line: with one-sided expansions, $\psi_{e+1}+\psi_{e-1}-2\psi_e$ contains the term $\frac{h^3}{6}(\psi'''_+-\psi'''_-)$, whereas the Numerov combination with $\bar V = V_0/2$ reproduces only $\frac{h^3}{12}(\psi'''_+-\psi'''_-)$. The difference $\frac{h^3}{12}[\psi'''] = -\frac{h^3}{12}[k^2]\psi'$ is a local $O(h^3)$ error which, by the argument of Part I, would give a global $O(h^2)$ error unless it is added back.
