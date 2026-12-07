# Part VII — Exercises

1. **Order from two grids** [16]. Using the Problem 1 Part A table, compute $p = \log_2[\varepsilon(h)/\varepsilon(h/2)]$ for every pair of rows and explain the last value (17.6).
2. **A better start** [2]. In Part A use the third-order Taylor start $\psi_1 = kh - (kh)^3/6$. Predict, then measure, the global order.
3. **Points per wavelength** [4]. For the box, find the smallest $N$ that gives $E_{10}$ with relative error $<10^{-6}$. Express the result as points per wavelength and compare with the rule of thumb of Part I.
4. **Dispersion relation** [11]. Replace $e^{ikx}$ by $e^{ik_hx}$ (with the discrete $k_h$ of Part I) in the starting values and in the extraction of $A$, $B$ in Problem 2. Does the error decrease? Why?
5. **Thick barrier** [17; 5, ch. 9]. Compute $T$ for $V_0 = 5$, $a = 6$, $E = 1$. Compare with the WKB estimate $T \approx e^{-2\kappa a}$. What limits the accuracy, and what happens to $R+T$?
6. **Smooth barrier** [20; 21, §25]. Replace the square barrier by $V(x) = V_0/\cosh^2(x/w)$, whose exact $T$ is known. Show that no correction is needed to obtain fourth order.
7. **One-sided shooting** [3, ch. 3]. Modify Problem 3 to integrate from $-L$ to $+L$ and require $\psi_N = 0$. For which $L$ does the bisection still converge to $E_0$? Explain with fault no. 4.
8. **Anharmonic oscillator** [22; 6, ch. 5]. Use the Problem 3 code for $V = x^2/2 + \lambda x^4$ with $\lambda = 0.1$. Check against first-order perturbation theory $\Delta E_n = \tfrac{3\lambda}{4}(2n^2+2n+1)$ for small $\lambda$.
9. **Finite square well** [5, §2.6]. Turn Problem 2 into a bound-state problem with $V = -V_0$ for $|x|<a/2$ using the shooting/matching method of Problem 3 and the discontinuity correction of Problem 2. Verify the even-state condition $q\tan(qa/2) = \kappa$ with $q = \sqrt{2(V_0-|E|)}$, $\kappa = \sqrt{2|E|}$.
10. **Round-off** [12; 14]. Repeat the $E_0$ study of Problem 3 in single precision (Fortran `real(4)`) and locate the new optimum $h$.

## References for this chapter

[2] J. M. Blatt, "Practical points concerning the solution of the Schrödinger equation", *Journal of Computational Physics* **1**, 382–396 (1967).

[3] S. E. Koonin and D. C. Meredith, *Computational Physics: Fortran Version*, Addison-Wesley (1990), ch. 3.

[4] J. M. Thijssen, *Computational Physics*, 2nd ed., Cambridge University Press (2007).

[5] D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press (2018).

[6] J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 2nd ed., Cambridge University Press (2017).

[11] S. Elaydi, *An Introduction to Difference Equations*, 3rd ed., Springer (2005).

[12] D. Goldberg, "What every computer scientist should know about floating-point arithmetic", *ACM Computing Surveys* **23**, 5–48 (1991).

[14] IEEE Std 754-2019, *IEEE Standard for Floating-Point Arithmetic*, IEEE (2019).

[16] L. F. Richardson and J. A. Gaunt, "The deferred approach to the limit", *Philosophical Transactions of the Royal Society A* **226**, 299–361 (1927).

[17] E. Merzbacher, *Quantum Mechanics*, 3rd ed., Wiley (1998).

[20] G. Pöschl and E. Teller, "Bemerkungen zur Quantenmechanik des anharmonischen Oszillators", *Zeitschrift für Physik* **83**, 143–151 (1933).

[21] L. D. Landau and E. M. Lifshitz, *Quantum Mechanics (Non-relativistic Theory)*, 3rd ed., Pergamon (1977).

[22] C. M. Bender and T. T. Wu, "Anharmonic oscillator", *Physical Review* **184**, 1231–1260 (1969).
