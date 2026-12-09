Toom's rule keeps a bit for exp(Θ(m)) steps on the m×m torus
Version 1.0.0, December 2026

How long can a noisy local rule keep one bit in a finite volume? Toom's north-east-center majority rule keeps a bit forever on the infinite plane when every site errs independently with a small probability p, and on the m×m torus the two constant frames, read at one site, keep it for exp(cm) steps. We prove the matching upper bound, so the optimal lifetime is exp(Θ(m)): at fixed small p no loading and no reader of the whole configuration keeps the bit beyond exp(Cm) steps, and keeping it for T steps takes order (log T)^2 sites. Seeds grow plus triangles, each compared from below with three moving half-planes. Repairs are needed only where two faces fail at once, with probability summable in the distances to the faces: a bounded expected number per triangle and step. Pricing each candidate repair by the factor p/(1-p) shows that all initial configurations coalesce within about m/4 steps with probability at least exp(-O(m)). For two-dimensional finite-range monotone binary eroders under small noise, with independent site updates given the past and a fixed floor φ>0 on the probability of each sign, the lifetime exponent is of smaller order than the volume; for eroders of both signs it is at least cm and at most Cm^(1+η) for each η>0, and Θ(m) when the two front speeds in some direction differ, as for the synchronous squeezing rules R, F and M of Lake and Ro.

The manuscript is main.pdf; main.tex and its section files are the LaTeX sources. The bibliography is in references.tex and the three figures are native TikZ. The program for the finite facts of Appendix A and its description are in programs/.

Build from this directory with Python 3.9 or later and pdfLaTeX installed:
python build.py
The script builds in a fresh temporary directory and copies the clean PDF to main.pdf.
