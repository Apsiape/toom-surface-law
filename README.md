# Toom's rule keeps a bit for exp(Θ(m)) steps on the m×m torus

Seth Douglas and Nidhal Mghirbi. Preprint, version 1.0.0, December 2026. [Archive DOI](https://doi.org/10.5281/zenodo.25021353) (all versions); version 1.0.0: [10.5281/zenodo.25021354](https://doi.org/10.5281/zenodo.25021354).

## Abstract

How long can a noisy local rule keep one bit in a finite volume? Toom's north-east-center majority rule keeps a bit forever on the infinite plane when every site errs independently with a small probability p, and on the m×m torus the two constant frames, read at one site, keep it for exp(cm) steps. We prove the matching upper bound, so the optimal lifetime is exp(Θ(m)): at fixed small p no loading and no reader of the whole configuration keeps the bit beyond exp(Cm) steps, and keeping it for T steps takes order (log T)^2 sites. Seeds grow plus triangles, each compared from below with three moving half-planes. Repairs are needed only where two faces fail at once, with probability summable in the distances to the faces: a bounded expected number per triangle and step. Pricing each candidate repair by the factor p/(1-p) shows that all initial configurations coalesce within about m/4 steps with probability at least exp(-O(m)). For two-dimensional finite-range monotone binary eroders under small noise, with independent site updates given the past and a fixed floor φ>0 on the probability of each sign, the lifetime exponent is of smaller order than the volume; for eroders of both signs it is at least cm and at most Cm^(1+η) for each η>0, and Θ(m) when the two front speeds in some direction differ, as for the synchronous squeezing rules R, F and M of Lake and Ro.

## Results

- **Theorem A.** Consider Toom's north-east-center majority rule on the m×m torus, with every site wrong independently with probability p at every step. There is p_* > 0 such that for every fixed p in (0, p_*) there are constants 0 < c_p ≤ C_p < ∞ and m_0(p) with the following properties. (i) For all m ≥ 1, all laws μ, ν on frames and all t ≥ 0, ‖μK^t − νK^t‖_TV ≤ (1 − e^(−C_p m))^⌊t/ℓ_m⌋, where K is the transition kernel and ℓ_m = 1 + ⌊m/4⌋. Hence no loading and no reader keep the bit at any time t ≥ e^(C_p m). (ii) For m ≥ m_0(p), the two constant frames as loading and the sign at one fixed site as reader keep the bit at every time t ≤ e^(c_p m). (iii) For m ≥ m_0(p), the probability γ_m(p) that the instructions of steps 1 to ℓ_m compose to a constant map satisfies e^(−C_p m) ≤ γ_m(p) ≤ e^(−c_p m). In particular the optimal lifetime satisfies log τ_m(p) = Θ_p(m).
- **Corollary 2.2.** Fix p in (0, p_*) and let V_p(T) be the least m² with τ_m(p) ≥ T. Then c(log T)² ≤ V_p(T) ≤ C(log T)² for all T ≥ 3, with constants depending on p.
- **Theorem B.** Let F be a monotone binary eroder of finite range on Z², possibly a composition of steps applied with a fixed period, and let g(l) = β(l) − α(l) be the difference of its two front speeds in the direction of a primitive linear form l. Consider perturbations in which, given the previous frame, the sites are updated independently, each update departs from the rule with probability at most ε, and each sign has probability at least a fixed floor φ > 0. The upper bounds hold for all m ≥ 1, every loading and every reader, at failure ε below a threshold that depends only on the rule, its range and the parameters named; the constants depend also on φ and ε. (a) Every eroder has τ_m ≤ exp(C m^(d_F) (log(m+1))^(2−d_F)) for some d_F < 2. (b) If g(x) = g(y) = 0, then for every η > 0, τ_m ≤ exp(C m^(1+η)). (c) If g(l) > 0 for some primitive l, then τ_m ≤ exp(Cm). (d) If F is two-sided, then for small ε the two constant frames as loading and the sign at one fixed site as reader keep the bit at every time t ≤ exp(cm) for m ≥ m_0; either g(l) = 0 for every l and (b) applies, or g(l) ≠ 0 for some l and log τ_m = Θ(m). (e) The synchronous squeezing rules R, F and M of Lake and Ro are two-sided eroders with g(x) = 2, g(x) = 1 and g(x − y) = 2, so the second case of (d) applies to them. Their rule T is a two-sided eroder with g(l) = 0 for every l, so (b) and the lower bound of (d) apply to it.

Toom proved that eroders, characterized by his criterion, remain stable under small noise on the infinite lattice; part (ii) of Theorem A is the finite-torus form of his theorem. Berman and Simon simplified and strengthened his proof and applied it to fault-tolerant computation. De Maere and Ponselet proved exponential convergence from initial laws close to the all-plus frame, and decay of correlations, for low-noise perturbations of monotone eroders under their decoupling assumption; the proofs use their single-origin Toom graphs, follow their pruning of intersecting graphs, and use their convergence theorem for both lower bounds. Swart, Szabó and Toninelli give Peierls bounds from Toom contours, including random contours for cellular automata with intrinsic randomness. Ray, Laflamme and Kubica study the sweep rule numerically. Lake and Ro introduced the squeezing rules and proved that they are robust memories by Toom's theorem; from simulations with asynchronous updates they fit the expected time for the magnetization to fall to half its initial value to an exponential in the linear size. Gács gives an exposition of the Berman–Simon proof, in which a finite-torus bound of the form of part (ii) also appears with explicit constants, and a survey of Toom's work; both are cited as context.

## Scope

- All results concern a fixed small noise level below a threshold; the limit m → ∞ is taken afterwards. Theorem B assumes that each sign has probability at least a fixed floor φ > 0 at every update.
- The threshold is far from optimal: Theorem A holds for p below the threshold p_1 of the contour estimate, and p_1 < 10^(−8000). The constants are not optimized: the covering is set up for m ≥ 40, the block bound is used only for m ≥ 1600, and smaller sizes are handled by a trivial reset.
- The proof of the upper bound prices one successful coalescence. It fixes the order of the lifetime exponent, not its sharp constant or the most likely way to lose the bit. Whether every two-sided eroder with g ≡ 0, such as the rule T, has lifetime at most exp(Cm) remains open.

## Archive contents

- `paper/main.pdf` is the manuscript. `paper/` also contains its LaTeX sources, both forms of the abstract, the portable builder and a plain-text description.
- `paper/programs/` contains the program for the finite facts of Appendix A and a `README.txt`.
- From the archive root, verify all entries in `SHA256SUMS` with `sha256sum -c SHA256SUMS`.

## Build the paper

From `paper/`, with Python 3.9 or later and pdfLaTeX installed, run

```sh
python build.py
```

The script builds in a fresh temporary directory, rejects final warnings and box defects, and copies the PDF to `main.pdf`.

To build directly, run three passes from `paper/`:

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
```

## Run the program

From the repository root, with Python 3.8 or later installed, run

```sh
python -I -B paper/programs/toom_check.py
```

The program uses only the standard library. It computes the finite facts named in Appendix A in exact integer and rational arithmetic and prints the report reproduced at the end of that appendix. No theorem relies on executing it beyond the finite facts the paper names. See [the program description](paper/programs/README.txt).

## Note on AI assistance

The language models Claude Opus 5.5, Claude Fable 5.2, GPT-6.2 Sol and GPT-6.2 Astra assisted with this work; the authors take responsibility for every claim (see "How this work was done" in the paper).

## Citation and license

Douglas, Seth, and Nidhal Mghirbi (2026). *Toom's rule keeps a bit for exp(Θ(m)) steps on the m×m torus*. Version 1.0.0. Zenodo. https://doi.org/10.5281/zenodo.25021354. [Citation metadata](CITATION.cff)

The paper and documentation are licensed under CC BY 4.0. The build script and the contents of `paper/programs/` are available under MIT or Apache-2.0, at your option. [Licensing details](RIGHTS.md)
