The program for the finite facts of Appendix A

toom_check.py recomputes, in exact integer and rational arithmetic, the finite facts that Appendix A of the paper names:

1. the local conflict lemma: all 729 admissible parent tuples, of which 42 are conflicts;
2. the noiseless growing triangle for steps 1 to 64;
3. exact coalescence on the 3 x 3 torus: the probability that one step, and that two steps, compose to a constant map, at p = 1/16 and p = 1/32;
4. the covering arithmetic for 40 <= m <= 4096, with the tiling followed site by site for 40 <= m <= 600;
5. the front speeds alpha(l) and beta(l) of Toom's rule and of the rules R, F, M and T for l = x, y, x+y and x-y.

Each fact is computed by two complementary implementations in exact arithmetic, and the results are compared by assertion; the program stops with an error if a check fails. The only floating-point numbers it prints are logarithms of exact fractions, for orientation. The printed report is reproduced verbatim at the end of Appendix A.

From the repository root, run it on any platform with Python 3.8 or later; it uses only the standard library:

    python -I -B paper/programs/toom_check.py

No theorem relies on executing the program beyond the finite facts the paper names; everything else is proved in the text.
