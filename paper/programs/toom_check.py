"""Finite checks for the paper "Toom's rule keeps a bit for exp(Theta(m)) steps on the m x m torus".

Run:  python -I -B toom_check.py      (Python 3.8 or later, standard library only)

Every fact is computed by two independent methods (engines A and B) and the two results are compared with an
assertion. The program prints a plain-text report; it stops with an error if any check fails. All arithmetic is exact
(integers and fractions); the only floating-point numbers printed are logarithms of exact fractions, for orientation.

Spins are +1 and -1. The parents of a site z are z (self), z+e1 (east) and z+e2 (north).
Instructions: '+' (write plus), '-' (write minus), 'M' (majority of the three parents).
"""
from fractions import Fraction
from itertools import product
from math import ceil, log
import sys


def maj3(a, b, c):
    return 1 if a + b + c > 0 else -1


def popcount(x):
    return bin(x).count("1")


# ---------------------------------------------------------------------------------------------------------------
# 1. Local conflict lemma
# ---------------------------------------------------------------------------------------------------------------
def conflicts_by_votes():
    """Engine A: explicit spin votes. A parent state is (u, x1, x2, x3) with each xi <= u."""
    states = [(-1, -1, -1, -1)] + [(1,) + xs for xs in product((-1, 1), repeat=3)]
    assert len(states) == 9
    total = conflicts = 0
    two_faces_at_every_conflict = upper_plus_at_every_conflict = True
    by_faces = {}
    for tup in product(states, repeat=3):          # (self, east, north)
        total += 1
        u = [s[0] for s in tup]
        xs = [[s[1 + i] for s in tup] for i in range(3)]
        y = [min(s[1], s[2], s[3]) for s in tup]
        votes = [maj3(*xi) for xi in xs]
        is_conflict = maj3(*y) < min(votes)
        faces = sum(1 for i in range(3) if any(xs[i][k] != u[k] for k in range(3)))
        if is_conflict:
            conflicts += 1
            by_faces[faces] = by_faces.get(faces, 0) + 1
            if faces < 2:
                two_faces_at_every_conflict = False
            if maj3(*u) != 1:
                upper_plus_at_every_conflict = False
    return total, conflicts, by_faces, two_faces_at_every_conflict, upper_plus_at_every_conflict


def conflicts_by_masks():
    """Engine B: packed parent masks. Bit k of a mask is 1 when parent k is plus; xi must be a submask of u."""
    total = conflicts = 0
    by_faces = {}
    for u in range(8):
        subs = [x for x in range(8) if x & ~u == 0]
        for x1 in subs:
            for x2 in subs:
                for x3 in subs:
                    total += 1
                    y = x1 & x2 & x3
                    if popcount(y) <= 1 and min(popcount(x1), popcount(x2), popcount(x3)) >= 2:
                        conflicts += 1
                        faces = sum(1 for x in (x1, x2, x3) if x != u)
                        by_faces[faces] = by_faces.get(faces, 0) + 1
                        assert popcount(u) >= 2
    return total, conflicts, by_faces


# ---------------------------------------------------------------------------------------------------------------
# 2. Noiseless growing triangle
# ---------------------------------------------------------------------------------------------------------------
def a_(t):
    return -(t // 8)


def b_(t):
    return -((3 * t) // 4)


def in_face(i, t, x, y):
    if i == 0:
        return x <= a_(t)
    if i == 1:
        return y <= a_(t)
    return x + y >= b_(t)


def slacks(t, x, y):
    return (a_(t) - x, a_(t) - y, x + y - b_(t))


def triangle_by_simulation(T):
    """Engine A: evolve the three face processes with the majority rule (no noise), on a window that shrinks
    towards the north-east by one site per tick, so that every value used is exact. Conflicts are taken from the
    definition: maj of the minimum strictly below the minimum of the three majorities, at children in the triangle."""
    lo, hi = b_(T) - a_(T) - 3, 3
    def window(t):
        return range(lo, hi + (T - t) + 1)
    X = []
    for i in range(3):
        X.append({(x, y): (1 if in_face(i, 0, x, y) else -1) for x in window(0) for y in window(0)})
    per_tick, corner_only, halfplanes_exact = [], True, True
    for t in range(1, T + 1):
        newX = [dict(), dict(), dict()]
        count = 0
        for x in window(t):
            for y in window(t):
                par = ((x, y), (x + 1, y), (x, y + 1))
                votes = []
                for i in range(3):
                    v = maj3(*(X[i][w] for w in par))
                    votes.append(v)
                    newX[i][(x, y)] = v if in_face(i, t, x, y) else -1
                if all(in_face(i, t, x, y) for i in range(3)):
                    ymin = maj3(*(min(X[0][w], X[1][w], X[2][w]) for w in par))
                    if ymin < min(votes):
                        count += 1
                        if sorted(slacks(t, x, y))[1] != 0:
                            corner_only = False
        X = newX
        for i in range(3):
            for (x, y), v in X[i].items():
                if v != (1 if in_face(i, t, x, y) else -1):
                    halfplanes_exact = False
        per_tick.append(count)
    return per_tick, corner_only, halfplanes_exact


def triangle_by_formula(T):
    """Engine B: with no noise each face process is its half-plane, so the minimum is the indicator of the
    triangle G_t. A child z of G_t is a conflict exactly when at most one of its parents lies in G_{t-1}.
    Also returns the closed form 1[a_t = a_{t-1}] (1 + 2 * 1[b_t = b_{t-1} - 1])."""
    def in_G(t, x, y):
        return x <= a_(t) and y <= a_(t) and x + y >= b_(t)
    per_tick, closed = [], []
    for t in range(1, T + 1):
        count = 0
        for x in range(b_(t) - a_(t), a_(t) + 1):
            for y in range(b_(t) - a_(t), a_(t) + 1):
                if in_G(t, x, y):
                    inside = sum(in_G(t - 1, *w) for w in ((x, y), (x + 1, y), (x, y + 1)))
                    if inside <= 1:
                        count += 1
        per_tick.append(count)
        closed.append((1 if a_(t) == a_(t - 1) else 0) * (1 + 2 * (1 if b_(t) == b_(t - 1) - 1 else 0)))
    return per_tick, closed


# ---------------------------------------------------------------------------------------------------------------
# 3. Exact coalescence on the 3 x 3 torus
# ---------------------------------------------------------------------------------------------------------------
M3 = 3
V3 = M3 * M3
SITES = [(x, y) for y in range(M3) for x in range(M3)]
IDX = {s: k for k, s in enumerate(SITES)}
PARENTS = [(IDX[(x, y)], IDX[((x + 1) % M3, y)], IDX[(x, (y + 1) % M3)]) for (x, y) in SITES]


def majority_vector(frame):
    """frame: V3-bit integer, bit k = 1 when site k is plus. Returns the bits of the clean majority vote."""
    out = 0
    for k, (a, b, c) in enumerate(PARENTS):
        if ((frame >> a) & 1) + ((frame >> b) & 1) + ((frame >> c) & 1) >= 2:
            out |= 1 << k
    return out


MAJ = [majority_vector(f) for f in range(1 << V3)]
FULL = (1 << V3) - 1


def gamma_one_tick(p):
    """A one-tick map is constant exactly when no site uses the majority instruction."""
    return (2 * p) ** V3


def gamma_two_ticks_image_sets(p):
    """Engine A: sum over the first tick's instruction field (majority set A, constants c off A). The two-tick map
    is constant iff the second tick is constant on the image of ALL 512 frames under the first tick; at a site this
    holds iff its instruction is constant or its majority vote is constant on that image."""
    q = 1 - 2 * p
    total = Fraction(0)
    for A in range(1 << V3):
        k = popcount(A)
        weight = q ** k * p ** (V3 - k)
        comp = FULL & ~A
        sub = comp
        while True:                                   # all constant patterns c on the complement of A
            c = sub
            image = {(MAJ[f] & A) | c for f in range(1 << V3)}
            orv, andv = 0, FULL
            for g in image:
                orv |= MAJ[g]
                andv &= MAJ[g]
            const_sites = popcount(FULL & ~(orv ^ andv))
            total += weight * (2 * p) ** (V3 - const_sites)
            if sub == 0:
                break
            sub = (sub - 1) & comp
    return total


def gamma_two_ticks_extremal_pair(p):
    """Engine B: by monotonicity a composite map is constant iff it sends the all-plus and all-minus frames to the
    same frame. After one tick from (+, -) each site is (+,+) w.p. p, (-,-) w.p. p, (+,-) w.p. 1-2p, independently;
    the second tick then merges the pair iff at every site the instruction is constant or the two votes agree."""
    q = 1 - 2 * p
    total = Fraction(0)
    for states in product((0, 1, 2), repeat=V3):     # 0: (+,+), 1: (-,-), 2: (+,-)
        xs = ys = 0
        w = Fraction(1)
        for k, s in enumerate(states):
            if s == 0:
                xs |= 1 << k
                ys |= 1 << k
                w *= p
            elif s == 1:
                w *= p
            else:
                xs |= 1 << k
                w *= q
        agree = popcount(FULL & ~(MAJ[xs] ^ MAJ[ys]))
        total += w * (2 * p) ** (V3 - agree)
    return total


# ---------------------------------------------------------------------------------------------------------------
# 4. Covering arithmetic
# ---------------------------------------------------------------------------------------------------------------
def leg(T):
    return 2 * a_(T) - b_(T)


def covering_closed_form(m):
    T = m // 4
    lT = leg(T)
    r = lT // 5
    if r < 1:
        return None
    # slacks are affine; their minimum over the square r <= rho1, rho2 <= 2r-1 is attained at a corner
    corners = [(r1, r2) for r1 in (r, 2 * r - 1) for r2 in (r, 2 * r - 1)]
    min_slack = min(min(r1, r2, lT - r1 - r2) for r1, r2 in corners)
    n_axis = -(-m // r)
    return dict(T=T, lT=lT, r=r, min_slack=min_slack, n_axis=n_axis, K=n_axis * n_axis)


def covering_enumerated(m):
    """Engine A: tile both torus axes into intervals of length <= r, give each tile the seed
    s = tile origin - (a_T, a_T) + (2r-1, 2r-1), and check site by site that the tile lies in the seed's terminal
    square and that all three slacks there are >= r."""
    T = m // 4
    aT, bT = a_(T), b_(T)
    r = leg(T) // 5
    starts = list(range(0, m, r))
    min_slack = None
    for x0 in starts:
        for y0 in starts:
            sx, sy = x0 - aT + 2 * r - 1, y0 - aT + 2 * r - 1
            for x in range(x0, min(x0 + r, m)):
                for y in range(y0, min(y0 + r, m)):
                    rx, ry = x - sx, y - sy                  # coordinates relative to the seed (lifted, no wrap)
                    s1, s2, s3 = aT - rx, aT - ry, rx + ry - bT
                    assert r <= s1 <= 2 * r - 1 and r <= s2 <= 2 * r - 1
                    v = min(s1, s2, s3)
                    min_slack = v if min_slack is None else min(min_slack, v)
    return dict(r=r, min_slack=min_slack, K=len(starts) ** 2)


# ---------------------------------------------------------------------------------------------------------------
# 5. Front speeds
# ---------------------------------------------------------------------------------------------------------------
# A rule is a list of microscopic steps applied in order; each step is ('AND' or 'OR' or 'MAJ', stencil).
RULES = {
    "NEC": [("MAJ", [(0, 0), (1, 0), (0, 1)])],
    "R": [("AND", [(0, 1), (0, 0), (0, -1)]), ("OR", [(1, 0), (0, 0), (-1, 0)])],
    "F": [("OR", [(1, 0), (-1, -1)]), ("AND", [(1, 1), (0, -1)])],
    "M": [("OR", [(1, 0), (0, 1)]), ("AND", [(1, 0), (0, -1)])],
    "T": [("OR", [(0, 0), (1, 0), (0, -1)]), ("AND", [(0, 0), (1, 0), (0, -1)])],
}
FORMS = {"x": (1, 0), "y": (0, 1), "x+y": (1, 1), "x-y": (1, -1)}


def apply_step(kind, stencil, value):
    """value: function site -> +1/-1 (as a dict lookup). Returns a function for the next frame."""
    def new(z):
        vals = [value((z[0] + u[0], z[1] + u[1])) for u in stencil]
        if kind == "AND":
            return 1 if all(v == 1 for v in vals) else -1
        if kind == "OR":
            return 1 if any(v == 1 for v in vals) else -1
        return 1 if sum(vals) > 0 else -1
    return new


def composite_value(rule, frame_fn, z):
    f = frame_fn
    for kind, st in rule:
        f = apply_step(kind, st, f)
    return f(z)


def neighbourhood(rule):
    nb = {(0, 0)}
    for _, st in rule:
        nb = {(a[0] + u[0], a[1] + u[1]) for a in nb for u in st}
    return sorted(nb)


def speeds_by_winning_sets(rule, l):
    """Engine A: minimal winning sets of the composite rule by brute force over subsets of its neighbourhood."""
    nb = neighbourhood(rule)
    n = len(nb)
    win = []
    for mask in range(1 << n):
        plus = {nb[k] for k in range(n) if mask >> k & 1}
        if composite_value(rule, lambda w: 1 if w in plus else -1, (0, 0)) == 1:
            win.append(mask)
    winset = set(win)
    minimal = [w for w in win if all((w & ~(1 << k)) not in winset for k in range(n) if w >> k & 1)]
    lv = [l[0] * u[0] + l[1] * u[1] for u in nb]
    alpha = min(max(lv[k] for k in range(n) if w >> k & 1) for w in minimal)
    beta = max(min(lv[k] for k in range(n) if w >> k & 1) for w in minimal)
    return alpha, beta


def speeds_by_halfplanes(rule, l):
    """Engine B: apply the microscopic steps to the plus half-planes {l <= 0} and {l >= 0} and read off the shift of
    the boundary: {l <= 0} becomes {l <= -alpha} and {l >= 0} becomes {l >= -beta}."""
    pts = [(x, y) for x in range(-6, 7) for y in range(-6, 7)]
    def lv(z):
        return l[0] * z[0] + l[1] * z[1]
    out = []
    for sub in (True, False):
        frame = (lambda z: 1 if lv(z) <= 0 else -1) if sub else (lambda z: 1 if lv(z) >= 0 else -1)
        vals = {z: composite_value(rule, frame, z) for z in pts}
        plus_l = [lv(z) for z in pts if vals[z] == 1]
        minus_l = [lv(z) for z in pts if vals[z] == -1]
        if sub:
            h = max(plus_l)
            assert all(v > h for v in minus_l)        # the image is again a sublevel half-plane
            out.append(-h)
        else:
            h = min(plus_l)
            assert all(v < h for v in minus_l)
            out.append(-h)
    return out[0], out[1]


# ---------------------------------------------------------------------------------------------------------------
def main():
    print("Finite checks for the Toom surface-law paper")
    print("=" * 60)

    # 1
    tA, cA, fA, twoA, upA = conflicts_by_votes()
    tB, cB, fB = conflicts_by_masks()
    assert (tA, cA, fA) == (tB, cB, fB)
    assert tA == 729 and cA == 42 and twoA and upA
    print("[1] Local conflict lemma")
    print("    admissible parent tuples: %d (engine A) = %d (engine B)" % (tA, tB))
    print("    conflict tuples:          %d (engine A) = %d (engine B)" % (cA, cB))
    print("    conflicts by number of faces differing from the upper copy: %s" % dict(sorted(fA.items())))
    print("    every conflict has upper vote plus and at least two differing faces: yes")

    # 2
    T = 64
    simA, corner, exact = triangle_by_simulation(T)
    simB, closed = triangle_by_formula(T)
    assert simA == simB == closed
    assert simA == [1, 3, 3, 3, 1, 3, 3, 0] * (T // 8)
    assert corner and exact
    print("[2] Noiseless growing triangle, ticks 1..%d" % T)
    print("    conflicts per tick, first 16: %s" % simA[:16])
    print("    engine A (majority simulation) = engine B (triangle count) = closed form: yes")
    print("    total %d conflicts in %d ticks, i.e. 17 per 8 ticks" % (sum(simA), T))
    print("    every conflict is at a corner (two slacks zero): yes")
    print("    without noise each face process is exactly its half-plane: yes")

    # 3
    print("[3] Exact coalescence on the 3 x 3 torus")
    for p in (Fraction(1, 16), Fraction(1, 32)):
        g1 = gamma_one_tick(p)
        gA = gamma_two_ticks_image_sets(p)
        gB = gamma_two_ticks_extremal_pair(p)
        assert gA == gB
        print("    p = %s: one tick (2p)^9 = %s" % (p, g1))
        print("             two ticks = %s" % gA)
        print("             engines A and B agree: yes")
        print("             -log(two ticks)/m^2 = %.4f" % ((log(gA.denominator) - log(gA.numerator)) / V3))

    # 4
    print("[4] Covering arithmetic")
    worst_axis = 0
    for m in range(40, 4097):
        cf = covering_closed_form(m)
        assert cf is not None, m
        assert cf["min_slack"] >= cf["r"]
        assert 2 * cf["lT"] < m
        if m >= 82:
            assert 80 * cf["r"] >= m, m
            worst_axis = max(worst_axis, cf["n_axis"])
        if m <= 600:
            en = covering_enumerated(m)
            assert (en["r"], en["min_slack"], en["K"]) == (cf["r"], cf["min_slack"], cf["K"]), m
    assert covering_closed_form(39) is None
    print("    40 <= m <= 4096: r >= 1, slacks on terminal square >= r, legs < m/2: yes")
    print("    tiling checked site by site for 40 <= m <= 600 (engine A = closed form): yes")
    print("    r >= m/80 for 82 <= m <= 4096: yes; at most %d tiles per axis there" % worst_axis)
    for m in (40, 128, 256, 512, 1024, 4096):
        cf = covering_closed_form(m)
        print("    m = %4d: T = %4d, leg l_T = %4d, r = %3d, seeds K = %d" % (m, cf["T"], cf["lT"], cf["r"], cf["K"]))

    # 5
    print("[5] Front speeds alpha(l), beta(l) and g = beta - alpha")
    expected = {("NEC", "x"): 0, ("NEC", "y"): 0, ("NEC", "x+y"): 0, ("NEC", "x-y"): 0,
                ("R", "x"): 2, ("R", "y"): -2, ("F", "x"): 1, ("M", "x-y"): 2}
    for name, rule in RULES.items():
        row = []
        for lname, l in FORMS.items():
            sA = speeds_by_winning_sets(rule, l)
            sB = speeds_by_halfplanes(rule, l)
            assert sA == sB, (name, lname, sA, sB)
            g = sA[1] - sA[0]
            if (name, lname) in expected:
                assert g == expected[(name, lname)], (name, lname, g)
            if name == "T":
                assert g == 0
            row.append("%s: (%d, %d, g=%d)" % (lname, sA[0], sA[1], g))
        print("    %-3s " % name + "; ".join(row))
    print("    engines A (minimal winning sets) and B (half-plane images) agree: yes")
    print("=" * 60)
    print("All checks passed.")


if __name__ == "__main__":
    main()
    sys.exit(0)
