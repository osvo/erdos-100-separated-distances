"""Finite diagnostics for the two matching arguments. Python 3.10+, stdlib.

The proof of the asymptotic results is in diam100.tex. All geometric tests
below use integers. The sampled directions are not used to estimate a
probability. Distances for the illustrative energy table use floats.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, sqrt

UNIT = 64
ZERO = (0, 0)


def diff(x, y):
    return (x[0] - y[0], x[1] - y[1])


def n2(x):
    return x[0] ** 2 + x[1] ** 2


def rot(x, r):
    c, s, d = r
    assert d > 0 and c*c + s*s == d*d
    return (c*x[0] - s*x[1], s*x[0] + c*x[1])


def delta(a, b, r):
    """d times (b - R a) in integer units."""
    return diff((r[2] * b[0], r[2] * b[1]), rot(a, r))


def cross(x, y):
    return x[0]*y[1] - x[1]*y[0]


def rank_two(S):
    p, q, *rest = S
    return any(cross(diff(q, p), diff(x, p)) for x in rest)


def spin(x, y, rev=False):
    """Linear part in reduced rational form, with conjugation if rev."""
    assert n2(x) == n2(y) > 0
    if rev:
        x = x[0], -x[1]
    c, s, d = x[0]*y[0]+x[1]*y[1], cross(x, y), n2(x)
    f = gcd(c, s, d)
    return c//f, s//f, d//f


def check_spectrum(A, B):
    squares = {0}
    for S in (A, B):
        assert len(set(S)) == len(S)
        squares.update(n2(diff(x, y)) for x, y in combinations(S, 2))
    old = 0
    for new in sorted(squares)[1:]:
        # sqrt(new) - sqrt(old) >= UNIT
        z = new - old - UNIT**2
        assert z >= 0 and z*z >= 4 * old * UNIT**2
        old = new


def exercise(A, B, rotations, totals):
    check_spectrum(A, B)
    totals["clouds"] += 1
    pairs = list(product(A, B))
    for r in rotations:
        h = r[2] * UNIT
        V = [delta(a, b, r) for a, b in pairs]
        cells = defaultdict(list)
        for i, v in enumerate(V):
            cells[(32*v[0]//h, 32*v[1]//h)].append(i)
        for ids in cells.values():
            for i in ids:
                a, b = pairs[i]
                near = [j for j in range(len(V))
                        if 64*n2(diff(V[i], V[j])) <= h*h]
                assert set(ids).issubset(near)
                assert len({pairs[j][0] for j in near}) == len(near)
                assert len({pairs[j][1] for j in near}) == len(near)
                totals["anchored tests"] += 1
                if len(near) < 2:
                    continue
                for j, l in combinations(near, 2):
                    x, y = pairs[j]
                    u, v = pairs[l]
                    assert n2(diff(x, u)) == n2(diff(y, v))
                totals["multiple matches"] += 1
                S = [pairs[j][0] for j in near]
                full = rank_two(S)
                F, G = Counter(), Counter()
                for j in near:
                    if i != j:
                        x, y = pairs[j]
                        u, v = diff(x, a), diff(y, b)
                        F[spin(u, v)] += 1
                        G[spin(u, v, True)] += 1
                assert (len(F) == 1) + (len(G) == 1) == 2 - int(full)
                if full:
                    totals["direct rank two" if len(F) == 1
                           else "reversing rank two"] += 1
                for K in (1, 2, 4, 8):
                    assert min(K, len(near)-1) <= sum(min(K, j) for j in F.values())
                if len(F) != 1 or not full:
                    continue
                # Bad for order m iff no m-1 nontrivial matches use
                # the same reversing linear part at this anchor.
                for m in range(3, len(near)+1):
                    if max(G.values()) >= m-1:
                        continue
                    totals["bad with witnesses"] += 1
                    g = next(iter(F))
                    domain = []
                    for z in A:
                        dx = diff(z, a)
                        if any(delta(dx, diff(w, b), g) == ZERO for w in B):
                            domain.append(z)
                    mth = sorted(n2(diff(z, a)) for z in domain)[m-1]
                    closed = [z for z in domain if n2(diff(z, a)) <= mth]
                    assert set(closed).issubset(S)
                    assert rank_two(closed)


def grid_energy(m):
    """m^2 points at spacing 3m. Neighboring radii differ by >1."""
    diameter = 3*m*(m-1)*sqrt(2)
    energy = sum((m-abs(i))*(m-abs(j))/(3*m*sqrt(i*i+j*j))
                 for i in range(1-m, m) for j in range(1-m, m) if i or j)
    return diameter * energy / m**4


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that checks are enabled.")
    totals = Counter()
    grid = [(6*UNIT*i, 6*UNIT*j) for i in range(3) for j in range(3)]
    rotations = [(1, 0, 1), (0, 1, 1), (-1, 0, 1), (3, 4, 5),
                 (5, -12, 13), (65535, 512, 65537)]
    for size in range(2, 10):
        for A in combinations(grid, size):
            exercise(A, A, rotations, totals)
    thin = [(0, 0), (10*UNIT, 2), (30*UNIT, 0), (70*UNIT, 1)]
    exercise(thin, [(x, -y) for x, y in thin], rotations, totals)
    integer_line = [(UNIT*j, 0) for j in range(10)]
    exercise(integer_line, integer_line, rotations, totals)
    assert totals['clouds'] == 504
    assert all(totals[k] > 0 for k in ("reversing rank two", "direct rank two",
                                       "bad with witnesses"))
    for key in sorted(totals):
        print(f"{key}: {totals[key]}")
    print("L(P) comparison (floating point, for illustration only)")
    print("    n     square grid      integer line")
    for m in (4, 8, 16, 32, 64, 128, 256):
        n = m*m
        line = (n-1) * 2 * sum((n-j)/j for j in range(1, n)) / n**2
        print(f"{n:5d}     {grid_energy(m):11.6f}       {line:11.6f}")


if __name__ == "__main__":
    main()
