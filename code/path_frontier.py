"""Exact check of the alternating-path construction for the three-state game.

Game: two players, states G, C, B.  Gain from adopting: G -> +1, C -> -cold,
B -> -1 against a low opponent and rho against a high opponent.
Target: both high in B, both low in G and C.

For each (prior, cold, rho, K) the program builds the path scheme of the
exact-frontier theorem, computes the smallest equilibrium (strict activation
from all-low) and the largest equilibrium (deactivation from all-high), and
checks: prior marginals, smallest == largest (unique equilibrium), all
2K-2 path types adopt in path order with the gain (1-lam)(g_j+rho x_{j-1}),
exactly K types per player, error exactly s, and q/Psi < s.
It also checks the closed forms of the corollary, the parameters (1/3,1/3,1/3),
cold 2, rho 2 formula 1/[3(3*2^(2K-4)-2)], the tau form of Psi, the margin
(rho-1)/2, and the unconditional-action example (rho=1, K=3).
All arithmetic is exact (fractions.Fraction).
"""
import sys
import time
from fractions import Fraction as F
from collections import defaultdict


def gain(theta, own_opp_high, rho, cold):
    if theta == 'G':
        return F(1)
    if theta == 'C':
        return -cold
    return rho if own_opp_high else F(-1)


def numerators(pmf, active, rho, cold):
    """Unconditional gain numerator of every type (i, label) given active set."""
    num = defaultdict(F)
    for (theta, t0, t1), w in pmf.items():
        num[(0, t0)] += w * gain(theta, (1, t1) in active, rho, cold)
        num[(1, t1)] += w * gain(theta, (0, t0) in active, rho, cold)
    return num


def smallest(pmf, rho, cold):
    active, order = set(), []
    types = set()
    for (theta, t0, t1) in pmf:
        types.add((0, t0)); types.add((1, t1))
    while True:
        num = numerators(pmf, active, rho, cold)
        new = sorted(v for v in types if v not in active and num[v] > 0)
        if not new:
            break
        v = new[0]  # one at a time, to record a legal order
        active.add(v); order.append(v)
    return active, order


def largest(pmf, rho, cold):
    types = set()
    for (theta, t0, t1) in pmf:
        types.add((0, t0)); types.add((1, t1))
    active = set(types)
    while True:
        num = numerators(pmf, active, rho, cold)
        drop = [v for v in active if num[v] < 0]
        if not drop:
            break
        active.discard(sorted(drop)[0])
    return active


def law_of(pmf, active):
    law = defaultdict(F)
    for (theta, t0, t1), w in pmf.items():
        law[(theta, int((0, t0) in active), int((1, t1) in active))] += w
    return law


def tv(x, y):
    keys = set(x) | set(y)
    return sum((abs(x.get(k, 0) - y.get(k, 0)) for k in keys), F(0)) / 2


def psi(T, rho):
    return 1 + (1 + rho) * sum((rho ** j for j in range(T - 2)), F(0))


def path_scheme(K, rho, lam, p, q, c):
    """Path types k=1..T, owner (k-1)%2, label ceil(k/2); low label 0.
    x_j = lam (g_j + rho x_{j-1}) with g_1=g_2=s, the rest 0; s fixed by sum x = q."""
    T = 2 * K - 2
    unit = []  # x_j / s
    prev = F(0)
    for j in range(1, T):
        g = 1 if j <= 2 else 0
        prev = lam * (g + rho * prev)
        unit.append(prev)
    s = q / sum(unit)
    xs = [s * u for u in unit]
    owner = lambda k: (k - 1) % 2
    label = lambda k: (k + 1) // 2

    def tup(k1, k2):
        t = [None, None]
        t[owner(k1)] = label(k1); t[owner(k2)] = label(k2)
        return tuple(t)
    pmf = defaultdict(F)
    pmf[('G',) + tup(1, 2)] += s
    for j in range(1, T):
        pmf[('B',) + tup(j, j + 1)] += xs[j - 1]
    pmf[('G', 0, 0)] += p - s
    pmf[('C', 0, 0)] += c
    assert all(w > 0 for w in pmf.values()), "nonpositive mass"
    return dict(pmf), s, xs, T, owner, label


def check_path(K, rho, p, q, c, cold, lam):
    pmf, s, xs, T, owner, label = path_scheme(K, rho, lam, p, q, c)
    marg = defaultdict(F)
    for (theta, _, _), w in pmf.items():
        marg[theta] += w
    assert dict(marg) == {'G': p, 'B': q, 'C': c}
    act, order = smallest(pmf, rho, cold)
    big = largest(pmf, rho, cold)
    assert act == big, "smallest != largest"
    path_types = [(owner(k), label(k)) for k in range(1, T + 1)]
    assert set(path_types) == act and len(act) == T
    # path order is legal with the stated gains
    active = set()
    for k in range(1, T + 1):
        num = numerators(pmf, active, rho, cold)[path_types[k - 1]]
        g = s if k <= 2 else 0
        xprev = xs[k - 2] if k >= 2 else 0
        if k < T:
            assert num == (1 - lam) * (g + rho * xprev), (K, k)
        else:
            assert num == g + rho * xprev and num > 0
        active.add(path_types[k - 1])
    nt = [len({t for (th, t0, t1) in pmf for (i, t) in ((0, t0), (1, t1)) if i == pl}) for pl in (0, 1)]
    assert nt == [K, K], nt
    target = {('G', 0, 0): p, ('C', 0, 0): c, ('B', 1, 1): q}
    err = tv(law_of(pmf, act), target)
    assert err == s
    bound = q / psi(T, rho)
    assert bound < s < p
    return s, bound


def main():
    t0 = time.time()
    lam = 1 - F(1, 10 ** 6)
    n = 0
    worst = F(0)
    for (p, q, c, cold) in [(F(1, 4), F(1, 2), F(1, 4), F(1)), (F(1, 3), F(1, 3), F(1, 3), F(2))]:
        for rho in [F(1, 4), F(1, 2), F(1), F(3, 2), F(2), F(3)]:
            for K in range(3, 13):
                s, bound = check_path(K, rho, p, q, c, cold, lam)
                worst = max(worst, s / bound)
                n += 1
    print("path constructions checked:", n, "(K=3..12, rho in 1/4,1/2,1,3/2,2,3, two priors)")
    print("  all: unique equilibrium, 2K-2 adopting types in path order, K types per player, error = s > q/Psi")
    print("  largest s/(q/Psi) over all cases: %.8f" % float(worst))

    # closed forms
    for K in range(3, 41):
        T = 2 * K - 2
        assert F(1, 2) / psi(T, F(1)) == F(1, 2 * (4 * K - 7))
        assert F(1, 3) / psi(T, F(2)) == F(1, 3 * (3 * 2 ** (2 * K - 4) - 2))
        for tau in [F(1, 7), F(1, 2), F(1), F(5, 2)]:
            assert psi(T, 1 + tau) == ((2 + tau) * (1 + tau) ** (T - 2) - 2) / tau
    print("closed forms: rho=1 gives 1/[2(4K-7)]; q=1/3, rho=2 gives 1/[3(3*2^(2K-4)-2)]; tau form of Psi: K=3..40 exact")
    for rho in [F(1, 4), F(1, 2), F(3, 4)]:
        e = [F(1, 2) / psi(2 * K - 2, rho) for K in range(3, 41)]
        lim = (1 - rho) / 4
        assert all(a > b > lim for a, b in zip(e, e[1:]))
        r = [(e[k + 1] - lim) / (e[k] - lim) for k in range(len(e) - 1)]
        print("  rho=%s: e_K decreases to (1-rho)/4=%s; (e_40-lim)/(e_39-lim)=%.6f (rho^2=%.6f)"
              % (rho, lim, float(r[-1]), float(rho ** 2)))
    for rho in [F(3, 2), F(2), F(3)]:
        e = [F(1, 2) / psi(2 * K - 2, rho) for K in range(3, 41)]
        print("  rho=%s: e_40/e_39=%.6f (rho^-2=%.6f)" % (rho, float(e[-1] / e[-2]), float(rho ** -2)))
    # margin (rho-1)/2 for 1<=rho<=2: lift puts a on order (0,1), q-a on (1,0) in B
    for rho in [F(1), F(5, 4), F(3, 2), F(2)]:
        q = F(1, 2)
        best = max(min(-a + (q - a) * rho, -(q - a) + a * rho) / q for a in [q * F(k, 1000) for k in range(1001)])
        assert best == (rho - 1) / 2
    print("margin: best min conditional sequential margin over B-order splits = (rho-1)/2 (grid of 1001 splits, rho in 1,5/4,3/2,2)")

    # unconditional-action example: rho=1, K=3, G 1/4 and B 1/4 on a four-type path
    rho, cold = F(1), F(1)
    x1, x2, x3 = F(1, 10), F(1, 12), F(1, 15)
    pmf = {('G', 1, 1): F(1, 4), ('B', 1, 1): x1, ('B', 2, 1): x2, ('B', 2, 2): x3,
           ('B', 0, 0): F(1, 2) - x1 - x2 - x3, ('C', 0, 0): F(1, 4)}
    act, order = smallest(pmf, rho, cold)
    assert act == {(0, 1), (1, 1), (0, 2), (1, 2)}
    big = largest(pmf, rho, cold)
    print("unconditional example: largest equilibrium adopts", sorted(big),
          "(pooled low types are indifferent when both high: B 1/4 * rho - C 1/4 = 0; the text claims only the smallest equilibrium here)")
    law = law_of(pmf, act)
    marg = defaultdict(F)
    for (th, a0, a1), w in law.items():
        marg[(a0, a1)] += w
    assert dict(marg) == {(1, 1): F(1, 2), (0, 0): F(1, 2)}
    target = {('G', 0, 0): F(1, 4), ('C', 0, 0): F(1, 4), ('B', 1, 1): F(1, 2)}
    print("unconditional example (rho=1, K=3): smallest-equilibrium action law 11:1/2, 00:1/2 exactly; state-action error",
          tv(law, target))
    print("time %.1f s" % (time.time() - t0))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
