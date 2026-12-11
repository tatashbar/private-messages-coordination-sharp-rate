"""Exact check of the cyclic construction of the linear message bound on random games.

For each random game (2 or 3 players, 2 to 4 states, state 0 a dominance
state, rational gains d_i(A, theta) nondecreasing in the set A of active
opponents) the program
  1. draws a random finite scheme and computes its smallest equilibrium and a
     legal activation order; the ordered lift pi (adopters of each realised
     tuple listed in activation order) is a weak ordered lift of a point of the
     closure; both weak conditions are checked on pi;
  2. forms the full-revelation ordered law pi_R (legal order in each state,
     lowest index first), the mixture pi_delta, the reserved mass
     s = delta p m / (2D) on the full order in state 0, L = max(n, floor(D(n-1)/(s m)) + 1),
     and the cyclic scheme: on each residual atom a uniform offset z in 0..L-1,
     rank l gets label 1 + ((z + l - 1) mod L), omitted players get the low
     label 0; reserved mass split over the n-1 atoms (state 0, all labels r);
  3. computes the smallest equilibrium of that scheme by strict activation
     from all-low (worklist, exact) and checks: the law equals the projection
     of pi_delta exactly; TV to the projection of pi is <= delta; at most L+1
     labels per player; the activation in increasing label order with only
     the lower labels active is strictly positive at every label (the proof's
     order); every low label has final numerator <= 0.
Any failure is written to cyclic_failure_<k>.txt and reported.
Exact arithmetic throughout (fractions.Fraction); seeded random numbers.
"""
import random
import sys
import time
from fractions import Fraction as F
from collections import defaultdict
from itertools import product


def make_game(rng, n, S):
    """d[i][theta][mask] for mask over all players (bit i ignored)."""
    d = []
    for i in range(n):
        di = []
        for th in range(S):
            if th == 0:
                base = F(rng.randint(1, 2))
            else:
                base = F(rng.randint(-6, 2), rng.choice([2, 3]))
            inc = [F(rng.randint(0, 2), 2) for _ in range(n)]
            bonus = F(rng.randint(0, 1), 2)
            row = {}
            for mask in range(1 << n):
                if mask >> i & 1:
                    continue
                k = [j for j in range(n) if mask >> j & 1]
                v = base + sum((inc[j] for j in k), F(0)) + (bonus if len(k) >= 2 else 0)
                row[mask] = v
            di.append(row)
        d.append(di)
    return d


def check_monotone(d, n, S):
    for i in range(n):
        for th in range(S):
            for mask, v in d[i][th].items():
                for j in range(n):
                    if j != i and not mask >> j & 1:
                        assert d[i][th][mask | 1 << j] >= v


def smallest(pmf, d, n):
    """pmf: dict (theta, row tuple) -> mass>0.  Worklist strict activation.
    Returns active set of (i,label) and the activation order."""
    atoms = list(pmf.items())
    inc = defaultdict(list)
    for a, ((th, row), w) in enumerate(atoms):
        for i in range(n):
            inc[(i, row[i])].append(a)
    mask = [0] * len(atoms)
    num = defaultdict(F)
    for (th, row), w in atoms:
        for i in range(n):
            num[(i, row[i])] += w * d[i][th][0]
    active, order = set(), []
    queue = [v for v in num if num[v] > 0]
    while queue:
        v = queue.pop()
        if v in active or num[v] <= 0:
            continue
        active.add(v); order.append(v)
        j = v[0]
        for a in inc[v]:
            (th, row), w = atoms[a]
            old = mask[a]
            new = old | (1 << j)
            mask[a] = new
            for i in range(n):
                if i == j:
                    continue
                u = (i, row[i])
                if u in active:
                    continue
                oi, ni = old & ~(1 << i), new & ~(1 << i)
                delta = w * (d[i][th][ni] - d[i][th][oi])
                if delta:
                    num[u] += delta
                    if num[u] > 0:
                        queue.append(u)
    return active, order


def final_numerators(pmf, d, n, active):
    num = defaultdict(F)
    for (th, row), w in pmf.items():
        m = 0
        for j in range(n):
            if (j, row[j]) in active:
                m |= 1 << j
        for i in range(n):
            num[(i, row[i])] += w * d[i][th][m & ~(1 << i)]
    return num


def lift_of(pmf, n, active, order):
    pos = {v: k for k, v in enumerate(order)}
    lift = defaultdict(F)
    for (th, row), w in pmf.items():
        ad = [i for i in range(n) if (i, row[i]) in active]
        ad.sort(key=lambda i: pos[(i, row[i])])
        lift[(th, tuple(ad))] += w
    return dict(lift)


def seq_and_low(lift, d, n):
    S, Lo = [F(0)] * n, [F(0)] * n
    for (th, g), w in lift.items():
        A = 0
        for j in g:
            A |= 1 << j
        pred = 0
        for i in g:
            S[i] += w * d[i][th][pred]
            pred |= 1 << i
        for i in range(n):
            if i not in g:
                Lo[i] += w * d[i][th][A]
    return S, Lo


def proj(lift, n):
    out = defaultdict(F)
    for (th, g), w in lift.items():
        out[(th, tuple(int(i in g) for i in range(n)))] += w
    return out


def tv(x, y):
    return sum((abs(x.get(k, 0) - y.get(k, 0)) for k in set(x) | set(y)), F(0)) / 2


def one_game(rng, k, deltas, log):
    n = rng.choice([2, 3])
    S = rng.choice([2, 3, 4])
    d = make_game(rng, n, S)
    check_monotone(d, n, S)
    wts = [rng.randint(3, 4)] + [rng.randint(1, 3) for _ in range(S - 1)]
    prior = [F(w, sum(wts)) for w in wts]
    # random finite scheme
    ntypes = [rng.choice([2, 3]) for _ in range(n)]
    pmf = defaultdict(F)
    for th in range(S):
        rows = list(product(*[range(t) for t in ntypes]))
        ws = [rng.choice([0, 0, 1, 2, 3, 5]) for _ in rows]
        if sum(ws) == 0:
            ws[0] = 1
        tot = sum(ws)
        for r, w in zip(rows, ws):
            if w:
                pmf[(th, r)] += prior[th] * F(w, tot)
    act, order = smallest(pmf, d, n)
    lift = lift_of(pmf, n, act, order)
    S_, Lo = seq_and_low(lift, d, n)
    assert all(v >= 0 for v in S_) and all(v <= 0 for v in Lo), "lift not weakly obedient"
    nu = proj(lift, n)
    D = max(abs(v) for i in range(n) for th in range(S) for v in d[i][th].values())
    m = min(d[i][0][0] for i in range(n))
    p = prior[0]
    # full revelation
    lr = {}
    for th in range(S):
        g, A = [], 0
        while True:
            opts = [i for i in range(n) if i not in g and d[i][th][A] > 0]
            if not opts:
                break
            g.append(opts[0]); A |= 1 << opts[0]
        lr[(th, tuple(g))] = prior[th]
    full0 = [key for key in lr if key[0] == 0][0]
    assert len(full0[1]) == n
    nadopt = sum(1 for (th, g) in lift if g)
    res = []
    for delta in deltas:
        mix = defaultdict(F)
        for key, w in lift.items():
            mix[key] += (1 - delta) * w
        for key, w in lr.items():
            mix[key] += delta * w
        s = delta * p * m / (2 * D)
        resid = dict(mix)
        resid[full0] -= s
        assert resid[full0] >= 0
        L = max(n, int(D * (n - 1) / (s * m)) + 1)
        assert L > D * (n - 1) / (s * m)
        sch = defaultdict(F)
        for (th, g), w in resid.items():
            if w == 0:
                continue
            if not g:
                sch[(th, (0,) * n)] += w
                continue
            for z in range(L):
                row = [0] * n
                for l, i in enumerate(g, 1):
                    row[i] = 1 + (z + l - 1) % L
                sch[(th, tuple(row))] += w / L
        for r in range(1, n):
            sch[(0, (r,) * n)] += s / (n - 1)
        # prior marginals
        marg = defaultdict(F)
        for (th, row), w in sch.items():
            marg[th] += w
        assert all(marg[th] == prior[th] for th in range(S))
        a2, o2 = smallest(sch, d, n)
        law = defaultdict(F)
        for (th, row), w in sch.items():
            law[(th, tuple(int((i, row[i]) in a2) for i in range(n)))] += w
        want = proj(mix, n)
        ok_law = {k_: v for k_, v in law.items() if v} == {k_: v for k_, v in want.items() if v}
        err = tv(law, nu)
        labels = [len({row[i] for (th, row) in sch}) for i in range(n)]
        # proof's order: label r with all labels < r active
        inc = defaultdict(list)
        for (th, row), w in sch.items():
            for i in range(n):
                inc[(i, row[i])].append((th, row, w))
        ok_order = True
        for r in range(1, L + 1):
            for i in range(n):
                if (i, r) not in inc:
                    continue
                v = F(0)
                for th, row, w in inc[(i, r)]:
                    A = 0
                    for j in range(n):
                        if j != i and 1 <= row[j] < r:
                            A |= 1 << j
                    v += w * d[i][th][A]
                if v <= 0:
                    ok_order = False
        fn = final_numerators(sch, d, n, a2)
        ok_low = all(fn[(i, 0)] <= 0 for i in range(n) if (i, 0) in fn)
        ok_act = all(fn[v] > 0 for v in a2)
        ok = ok_law and err <= delta and max(labels) <= L + 1 and ok_order and ok_low and ok_act
        res.append((delta, L, labels, err, ok))
        if not ok:
            with open('cyclic_failure_%d.txt' % k, 'w') as fh:
                fh.write(repr(dict(n=n, S=S, prior=prior, d=d, lift=lift, delta=delta, L=L,
                                   ok_law=ok_law, err=err, labels=labels, ok_order=ok_order,
                                   ok_low=ok_low, ok_act=ok_act)))
    nfull = sum(1 for (th, g) in lift if len(g) == n)
    line = "game %2d: n=%d states=%d p=%s m=%s D=%s lift atoms=%d (empty %d, partial %d, full %d) | " % (
        k, n, S, p, m, D, len(lift), len(lift) - nadopt, nadopt - nfull, nfull)
    line += "; ".join("delta=%s L=%d labels=%s TV=%.4f %s" % (dl, L, max(lb), float(e), "ok" if o else "FAIL")
                      for dl, L, lb, e, o in res)
    log(line)
    return all(o for *_, o in res)


def main():
    t0 = time.time()
    games = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    rng = random.Random(20261211)
    deltas = [F(1, 2), F(1, 5), F(1, 20)]
    fails = 0
    for k in range(games):
        if not one_game(rng, k, deltas, lambda s: (print(s), sys.stdout.flush())):
            fails += 1
    print("games %d, deltas 1/2, 1/5, 1/20; failures %d; time %.1f s" % (games, fails, time.time() - t0))
    print("ALL CHECKS PASSED" if fails == 0 else "FAILURES FOUND")


if __name__ == "__main__":
    main()
