"""Exact lower-bound test for the three-state game at a fixed message cap K.

Two players, states G, C, B with prior (p, c, q); gains G -> 1, C -> -cold,
B -> -1 against low, rho against high.  Target: 11 in B, 00 in G and C.

Every finite scheme with at most K labels per player has a smallest
equilibrium given by a set H of adopting labels and a legal (strict)
activation order of H.  By relabelling, player i's adopting labels are
0..h_i-1 in its own activation order; a chart is (h_0, h_1, interleaving).
For each chart:
  LP1  maximise xi subject to: prior, every adopting label's activation
       numerator (given the earlier labels of the order) >= xi, every
       non-adopting label's final numerator <= 0, x >= 0, xi <= 1.
       The chart is realised by some scheme iff max xi > 0.
  LP2  for a realised chart, minimise the error (probability of a wrong
       action profile) subject to the same constraints with xi = 0.
       By convexity this is the infimum of the error over the chart.
  LP3  with the error fixed at the overall minimum, maximise xi again:
       the minimum is attained by an actual scheme iff some chart gives xi > 0.
The program solves every LP with an exact two-phase simplex in Fractions
(Bland's rule) and reports the least error against the formula
1/2 (K <= 2) and q/Psi_{2K-2}(rho) (K >= 3).  If scipy is present it also
re-solves each LP2 in floating point as a cross-check (not needed for the result).
"""
import sys
import time
from fractions import Fraction as F
from itertools import combinations, product


# ---------------------------------------------------------------- exact simplex
def simplex_min(cost, A, b):
    """min cost.x s.t. A x = b, x >= 0 (exact).  Returns (status, value, x)."""
    m, n = len(A), len(cost)
    A = [row[:] for row in A]
    b = b[:]
    for i in range(m):
        if b[i] < 0:
            A[i] = [-v for v in A[i]]
            b[i] = -b[i]
    # tableau with artificials n..n+m-1
    T = [A[i] + [F(1) if k == i else F(0) for k in range(m)] + [b[i]] for i in range(m)]
    basis = [n + i for i in range(m)]
    ncol = n + m

    def run(c, allowed):
        while True:
            # reduced costs
            cb = [c[j] for j in basis]
            enter = None
            for j in range(ncol):
                if not allowed[j] or j in basis:
                    continue
                rc = c[j] - sum((cb[i] * T[i][j] for i in range(len(T)) if T[i][j] != 0), F(0))
                if rc < 0:
                    enter = j
                    break
            if enter is None:
                return 'opt'
            best, leave = None, None
            for i in range(len(T)):
                a = T[i][enter]
                if a > 0:
                    r = T[i][-1] / a
                    if best is None or r < best or (r == best and basis[i] < basis[leave]):
                        best, leave = r, i
            if leave is None:
                return 'unbounded'
            pivot(leave, enter)

    def pivot(r, j):
        piv = T[r][j]
        T[r] = [v / piv for v in T[r]]
        for i in range(len(T)):
            if i != r and T[i][j] != 0:
                f = T[i][j]
                Ti, Tr = T[i], T[r]
                T[i] = [Ti[k] - f * Tr[k] for k in range(len(Tr))]
        basis[r] = j

    c1 = [F(0)] * n + [F(1)] * m
    run(c1, [True] * ncol)
    if sum((T[i][-1] for i in range(len(T)) if basis[i] >= n), F(0)) > 0:
        return 'infeasible', None, None
    # drive artificials out
    i = 0
    while i < len(T):
        if basis[i] >= n:
            jj = next((j for j in range(n) if T[i][j] != 0), None)
            if jj is None:
                del T[i]; del basis[i]
                continue
            pivot(i, jj)
        i += 1
    c2 = list(cost) + [F(0)] * m
    st = run(c2, [True] * n + [False] * m)
    if st == 'unbounded':
        return 'unbounded', None, None
    x = [F(0)] * n
    for i, j in enumerate(basis):
        if j < n:
            x[j] = T[i][-1]
    return 'opt', sum((cost[j] * x[j] for j in range(n)), F(0)), x


# ---------------------------------------------------------------- the game
STATES = ('G', 'C', 'B')


def psi(T, rho):
    return 1 + (1 + rho) * sum((rho ** j for j in range(T - 2)), F(0))


def build(K, h, seq, prior, rho, cold, mode, err_fix=None):
    """Variables x[theta,t0,t1] (3K^2), then xi (if mode xi), then slacks.
    seq: list of players giving the interleaving of activations."""
    idx = {}
    for th in STATES:
        for t0 in range(K):
            for t1 in range(K):
                idx[(th, t0, t1)] = len(idx)
    nx = len(idx)
    use_xi = mode in ('xi', 'xi_fix')
    rows, rhs = [], []
    nslack = 0
    ineq = []  # (coef dict over x, xi coefficient, sense)  sense: '>=' or '<='

    def d(th, opp_high):
        if th == 'G':
            return F(1)
        if th == 'C':
            return -cold
        return rho if opp_high else F(-1)
    # activation order
    count = [0, 0]
    order = []
    for pl in seq:
        order.append((pl, count[pl])); count[pl] += 1
    assert count == list(h)
    pos = {v: k for k, v in enumerate(order)}
    for k, (pl, t) in enumerate(order):
        coef = {}
        for (th, t0, t1), col in idx.items():
            own, opp = (t0, t1) if pl == 0 else (t1, t0)
            if own != t:
                continue
            opp_type = (1 - pl, opp)
            opp_high = opp_type in pos and pos[opp_type] < k
            coef[col] = d(th, opp_high)
        ineq.append((coef, -1 if use_xi else 0, '>='))  # num - xi >= 0
    for pl in (0, 1):
        for t in range(h[pl], K):
            coef = {}
            for (th, t0, t1), col in idx.items():
                own, opp = (t0, t1) if pl == 0 else (t1, t0)
                if own != t:
                    continue
                coef[col] = d(th, opp < h[1 - pl])
            ineq.append((coef, 0, '<='))
    good = {}
    for (th, t0, t1), col in idx.items():
        hi0, hi1 = t0 < h[0], t1 < h[1]
        if (th in ('G', 'C') and not hi0 and not hi1) or (th == 'B' and hi0 and hi1):
            good[col] = F(1)
    nvar = nx + (1 if use_xi else 0) + len(ineq) + (1 if use_xi else 0)
    xi_col = nx if use_xi else None
    A, b = [], []
    for th, pr in zip(STATES, prior):
        row = [F(0)] * nvar
        for (s, t0, t1), col in idx.items():
            if s == th:
                row[col] = F(1)
        A.append(row); b.append(pr)
    sc = nx + (1 if use_xi else 0)
    for coef, xic, sense in ineq:
        row = [F(0)] * nvar
        for col, v in coef.items():
            row[col] = v
        if use_xi:
            row[xi_col] = F(xic)
        row[sc] = F(-1) if sense == '>=' else F(1)
        sc += 1
        A.append(row); b.append(F(0))
    if use_xi:
        row = [F(0)] * nvar
        row[xi_col] = F(1); row[sc] = F(1)
        A.append(row); b.append(F(1))
    if mode == 'xi_fix':  # error fixed: sum good = 1 - err_fix
        row = [F(0)] * nvar
        for col in good:
            row[col] = F(1)
        A.append(row); b.append(1 - err_fix)
    cost = [F(0)] * nvar
    if use_xi:
        cost[xi_col] = F(-1)
    else:
        for col in good:
            cost[col] = F(-1)
    return cost, A, b, nx


def charts(K):
    for h0 in range(K + 1):
        for h1 in range(K + 1):
            n = h0 + h1
            for pos0 in combinations(range(n), h0):
                seq = [0 if k in pos0 else 1 for k in range(n)]
                yield (h0, h1), seq


def solve_case(K, prior, rho, cold, scipy_check):
    best, best_chart = None, None
    n_ch = n_real = 0
    fl_best = None
    for h, seq in charts(K):
        n_ch += 1
        cost, A, b, nx = build(K, h, seq, prior, rho, cold, 'xi')
        st, val, x = simplex_min(cost, A, b)
        if st != 'opt' or -val <= 0:
            continue
        n_real += 1
        cost, A, b, nx = build(K, h, seq, prior, rho, cold, 'err')
        st, val, x = simplex_min(cost, A, b)
        assert st == 'opt'
        err = 1 + val
        if best is None or err < best:
            best, best_chart = err, (h, seq)
        if scipy_check is not None:
            r = scipy_check([float(v) for v in cost], [[float(v) for v in row] for row in A], [float(v) for v in b])
            if r is not None:
                assert abs((1 + r) - float(err)) < 1e-7, (h, seq, err, r)
                fl_best = 1 + r if fl_best is None else min(fl_best, 1 + r)
    # attainment
    attained = False
    for h, seq in charts(K):
        cost, A, b, nx = build(K, h, seq, prior, rho, cold, 'xi_fix', err_fix=best)
        st, val, x = simplex_min(cost, A, b)
        if st == 'opt' and -val > 0:
            attained = True
            break
    return best, best_chart, attained, n_ch, n_real


def get_scipy():
    try:
        from scipy.optimize import linprog
    except Exception:
        return None

    def f(c, A, b):
        r = linprog(c, A_eq=A, b_eq=b, bounds=[(0, None)] * len(c), method='highs')
        return r.fun if r.status == 0 else None
    return f


def main():
    t0 = time.time()
    sc = get_scipy()
    print("scipy floating cross-check:", "on" if sc else "off (scipy not found)")
    cases = []
    for rho in [F(1, 2), F(1), F(2)]:
        for K in (2, 3, 4):
            cases.append(((F(1, 4), F(1, 4), F(1, 2)), rho, F(1), K))
    for K in (2, 3, 4):
        cases.append(((F(1, 3), F(1, 3), F(1, 3)), F(2), F(2), K))
    bad = []
    for prior, rho, cold, K in cases:
        t1 = time.time()
        best, chart, att, nch, nre = solve_case(K, prior, rho, cold, sc)
        q = prior[2]
        if K <= 2:
            formula = q  # all-low error; equals 1/2 for the main prior
        else:
            formula = q / psi(2 * K - 2, rho)
        ok = (best == formula)
        line = ("prior(G,C,B)=(%s,%s,%s) cold=%s rho=%s K=%d: least error %s, formula %s, %s; attained: %s; charts %d, realised %d; best chart h=%s order=%s; %.1fs"
                % (prior[0], prior[1], prior[2], cold, rho, K, best, formula, "EQUAL" if ok else "DIFFERENT",
                   att, nch, nre, chart[0], ''.join(map(str, chart[1])), time.time() - t1))
        print(line)
        sys.stdout.flush()
        if not ok:
            bad.append(line)
    print("time %.1f s" % (time.time() - t0))
    print("ALL EQUAL TO FORMULA" if not bad else "MISMATCHES: %d" % len(bad))


if __name__ == "__main__":
    main()
