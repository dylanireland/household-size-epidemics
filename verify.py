# First check of the paper "Stochastically larger households do not always make an epidemic larger".
# Python 3.8 or later, no other packages, less than a minute. The last line is CONFIRMED, or the program stops with an error.
#
# The program starts from the rules of the epidemic in one household. A person makes a random number X_L of contacts, each with
# a uniformly chosen other member. The law of X_L is given by its generating function f(s) = E s^(X_L), because the contacts
# of a person all lie in a given set of i of the k-1 other members with probability f(i/(k-1)).
# Numbers that are printed as fractions are exact. Exponentials are computed with 50 digits.
import json
import os
import random
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product
from math import comb

getcontext().prec = 50


# ---------------------------------------------------------------- laws of the number of local contacts

def poisson64(s):
    """Poisson with mean log 64: f(s) = 64^(s-1), rational at the points that are needed here."""
    e = 6 * (1 - F(s))
    if e.denominator != 1:
        raise ValueError('not rational')
    return F(1, 2 ** e.numerator)


def geometric(m):
    """Geometric with mean m. This is a mixed Poisson law, with an exponentially distributed infectious period."""
    return lambda s: 1 / (1 + m * (1 - F(s)))


def finite(weights):
    return lambda s: sum(w * F(s) ** j for j, w in enumerate(weights))


def mixture(f, g, p):
    return lambda s: p * f(s) + (1 - p) * g(s)


LOG_CONVEX = {'geometric, mean 1/3': geometric(F(1, 3)), 'geometric, mean 1': geometric(F(1)), 'geometric, mean 4': geometric(F(4)),
              'sum of two geometric, mean 2': lambda s: geometric(F(1))(s) ** 2,
              '0 or geometric with mean 6': mixture(geometric(F(6)), finite([F(1)]), F(1, 2))}
OTHER = {'always 1': finite([0, F(1)]), 'always 2': finite([0, 0, F(1)]), '0 or 1': finite([F(1, 3), F(2, 3)]),
         '1 or 5': finite([0, F(1, 2), 0, 0, 0, F(1, 2)]), 'at most 3': finite([F(1, 10), F(1, 5), F(3, 10), F(2, 5)])}


# ---------------------------------------------------------------- one household

def set_weights(f, k):
    """w[a] = probability that the set of members contacted by a person is a given set of a of the k-1 others."""
    below = [f(F(i, k - 1)) for i in range(k)]
    return [sum((-1) ** (a - i) * comb(a, i) * below[i] for i in range(a + 1)) for a in range(k)]


def all_lists(f, k):
    """Laws of R (cases caused by member 0) and S (members who would infect member 0), over all choices of all contacts."""
    R, S = [F(0)] * (k + 1), [F(0)] * (k + 1)
    if k == 1:
        return [F(0), F(1)], [F(0), F(1)]
    w = set_weights(f, k)
    assert sum(comb(k - 1, a) * w[a] for a in range(k)) == 1 and min(w) >= 0
    options = []
    for i in range(k):
        others = [j for j in range(k) if j != i]
        options.append([(sum(1 << others[b] for b in range(k - 1) if m >> b & 1), w[bin(m).count('1')])
                        for m in range(1 << (k - 1)) if w[bin(m).count('1')]])
    for choice in product(*options):
        weight = F(1)
        for _, p in choice:
            weight *= p
        out = [c[0] for c in choice]
        reached, before = 1, 0
        while reached != before:
            before = reached
            for i in range(k):
                if before >> i & 1:
                    reached |= out[i]
        sources, before = 1, 0
        while sources != before:
            before = sources
            for i in range(k):
                if out[i] & before:
                    sources |= 1 << i
        R[bin(reached).count('1')] += weight
        S[bin(sources).count('1')] += weight
    return R, S


def cases(f, k):
    """Law of R_k: the infected members are handled one after the other. If f(s) = E x^(X_G) s^(X_L), the list contains
    E x^(C_k) on the events R_k = 1, ..., k."""
    if k == 1:
        return [F(0), f(F(1))]
    out, state = [F(0)] * (k + 1), {1: F(1)}
    for handled in range(1, k + 1):
        new = {}
        for y, w in state.items():
            rest = k - y
            for m in range(rest + 1):       # contacts with m given members who are not yet infected, and with no other such member
                h = sum((-1) ** j * comb(m, j) * f(1 - F(rest - m + j, k - 1)) for j in range(m + 1)) * comb(rest, m) * w
                if y + m == handled:
                    out[y + m] += h
                elif h:
                    new[y + m] = new.get(y + m, 0) + h
        state = new
    assert not state
    return out


def sources(f, k):
    """Law of S_k by the search in the proof of Lemma 4.3: the members found are taken one after the other."""
    if k == 1:
        return [0, 1]
    out, state = [0] * (k + 1), {1: 1}
    for j in range(k):
        q = f(1 - F(j + 1, k - 1)) / f(1 - F(j, k - 1)) if j < k - 1 else 1
        new = {}
        for y, w in state.items():
            for m in range(k - y + 1):
                h = w * comb(k - y, m) * (1 - q) ** m * q ** (k - y - m)
                if y + m == j + 1:
                    out[y + m] += h
                elif h:
                    new[y + m] = new.get(y + m, 0) + h
        state = new
    assert not state
    return out


mean = lambda law: sum(i * w for i, w in enumerate(law))
tail = lambda law, j: sum(law[j + 1:])


def test_household():
    # the formula for the contacts of one person, against the list of all sequences of contacts
    f = OTHER['at most 3']
    for k in (2, 3, 4):
        count = {}
        for x, p in enumerate((F(1, 10), F(1, 5), F(3, 10), F(2, 5))):
            for seq in product(range(k - 1), repeat=x):
                a = frozenset(seq)
                count[a] = count.get(a, 0) + p / (k - 1) ** x
        w = set_weights(f, k)
        assert all(p == w[len(a)] for a, p in count.items()) and sum(count.values()) == 1
    laws = dict(LOG_CONVEX, **OTHER)
    laws['Poisson, mean log 64'] = poisson64
    for name, f in laws.items():
        for k in (1, 2, 3, 4):
            R, S = all_lists(f, k)
            assert R == cases(f, k) and S == sources(f, k) and sum(R) == sum(S) == 1 and mean(R) == mean(S), (name, k)
    # the example of Section 1.1: every person makes exactly one contact, three members
    R, S = all_lists(OTHER['always 1'], 3)
    assert R == [0, 0, F(1, 2), F(1, 2)] and S == [0, F(1, 4), 0, F(3, 4)] and mean(R) == mean(S) == F(5, 2)
    print('households of 1 to 4 members: %d laws of X_L, all choices of all contacts' % len(laws))


def log_convex(f):
    grid = [F(i, 24) for i in range(25)]
    return f(F(0)) > 0 and all(f(a) * f(c) >= f(b) ** 2 for a, b, c in zip(grid, grid[1:], grid[2:]))


def test_lemmas(top=8):
    """Lemmas 4.2 and 4.3 for households of up to `top` members."""
    pairs = {}      # joint laws of (X_G, X_L): g(x) is the function s -> E x^(X_G) s^(X_L)
    for name, f in dict(LOG_CONVEX, **OTHER).items():
        pairs[name + ', X_G independent'] = lambda x, f=f: (lambda s: (2 + x) / 3 * f(s))
    pairs['(3,0) or (0,4)'] = lambda x: (lambda s: (x ** 3 + F(s) ** 4) / 2)
    pairs['(0,0), (1,1) or (5,3)'] = lambda x: (lambda s: (1 + x * F(s) + x ** 5 * F(s) ** 3) / 3)
    for name, g in pairs.items():
        for x in (F(1, 10), F(1, 2), F(9, 10)):
            v = [sum(cases(g(x), k)) for k in range(1, top + 1)]
            assert all(b < a for a, b in zip(v, v[1:])), name
    fails = 0
    for name, f in dict(LOG_CONVEX, **OTHER).items():
        R = [cases(f, k) for k in range(1, top + 1)]
        S = [sources(f, k) for k in range(1, top + 1)]
        assert [mean(r) for r in R] == [mean(s) for s in S]
        assert all(mean(a) < mean(b) for a, b in zip(R, R[1:]))
        assert all(tail(a, j) <= tail(b, j) for a, b in zip(R, R[1:]) for j in range(top))
        ordered = all(tail(a, j) <= tail(b, j) for a, b in zip(S, S[1:]) for j in range(top))
        if name in LOG_CONVEX:
            assert log_convex(f) and ordered
        else:
            assert not log_convex(f)
            fails += not ordered
    assert fails >= 1        # without the assumption on f the lemma can fail, as Ball, Britton and Neal showed for X_L = 1
    print('Lemmas 4.2 and 4.3: households of up to %d members, %d laws of (X_G, X_L); without log-convexity S fails to increase for '
          '%d of %d laws' % (top, len(pairs), fails, len(OTHER)))


# ---------------------------------------------------------------- populations

def persons(a):
    """From the fractions of households of each size to the fractions of persons who live in households of each size."""
    m = sum(k * w for k, w in a.items())
    return {k: k * w / m for k, w in a.items()}


def final_size(P, S, mu, check=True):
    """Largest solution in [0,1] of 1 - z = sum P_k E exp(-mu z S_k). The function 1 - z - sum is concave and is 0 at z = 0."""
    P = {k: Decimal(F(p).numerator) / F(p).denominator for k, p in P.items()}
    law = {k: [Decimal(F(w).numerator) / F(w).denominator for w in S[k]] for k in P}
    mu = Decimal(mu)
    if mu * sum(P[k] * mean(law[k]) for k in P) <= 1:
        return Decimal(0)

    def G(z):
        u = (-mu * z).exp()
        total = Decimal(0)
        for k in P:
            v = Decimal(0)
            for w in reversed(law[k]):
                v = v * u + w
            total += P[k] * v
        return 1 - z - total
    lo, hi = Decimal('1e-20'), Decimal(1)
    assert G(lo) > 0 > G(hi)
    while hi - lo > Decimal('1e-14'):
        mid = (lo + hi) / 2
        if G(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def times(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def test_theorem_1_2(table):
    S = {k: all_lists(poisson64, k)[1] for k in (1, 2, 4)}
    assert [2048 * w for w in S[4]] == [0, 32, 18, 81, 1917] and [64 * w for w in S[2]] == [0, 1, 63]
    assert all_lists(poisson64, 4)[0] == S[4]
    H1, H2 = {1: F(1, 2), 4: F(1, 2)}, {2: F(1, 2), 4: F(1, 2)}
    P1, P2 = persons(H1), persons(H2)
    assert P1 == {1: F(1, 5), 4: F(4, 5)} and P2 == {2: F(1, 3), 4: F(2, 3)}
    r1, r2 = (sum(P[k] * mean(S[k]) for k in P) for P in (P1, P2))
    assert r1 == F(8491, 2560) and r2 == F(3337, 1024) and r1 > r2
    print('sizes 1, 4: R = %s mu_G,  sizes 2, 4: R = %s mu_G,  thresholds %.6f and %.6f' % (r1, r2, 1 / r1, 1 / r2))
    # g_1 - g_2 as a polynomial in u
    pad = lambda law: list(law) + [0] * (5 - len(law))
    g1, g2 = ([sum(P[k] * pad(S[k])[i] for k in P) for i in range(5)] for P in (P1, P2))
    right = times(times([0, 1], [1, -1]), [-112, 74, 71])
    assert [a - b for a, b in zip(g1, g2)] == [-F(9, 5120) * c for c in right]
    # the value mu_* at which both final sizes are equal
    u = (Decimal(9321).sqrt() - 37) / 71
    z = (1 - u) * (32 + 63 * u) / 32
    star = -u.ln() / z
    value = lambda g: sum(Decimal(c.numerator) / c.denominator * u ** i for i, c in enumerate(map(F, g)))
    assert abs(value(g1) - (1 - z)) < Decimal('1e-45') and abs(value(g2) - (1 - z)) < Decimal('1e-45')
    print('equal final sizes at mu_* = %.10f, z_* = %.10f, u_* = %.10f' % (star, z, u))
    assert '%.8f %.8f %.8f' % (star, z, u) == '0.41135345 0.42771507 0.83866657'
    # which final size is larger
    seen = [0, 0, 0]
    for m in range(302, 2000, 6):
        mu = Decimal(m) / 1000
        z1, z2 = final_size(P1, S, mu), final_size(P2, S, mu)
        assert (z1 > z2) == (mu < star) and z1 > 0 and (z2 > 0) == (mu * 3337 > 1024)
        seen[(z2 > 0) + (mu > star)] += 1
    assert min(seen) >= 1
    print('final sizes for %d values of mu_G: population 1 has the larger one exactly if mu_G < mu_*' % sum(seen))
    compare(table, P1, P2, S, r1, r2)


def compare(table, P1, P2, S, r1, r2):
    for mu, a, b, c, d in table:
        z1, z2 = final_size(P1, S, mu), final_size(P2, S, mu)
        now = ['%.4f' % (Decimal(mu) * Decimal(float(r1))), '%.4f' % (Decimal(mu) * Decimal(float(r2))), '%.4f' % z1, '%.4f' % z2]
        assert now == [a, b, c, d], (mu, now)
        print('    mu_G = %s:  R = %s and %s,  z = %s and %s' % (mu, a, b, c, d))


def test_other_sizes(table):
    # sizes 2, 7 and 3, 7: no persons who live alone
    S = {k: sources(poisson64, k) for k in (2, 3, 7)}
    P1, P2 = persons({2: F(1, 2), 7: F(1, 2)}), persons({3: F(1, 2), 7: F(1, 2)})
    r1, r2 = (sum(P[k] * mean(S[k]) for k in P) for P in (P1, P2))
    print('sizes 2, 7 and 3, 7: R = %.4f mu_G and %.4f mu_G' % (r1, r2))
    assert '%.3f %.3f' % (r1, r2) == '5.713 5.627'
    # two sizes a < h and b < h with equal shares, when the whole household is infected: the criterion of Section 2
    for h in range(3, 40):
        for b in range(2, h):
            for a in range(1, b):
                assert (F(a * a + h * h, a + h) > F(b * b + h * h, b + h)) == (h * h > (a + b) * h + a * b)
    # sizes 1, 60 and 10, 60 with 5 percent of the households of size 60, X_L Poisson with mean 4
    f = lambda s: (-4 * (1 - Decimal(F(s).numerator) / F(s).denominator)).exp()
    S = {k: sources(f, k) for k in (1, 10, 60)}
    P1, P2 = persons({1: F(19, 20), 60: F(1, 20)}), persons({10: F(19, 20), 60: F(1, 20)})
    r1, r2 = (sum(Decimal(P[k].numerator) / P[k].denominator * mean(S[k]) for k in P) for P in (P1, P2))
    print('sizes 1, 60 and 10, 60: thresholds %.4f and %.4f' % (1 / r1, 1 / r2))
    compare(table, P1, P2, S, r1, r2)


def test_theorem_1_3(top=3000):
    for N in range(9, top):
        h, share, mu = N ** 3, F(1, N * N), F(1, 2 * N * N)
        P1, P2 = persons({1: 1 - share, h: share}), persons({N * N: 1 - share, h: share})
        assert mu * sum(k * p for k, p in P2.items()) == F(2 * N * N - 1, 2 * (N * N + N - 1)) < 1
        assert 1 - P1[h] < F(1, N) and mu * h == F(N, 2)
        if N < 200:         # bound for the sum in (1.2) at z = 1 - 3/N
            z = 1 - 3 / Decimal(N)
            assert 1 / Decimal(N) + 1 / Decimal(N) + (-N * z / 2).exp() < 1 - z
    print('Theorem 1.3: the inequalities of the proof for N = 9 to %d' % (top - 1))


def test_theorem_1_4(rounds=60):
    """Random populations. K_1 stochastically smaller than K_2 for sizes counted by persons gives R_1 < R_2, pi_1 < pi_2, z_1 < z_2."""
    rnd = random.Random(20261224)
    top, strict = 6, 0
    weights = lambda: [F(rnd.choice((0, 1, 1, 2, 5, 20))) for _ in range(top)]
    for _ in range(rounds):
        while True:
            a, b = weights(), weights()
            if sum(a) and sum(b) and a != b:
                a, b = [x / sum(a) for x in a], [x / sum(b) for x in b]
                if a != b and all(sum(a[j:]) <= sum(b[j:]) for j in range(top)):
                    break
        K1, K2 = ({k + 1: p for k, p in enumerate(c) if p} for c in (a, b))
        name, f = rnd.choice(sorted(LOG_CONVEX.items()))
        S = {k: sources(f, k) for k in range(1, top + 1)}
        s = [sum(p * mean(S[k]) for k, p in K.items()) for K in (K1, K2)]
        assert s[0] < s[1]
        mu = (F(rnd.randint(11, 40), 10) / s[1]).limit_denominator(1000)
        dec = Decimal(mu.numerator) / mu.denominator
        z1, z2 = final_size(K1, S, dec), final_size(K2, S, dec)
        if mu * s[1] > 1:
            assert z1 < z2, (name, K1, K2)
            strict += 1
        # major outbreak, X_G independent of X_L with values 0 and 3
        law = lambda x: (lambda t: (1 - mu / 3 + mu / 3 * x ** 3) * f(t))
        if mu <= 3 and mu * s[1] > 1:
            phi = lambda K, x: sum(p * sum(cases(law(x), k)) for k, p in K.items())
            lo, hi = F(0), F(1)
            for _ in range(12):          # an upper bound x for the smallest root of population 1 from below: phi_1(x) > x below it
                mid = (lo + hi) / 2
                if phi(K1, mid) > mid:
                    lo = mid
                else:
                    hi = mid
            for x in (lo, hi):
                if 0 < x < 1:
                    assert phi(K2, x) < phi(K1, x)
    print('Theorem 1.4: %d random pairs of populations, %d above the threshold' % (rounds, strict))


def test_corollary(rounds=20000):
    """Sizes counted by households: the likelihood ratio order gives that sizes counted by persons are stochastically ordered."""
    rnd = random.Random(7)
    pairs = 0
    for _ in range(rounds):
        n = rnd.randint(2, 5)
        a, b = ([rnd.choice((0, 1, 1, 2, 3, 6)) for _ in range(n)] for _ in 'ab')
        if sum(a) and sum(b) and all(a[i] * b[j] >= a[j] * b[i] for j in range(n) for i in range(j)):
            P, Q = persons({i + 1: F(a[i]) for i in range(n)}), persons({i + 1: F(b[i]) for i in range(n)})
            assert all(sum(P[k] for k in P if k > t) <= sum(Q[k] for k in Q if k > t) for t in range(n))
            pairs += 1
    print('Corollary 1.5: %d pairs in the likelihood ratio order' % pairs)


if __name__ == '__main__':
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'values.json')) as file:
        values = json.load(file)
    test_household()
    test_lemmas()
    test_theorem_1_2(values['sizes 1, 4 and 2, 4'])
    test_other_sizes(values['sizes 1, 60 and 10, 60'])
    test_theorem_1_3()
    test_theorem_1_4()
    test_corollary()
    print('CONFIRMED')
