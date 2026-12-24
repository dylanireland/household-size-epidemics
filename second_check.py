# Second check of the paper "Stochastically larger households do not always make an epidemic larger".
# It shares no code with verify.py and works in another way: the epidemic is run by its rules in populations of about
# 250000 persons, and the household laws come from linear equations instead of a search through the household.
# Python 3.8 or later, no other packages, less than a minute. The last line is CONFIRMED, or the program stops with an error.
import json
import math
import pathlib
import random
from fractions import Fraction


def forward_law(k, f):
    """P(R_k = a). Let p_a be the probability that the cases caused by member 1 are a given set of a members. If nobody in a set B of
    b members makes contacts outside B, all cases lie in B. This gives sum_a binom(b-1, a-1) p_a / f((b-1)/(k-1))^a = 1."""
    if k == 1:
        return {1: 1}
    p = {}
    for b in range(1, k + 1):
        stay = f(Fraction(b - 1, k - 1))
        p[b] = stay ** b - sum(math.comb(b - 1, a - 1) * p[a] * stay ** (b - a) for a in p)
    return {a: math.comb(k - 1, a - 1) * p[a] for a in p}


def backward_law(k, f):
    """P(S_k = a). Let t_a be the probability that all members of a given set of a members lead to member 1 inside this set. Looking only at
    the contacts inside a set of b members gives sum_a binom(b-1, a-1) t_a f(1 - a/(k-1))^(b-a) = 1."""
    if k == 1:
        return {1: 1}
    t = {}
    miss = {a: f(1 - Fraction(a, k - 1)) for a in range(1, k)}
    miss[k] = 1
    for b in range(1, k + 1):
        t[b] = 1 - sum(math.comb(b - 1, a - 1) * t[a] * miss[a] ** (b - a) for a in t)
    return {a: math.comb(k - 1, a - 1) * t[a] * miss[a] ** (k - a) for a in t}


def power_of_64(s):
    """64^(s-1) as a fraction, or as a float where it is not rational."""
    e = 6 * (s - 1)
    return Fraction(2) ** int(e) if e == int(e) else 64.0 ** float(s - 1)


def largest_root(population, mu):
    """z by iteration from above: z -> 1 - E exp(-mu z S) decreases to the largest solution."""
    z = 1.0
    for _ in range(200000):
        new = 1 - sum(p * sum(float(w) * math.exp(-mu * z * a) for a, w in law.items()) for p, law in population)
        if z - new < 1e-15:
            break
        z = new
    return z


def by_persons(households):
    total = sum(k * share for k, share in households)
    return [(k, Fraction(k * share, total)) for k, share in households]


def check_example_one(rows):
    law = {k: backward_law(k, power_of_64) for k in (1, 2, 4)}
    assert law[4] == forward_law(4, power_of_64) == {1: Fraction(1, 64), 2: Fraction(9, 1024), 3: Fraction(81, 2048), 4: Fraction(1917, 2048)}
    one, two = by_persons([(1, 1), (4, 1)]), by_persons([(2, 1), (4, 1)])
    factor = [sum(p * sum(a * w for a, w in law[k].items()) for k, p in pop) for pop in (one, two)]
    assert factor == [Fraction(8491, 2560), Fraction(3337, 1024)]
    pop1, pop2 = ([(float(p), law[k]) for k, p in pop] for pop in (one, two))
    for mu, r1, r2, z1, z2 in rows:
        m = float(mu)
        assert abs(m * factor[0] - float(r1)) < 6e-5 and abs(m * factor[1] - float(r2)) < 6e-5
        assert abs(largest_root(pop1, m) - float(z1)) < 6e-5 and abs(largest_root(pop2, m) - float(z2)) < 6e-5
    u = (math.sqrt(9321) - 37) / 71
    star = 32 * math.log(1 / u) / ((1 - u) * (32 + 63 * u))
    assert abs(star - 0.4113534525) < 1e-10
    lo, hi = 0.35, 0.5                     # bisection for the point where the two final sizes are equal
    for _ in range(40):
        mid = (lo + hi) / 2
        if largest_root(pop1, mid) > largest_root(pop2, mid):
            lo = mid
        else:
            hi = mid
    assert abs(lo - star) < 1e-9
    print('sizes 1, 4 and 2, 4: R = 8491/2560 mu_G and 3337/1024 mu_G, equal final sizes at mu_G = %.9f' % lo)


def check_example_two(rows):
    poisson = lambda s: Fraction(math.exp(-4 * float(1 - s))).limit_denominator(10 ** 40)   # exact arithmetic after this rounding
    law = {k: {a: float(w) for a, w in backward_law(k, poisson).items()} for k in (1, 10, 60)}
    for k in law:
        assert abs(sum(law[k].values()) - 1) < 1e-12 and min(law[k].values()) > -1e-15
    pops = [[(float(p), law[k]) for k, p in by_persons(h)] for h in ([(1, 19), (60, 1)], [(10, 19), (60, 1)])]
    for mu, r1, r2, z1, z2 in rows:
        for pop, r, z in zip(pops, (r1, r2), (z1, z2)):
            assert abs(float(mu) * sum(p * sum(a * w for a, w in l.items()) for p, l in pop) - float(r)) < 6e-5
            assert abs(largest_root(pop, float(mu)) - float(z)) < 6e-5
    assert largest_root(pops[0], 0.169) > largest_root(pops[1], 0.169) and largest_root(pops[0], 0.1692) < largest_root(pops[1], 0.1692)
    print('sizes 1, 60 and 10, 60: %d values of mu_G, equal final sizes between 0.1690 and 0.1692' % len(rows))


def epidemic(sizes, mu_global, mu_local, start, rnd):
    """Runs the epidemic by its rules and returns the fraction of infected persons. sizes = list of household sizes."""
    home, first = [], []
    for k in sizes:
        first.extend([len(home)] * k)
        home.extend([k] * k)
    n = len(home)

    def poisson(m):
        limit, x, product = math.exp(-m), 0, rnd.random()
        while product > limit:
            x += 1
            product *= rnd.random()
        return x
    infected = bytearray(n)
    waiting = [int(rnd.random() * n) for _ in range(start)]
    for person in waiting:
        infected[person] = 1
    count = sum(infected)
    while waiting:
        person = waiting.pop()
        targets = [int(rnd.random() * n) for _ in range(poisson(mu_global))]
        k = home[person]
        if k > 1:
            for _ in range(poisson(mu_local)):
                other = first[person] + int(rnd.random() * (k - 1))
                targets.append(other + (other >= person))
        for t in targets:
            if not infected[t]:
                infected[t] = 1
                count += 1
                waiting.append(t)
    return count / n


def check_by_simulation(rows):
    # 20 infected persons at the start: enough for a major outbreak in population 1 with probability close to 1
    rnd = random.Random(1234567)
    value = {row[0]: (float(row[3]), float(row[4])) for row in rows}
    for mu in ('0.040', '0.100', '0.200'):
        small, tens = [1] * 57000 + [60] * 3000, [10] * 19000 + [60] * 1000
        x1, x2 = epidemic(small, float(mu), 4.0, 20, rnd), epidemic(tens, float(mu), 4.0, 20, rnd)
        z1, z2 = value[mu]
        print('mu_G = %s: infected %.3f of population 1 (z = %.3f) and %.3f of population 2 (z = %.3f)' % (mu, x1, z1, x2, z2))
        assert abs(x1 - z1) < 0.03 and abs(x2 - z2) < 0.03
        assert (x1 > x2) == (z1 > z2)


def check_extreme():
    # Theorem 1.3 for some N: with the laws of the proof, solved numerically with S = h (a lower bound for S changes little)
    for N in (9, 10, 20, 50, 100):
        h, share, mu = N ** 3, Fraction(1, N * N), 1 / (2 * N * N)
        one, two = by_persons([(1, 1 - share), (h, share)]), by_persons([(N * N, 1 - share), (h, share)])
        z = largest_root([(float(one[0][1]), {1: 1}), (float(one[1][1]), {h: 1})], mu)
        assert z > 1 - 3 / N and mu * float(sum(k * p for k, p in two)) < 1
        assert 1 - h * h * math.exp(-math.log(h * h * N)) > 1 - 1.001 / N
    print('Theorem 1.3: solved for N = 9, 10, 20, 50, 100')


def check_order(rounds=400):
    # Theorem 1.4 with the linear equations: random populations, geometric X_L (log-convex) and X_L = 1 (not log-convex)
    rnd = random.Random(99)
    top = 6
    geometric = {m: [forward_law(k, lambda s: 1 / (1 + m * (1 - s))) for k in range(1, top + 1)] for m in (Fraction(1, 2), Fraction(2), Fraction(5))}
    back = {m: [backward_law(k, lambda s: 1 / (1 + m * (1 - s))) for k in range(1, top + 1)] for m in geometric}
    done = 0
    while done < rounds:
        a, b = ([rnd.random() ** 3 for _ in range(top)] for _ in 'ab')
        a, b = [x / sum(a) for x in a], [x / sum(b) for x in b]
        if any(sum(a[j:]) > sum(b[j:]) + 1e-12 for j in range(top)):
            continue
        m = rnd.choice(sorted(geometric))
        reach = [sum(p * float(sum(r * w for r, w in geometric[m][k].items())) for k, p in enumerate(c)) for c in (a, b)]
        mu = rnd.uniform(1.05, 5) / reach[1]
        assert reach[0] < reach[1]
        z = [largest_root(list(zip(c, back[m])), mu) for c in (a, b)]
        pi = [largest_root(list(zip(c, geometric[m])), mu) for c in (a, b)]        # X_G Poisson, independent of X_L
        assert z[0] < z[1] and pi[0] < pi[1]
        done += 1
    one = [backward_law(k, lambda s: s) for k in (2, 3)]
    assert one[0] == {1: 0, 2: 1} and one[1] == {1: Fraction(1, 4), 2: 0, 3: Fraction(3, 4)}
    print('Theorem 1.4: %d random pairs of populations' % done)


if __name__ == '__main__':
    values = json.loads((pathlib.Path(__file__).resolve().parent / 'values.json').read_text())
    check_example_one(values['sizes 1, 4 and 2, 4'])
    check_example_two(values['sizes 1, 60 and 10, 60'])
    check_extreme()
    check_order()
    check_by_simulation(values['sizes 1, 60 and 10, 60'])
    print('CONFIRMED')
