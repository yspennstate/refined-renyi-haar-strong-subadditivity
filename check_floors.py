"""Numerical tests of the scalar inequality for every lower bound on the increments.

G_p(t) = -|t| + (1 - p d/dp) log 2F1(1-p, -p; 2; exp(-2|t|)).
For real l = m > 1 (the variable m below is the l of the paper):
  (A) the second difference is nonnegative for p <= P(m), s,r >= log m, any real x;
  (B) it is negative at s=r=log m, x=-log m for p > P(m);
  (C) for p > 2+sqrt(3), J=-G' has one positive zero a and J' > 0 on [a, oo);
  (D) control: increments 0.8 log m give a negative value at p = P(m).
Pure Python, fixed seed. These tests are not part of any proof.
"""
import math
import random

PC = 2 + math.sqrt(3)


def digamma(x):
    r = 0.0
    while x < 12:
        r -= 1 / x
        x += 1
    f = 1 / (x * x)
    return r + math.log(x) - 0.5 / x - f * (1 / 12 - f * (1 / 120 - f * (1 / 252 - f / 240)))


def G(p, t):
    t = abs(t)
    if t == 0:
        val = math.lgamma(2 * p + 1) - math.lgamma(p + 1) - math.lgamma(p + 2)
        der = 2 * digamma(2 * p + 1) - digamma(p + 1) - digamma(p + 2)
        return val - p * der
    c = math.exp(-2 * t)
    term, dterm = 1.0, 0.0
    s, ds = 1.0, 0.0
    n = 0
    while True:
        den = (2 + n) * (n + 1)
        ratio = (1 - p + n) * (-p + n) / den * c
        dratio = -((-p + n) + (1 - p + n)) / den * c
        dterm = dterm * ratio + term * dratio
        term = term * ratio
        s += term
        ds += dterm
        n += 1
        if n > p + 5 and abs(term) + abs(dterm) < 1e-17 * abs(s):
            break
        if n > 2_000_000:
            raise RuntimeError("series did not converge p=%r t=%r" % (p, t))
    return -t + math.log(s) - p * ds / s


def crossing(m):
    L = math.log(m)
    f = lambda p: G(p, 0) - G(p, L)
    lo, hi = PC, PC + 1
    while f(hi) > 0:
        hi += 1
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def defect(p, x, s, r):
    return G(p, x + s) + G(p, x + r) - G(p, x) - G(p, x + s + r)


def main():
    rng = random.Random(1229)
    for m in (1.3, 2.0, 3.0, 5.0, 12.0):
        L = math.log(m)
        P = crossing(m)
        worst = 1e9
        trials = 0
        for p in (0.3, 1.0, 2.5, PC, (PC + P) / 2, 0.999 * P, P):
            for _ in range(500):
                mode = rng.randrange(3)
                if mode == 0:  # near the claimed equality point
                    s = L + abs(rng.gauss(0, 0.05))
                    r = L + abs(rng.gauss(0, 0.05))
                    x = -L + rng.gauss(0, 0.08)
                elif mode == 1:
                    s = L + rng.expovariate(2)
                    r = L + rng.expovariate(2)
                    x = -(s + r) / 2 + rng.gauss(0, 1.0)
                else:
                    s = L
                    r = L + rng.expovariate(1)
                    x = rng.uniform(-3, 1)
                # avoid the slowly convergent sliver next to c=1
                if any(0 < abs(u) < 0.004 for u in (x, x + s, x + r, x + s + r)):
                    continue
                worst = min(worst, defect(p, x, s, r))
                trials += 1
        above = defect(1.001 * P, -L, L, L)
        small = defect(P, -0.8 * L, 0.8 * L, 0.8 * L)
        print("m=%-5g P(m)=%.10f trials=%d min defect (p<=P) = %.3e | at 1.001P: %.3e | control s=0.8L: %.3e"
              % (m, P, trials, worst, above, small))
    for p in (3.8, 4.2, 6.0, 9.0):
        h = 1e-5
        J = lambda t: -(G(p, t + h) - G(p, t - h)) / (2 * h)
        grid = [0.02 + 0.01 * k for k in range(400)]
        vals = [J(t) for t in grid]
        signs = sum(1 for u, v in zip(vals, vals[1:]) if (u < 0) != (v < 0))
        first = next(i for i, v in enumerate(vals) if v > 0)
        increasing = all(v > u for u, v in zip(vals[first:], vals[first + 1:]))
        print("p=%g sign changes of J=%d a~%.3f J increasing after a: %s" % (p, signs, grid[first], increasing))


if __name__ == "__main__":
    main()
