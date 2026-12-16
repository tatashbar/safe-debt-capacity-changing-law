"""Random tests of the lemmas of Section 3 (log utility) in 50-digit arithmetic.

Run:  python3 -I check_lemmas.py  [output file]
For random economies (3 to 6 outcomes, random laws) and random states it tests:
  (1) the quote lies in [min Y, max Y] and solves the pricing equation;
  (2) the quote is nondecreasing in leverage m and increasing in stock v;
  (3) the stock elasticity of the quote is at most Omega(v) = max_j v e_j / Y_j;
  (4) a transfer of mass from outcome j to outcome i raises the quote exactly
      when Y_i > Y_j (Lemma 1(e));
  (5) the maximum of the quote over the convex hull of the laws is attained at
      a vertex (random mixtures never exceed it);
  (6) the expansion inequality of Lemma 2(c) for the slow minimum step;
  (7) a state in SAFE stays in SAFE after a minimum step under any law of the
      hull and any outcome, with b not increasing (Lemma 3).
Each test is counted; any failure is reported with its data.
"""
import os
import random
import sys
from mpmath import mp, mpf, log, exp

mp.dps = 50
random.seed(20261217)
OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def quote(p, Y, m):
    lo_, hi_ = min(Y), max(Y)
    a, b = lo_ * (1 - mpf(10) ** -40), hi_ * (1 + mpf(10) ** -40) + 1
    for _ in range(130):
        c = (a + b) / 2
        if m * c * sum(pj / (y + (m - 1) * c) for pj, y in zip(p, Y)) < 1:
            a = c
        else:
            b = c
    return (a + b) / 2


def rand_economy():
    n = random.randint(3, 6)
    alpha = mpf(random.choice([1, 2, 3, 4])) / random.choice([5, 6, 8, 10])
    C = mpf(random.uniform(1.5, 6))
    a = [mpf(1)] + sorted(mpf(1) + mpf(random.uniform(0, 1)) for _ in range(n - 1))
    e = [mpf(random.uniform(0.01, 0.6))] + [mpf(random.choice([0, random.uniform(0, 0.6)]))
                                           for _ in range(n - 1)]
    laws = []
    for _ in range(random.randint(2, 4)):
        w = [mpf(random.uniform(0.05, 1)) for _ in range(n)]
        s = sum(w)
        laws.append([x / s for x in w])
    return alpha, C, a, e, laws


def payoffs(a, e, v):
    return [ai + v * ei for ai, ei in zip(a, e)]


def R(p, a, e, C, b, x):
    m = exp(b)
    v = C * exp(x) / m
    return m * quote(p, payoffs(a, e, v), m) / C


def Renv(laws, a, e, C, b, x):
    return max(R(p, a, e, C, b, x) for p in laws)


def main():
    cnt = dict.fromkeys(range(1, 8), 0)
    fails = []
    for trial in range(100):
        alpha, C, a, e, laws = rand_economy()
        for _ in range(4):
            m = mpf(1) + mpf(random.uniform(0, 1)) * C
            v = mpf(random.uniform(0.05, 1)) * C
            p = random.choice(laws)
            Y = payoffs(a, e, v)
            r = quote(p, Y, m)
            res = m * r * sum(pj / (y + (m - 1) * r) for pj, y in zip(p, Y)) - 1
            cnt[1] += 1
            if not (min(Y) <= r <= max(Y) and abs(res) < mpf(10) ** -30):
                fails.append((1, trial))
            d = mpf(10) ** -12
            r_m = quote(p, Y, m + d)
            r_v = quote(p, payoffs(a, e, v + d), m)
            cnt[2] += 1
            if not (r_m >= r - mpf(10) ** -35 and r_v > r):
                fails.append((2, trial))
            el = (log(r_v) - log(r)) / (log(v + d) - log(v))
            Om = max(v * ej / yj for ej, yj in zip(e, Y))
            cnt[3] += 1
            if not el <= Om + mpf(10) ** -9:
                fails.append((3, trial, el, Om))
            i, j = random.sample(range(len(a)), 2)
            delta = min(p[j], mpf("0.01"))
            q = list(p)
            q[i] += delta
            q[j] -= delta
            rq = quote(q, Y, m)
            cnt[4] += 1
            if (Y[i] > Y[j]) != (rq > r) and Y[i] != Y[j]:
                fails.append((4, trial))
            w = [mpf(random.random()) for _ in laws]
            s = sum(w)
            mixp = [sum(wk / s * law[k] for wk, law in zip(w, laws)) for k in range(len(a))]
            cnt[5] += 1
            if quote(mixp, Y, m) > max(quote(law, Y, m) for law in laws) + mpf(10) ** -35:
                fails.append((5, trial))
            # expansion inequality on a horizontal segment where R >= 1
            b1 = log(m)
            x = log(m * v / C)
            r1 = R(p, a, e, C, b1, x)
            if r1 >= 1:
                lam1 = 1 - exp(-b1)
                if lam1 * r1 < 1:
                    s_ = mpf(random.uniform(0.0001, 0.05))
                    b2 = b1 + s_
                    r2 = R(p, a, e, C, b2, x)
                    lam2 = 1 - exp(-b2)
                    if lam2 * r2 < 1:
                        T1 = -log(1 - lam1 * r1)
                        T2 = -log(1 - lam2 * r2)
                        OmBar = max(v * ej / yj for ej, yj in zip(e, Y))
                        qf = 1 + (m - 1) * (1 - OmBar)
                        cnt[6] += 1
                        if not T2 - T1 >= qf * s_ * (1 - mpf(10) ** -20):
                            fails.append((6, trial, T2 - T1, qf * s_))
        # SAFE invariance: locate b* of the envelope on the axis x = 0
        lo_, hi_ = mpf(0), log(1 + C)
        if Renv(laws, a, e, C, lo_ + mpf(10) ** -30, 0) >= 1:
            continue
        for _ in range(60):
            c = (lo_ + hi_) / 2
            if Renv(laws, a, e, C, c, 0) < 1:
                lo_ = c
            else:
                hi_ = c
        bstar = lo_
        for _ in range(3):
            b = bstar * mpf(random.uniform(0.05, 1))
            x = mpf(random.uniform(-1, 1))
            RE = Renv(laws, a, e, C, b, x)
            if not (x <= 0 or RE <= 1):
                continue
            k = random.randrange(len(a))
            p = random.choice(laws)
            lam = 1 - exp(-b)
            share = lam * R(p, a, e, C, b, x) / a[k]
            b2 = -log(1 - share)
            x2 = alpha * (x + b2 - b) - alpha * log(a[k])
            cnt[7] += 1
            safe2 = b2 <= bstar and (x2 <= 0 or Renv(laws, a, e, C, b2, x2) <= 1)
            if not (share < 1 and b2 <= b + mpf(10) ** -40 and safe2):
                fails.append((7, trial))
    for k in sorted(cnt):
        say("test (%d): %d cases" % (k, cnt[k]))
    say("failures:", len(fails))
    for f in fails[:20]:
        say("  ", f)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "results", "check_lemmas.out")
    main()
    with open(out, "w", newline="\n") as f:
        f.write("\n".join(OUT) + "\n")
