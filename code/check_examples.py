"""Certified computations for the examples of Section 5 and Proposition 3.

Run:  python3 -I check_examples.py  [output file]
Writes the results to ../results/check_examples.out by default.
All inequalities are checked in interval arithmetic (mpmath.iv).
"""
import os
import sys
import time
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from debtclock import Economy, I, iv, lo, hi, fmt, mp          # noqa: E402
from examples import (ALPHA, C, Q, atoms, A, B, mix, one_change,  # noqa: E402
                      two_change, CROSS_AB, CROSS2)
from frontier import bracket, binding_boxes                      # noqa: E402

OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def down(d, n=6):
    """Decimal rounded down to n places (for lower bounds)."""
    return d.quantize(Decimal(1).scaleb(-n), rounding=ROUND_FLOOR)


def up(d, n=6):
    """Decimal rounded up to n places (for upper bounds)."""
    return d.quantize(Decimal(1).scaleb(-n), rounding=ROUND_CEILING)


def omega(E, V):
    """Elasticity bound Omega(v) = max_j v e_j / (a_j + v e_j), v in V."""
    return max(hi(V * e / (a + V * e)) for a, e in E.atoms)


def axis_bstar_upper(E, name):
    """A certified upper bound on b*_Q = log m at which R_Q(b, 0) = 1."""
    a, b = Decimal("1.5"), Decimal("4")
    assert hi(E.axis_R([name], I(str(a)))) < 1 and lo(E.axis_R([name], I(str(b)))) > 1
    while b - a > Decimal("1e-9"):
        c = (a + b) / 2
        r = E.axis_R([name], I(str(c)))
        if lo(r) > 1:
            b = c
        elif hi(r) < 1:
            a = c
        else:
            break
    return hi(iv.log(I(str(b))))


def rate_bound(E, boxes, winners_by_date, K):
    """Theorem 3: upper bound on log m_K - log m_rect."""
    Qk = mp.mpf(1)
    for t in range(K + 1):
        M, P, V = boxes[t]
        Om = omega(E, V)
        Qk *= 1 + (lo(M) - 1) * (1 - Om)
    bstar = min(axis_bstar_upper(E, winners_by_date[K]), hi(iv.log(1 + E.C)))
    num = bstar - lo(iv.log(boxes[K + 1][0]))
    return num / Qk, num, Qk


def winner_report(E, boxes, crossings, upto):
    """Locate the binding stock relative to the given crossings."""
    for t in range(upto):
        M, P, V = boxes[t]
        sides = []
        for name, c in crossings:
            if lo(V) > hi(c):
                sides.append("v > %s" % name)
            elif hi(V) < lo(c):
                sides.append("v < %s" % name)
            else:
                sides.append("v ? %s" % name)
        say("  date %d: m in %s, v in %s; %s" % (t, fmt(M, 10), fmt(V, 10), ", ".join(sides)))


def check_C_box(E, names, m_lo, m_hi):
    M = I((m_lo, m_hi))
    V = E.adoption(M)
    ok = E.in_C(names, M, V)
    say("  every adoption issue in [%s, %s] starts in the region U: %s" % (m_lo, m_hi, ok))
    assert ok
    return ok


def cell_lower_bound(target, smax="1", w0="0.004"):
    """Lower bound for the no-change capacity of Example 1: cover the mixing
    weights s in [0, 1] by cells; on each cell the envelope of the two
    endpoint laws dominates every fixed law of the cell, and its slow minimum
    path from the target issue reaches strict SAFE through the region U."""
    s, w = Decimal(0), Decimal(w0)
    cells = 0
    while s < Decimal(smax):
        t = min(s + w, Decimal(smax))
        E = Economy(ALPHA, C, atoms(), {"L": mix(str(s)), "R": mix(str(t))}, "1")
        verdict, _ = E.path(["L", "R"], target, 200)
        if verdict == 'SAFE':
            cells += 1
            s = t
            w = w * 2
        else:
            w = w / 2
            if w < Decimal("1e-7"):
                raise RuntimeError("cell too small at s = %s" % s)
    return cells


def main():
    t0 = time.time()
    say("Certified computations for the examples (log utility, alpha = 1/6, C = 4.85,")
    say("a_j = 1.076^j, e_0 = 1/2, e_6 = 1/4, adoption scale u = 1).")
    say("")
    # ------------------------------------------------------------ Example 1
    say("EXAMPLE 1: laws A and B (transfer of 0.15 between outcomes 0 and 6)")
    E = one_change()
    say("  A beats B exactly when v > 4(q^6-1) =", fmt(CROSS_AB, 10))
    ml, mh, pa, pb = bracket(E, ["A", "B"], "2.26", "2.27", "1e-8")
    say("  rectangular capacity m_rect in [%s, %s]" % (ml, mh))
    say("  (strict SAFE from the lower issue after %d slow steps, strict trap from the upper after %d)"
        % (len(pa) - 1, len(pb) - 1))
    check_C_box(E, ["A", "B"], ml, mh)
    boxes = binding_boxes(E, pa, pb)
    winner_report(E, boxes, [("4(q^6-1)", CROSS_AB)], 2)
    ok = lo(boxes[0][2]) > hi(CROSS_AB) and hi(boxes[1][2]) < lo(CROSS_AB)
    say("  A is the unique winner at date 0 and B at date 1 (hence at all later dates): %s" % ok)
    assert ok
    say("  number of blocks L = 2: one change of law reproduces the rectangular capacity")
    lam = lambda m: 1 - 1 / Decimal(m)
    say("  debt share of saving at adoption: lambda_rect in [%s, %s]" % (down(lam(ml), 8), up(lam(mh), 8)))
    for name in ["A", "B"]:
        EF = Economy(ALPHA, C, atoms(), {name: E.laws[name]}, "1")
        a, b, _, _ = bracket(EF, [name], "2.25", "2.30", "1e-7")
        say("  capacity against the fixed law %s alone in [%s, %s]" % (name, a, b))
        if name == "A":
            mA = (a, b)
    target = "2.26730"
    n = cell_lower_bound(target)
    say("  no-change capacity m_0 >= %s (cover of the segment [A, B] by %d cells)" % (target, n))
    say("  no-change capacity m_0 <= %s (capacity against A alone)" % mA[1])
    say("  penalty of ignoring the change: m_0 - m_rect in [%s, %s]"
        % (down(Decimal(target) - Decimal(mh)), up(Decimal(mA[1]) - Decimal(ml))))
    say("                                lambda_0 - lambda_rect in [%s, %s]"
        % (down(lam(target) - lam(mh)), up(lam(mA[1]) - lam(ml))))
    rb, num, Qk = rate_bound(E, boxes, ["A"], 0)
    say("  Theorem 3 bound for K = 0: log m_0 - log m_rect <= %s (numerator %s, product %s)"
        % (up(Decimal(mp.nstr(rb, 25)), 7), mp.nstr(num, 6), mp.nstr(Qk, 6)))
    say("  computed value: log m_0 - log m_rect <= %s"
        % up(Decimal(mp.nstr(mp.log(mp.mpf(mA[1])) - mp.log(mp.mpf(ml)), 25)), 7))
    say("")
    # ------------------------------------------------------------ Example 2
    say("EXAMPLE 2: add P2 (B with 1e-6 moved from outcome 0 to outcome 5,")
    say("           e_5 = 1/2 - (q^5-1)/2.07, so P2 beats B exactly when v < 2.07)")
    E2 = two_change()
    ml2, mh2, pa2, pb2 = bracket(E2, ["A", "B", "P2"], "2.26", "2.27", "1e-10")
    say("  rectangular capacity m_rect in [%s, %s]" % (ml2, mh2))
    check_C_box(E2, ["A", "B", "P2"], ml2, mh2)
    boxes2 = binding_boxes(E2, pa2, pb2)
    winner_report(E2, boxes2, [("4(q^6-1)", CROSS_AB), ("2.07", CROSS2)], 3)
    ok = (lo(boxes2[0][2]) > hi(CROSS_AB) and hi(boxes2[1][2]) < lo(CROSS_AB)
          and lo(boxes2[1][2]) > hi(CROSS2) and hi(boxes2[2][2]) < lo(CROSS2))
    say("  winners A (date 0), B (date 1), P2 (date 2 and later): %s" % ok)
    assert ok
    say("  number of blocks L = 3: two changes are needed, and m_1 > m_2 = m_rect")
    sched = lambda t: ["A"] if t < 1 else ["B"]
    a1, b1, _, _ = bracket(E2, ["A", "B", "P2"], "2.255", "2.27", "1e-10",
                           schedule=sched, last_switch=1)
    say("  one-change schedule A then B rejects every issue >= %s" % b1)
    say("  hence 0 < m_1 - m_rect <= %s" % up(Decimal(b1) - Decimal(ml2), 12))
    for K in (0, 1):
        rb, num, Qk = rate_bound(E2, boxes2, ["A", "B"], K)
        say("  Theorem 3 bound for K = %d: log m_K - log m_rect <= %s"
            % (K, up(Decimal(mp.nstr(rb, 25)), 7)))
    say("")
    # ------------------------------------------------------------ Example 3
    say("EXAMPLE 3 (Proposition 3 with N = 3): add outcome 7 with a_7 = 1.0005 and")
    say("           e_7 = 1/2 - 0.0005/2.025 (it beats outcome 0 exactly when v < 2.025);")
    say("           every old law gives it mass 1e-7 (taken from outcome 0), and")
    say("           P3 moves a further 1e-7 from outcome 0 to outcome 7 of P2")
    e5 = I("0.5") - (Q ** 5 - 1) / CROSS2
    T3 = I("2.025")
    at = atoms(e5) + [(I("1.0005"), I("0.5") - I("0.0005") / T3)]
    eps = I("1e-7")
    laws = {}
    P2 = list(B)
    P2[0] = B[0] - I("0.000001")
    P2[5] = B[5] + I("0.000001")
    for name, law in [("A", A), ("B", B), ("P2", P2)]:
        new = list(law) + [eps]
        new[0] = new[0] - eps
        laws[name] = new
    P3 = list(laws["P2"])
    P3[0] = P3[0] - eps
    P3[7] = P3[7] + eps
    laws["P3"] = P3
    E3 = Economy(ALPHA, C, at, laws, "1")
    names = ["A", "B", "P2", "P3"]
    ml3, mh3, pa3, pb3 = bracket(E3, names, "2.26", "2.27", "1e-10")
    say("  rectangular capacity m_rect in [%s, %s]" % (ml3, mh3))
    check_C_box(E3, names, ml3, mh3)
    boxes3 = binding_boxes(E3, pa3, pb3)
    winner_report(E3, boxes3, [("4(q^6-1)", CROSS_AB), ("2.07", CROSS2), ("2.025", T3)], 4)
    V = [b[2] for b in boxes3]
    ok = (lo(V[0]) > hi(CROSS_AB) and hi(V[1]) < lo(CROSS_AB) and lo(V[1]) > hi(CROSS2)
          and hi(V[2]) < lo(CROSS2) and lo(V[2]) > hi(T3) and hi(V[3]) < lo(T3))
    say("  winners A, B, P2, P3 at dates 0, 1, 2, 3 (P3 later): %s" % ok)
    assert ok
    say("  number of blocks L = 4: exactly three changes are needed")
    say("")
    print("total elapsed %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "results", "check_examples.out")
    main()
    with open(out, "w", newline="\n") as f:
        f.write("\n".join(OUT) + "\n")
