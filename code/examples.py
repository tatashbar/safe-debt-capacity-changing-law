"""The examples of Section 5 (seven growth outcomes, alpha = 1/6, C = 4.85)."""
from debtclock import Economy, I, iv

ALPHA = "1/6"
C = "4.85"
Q = I("1.076")


def atoms(e5=None):
    at = []
    for j in range(7):
        a = Q ** j
        e = I(0)
        if j == 0:
            e = I("0.5")
        if j == 6:
            e = I("0.25")
        if j == 5 and e5 is not None:
            e = e5
        at.append((a, e))
    return at


A = [I("0.999")] + [I("0.0001")] * 5 + [I("0.0005")]
B = [I("0.849")] + [I("0.0001")] * 5 + [I("0.1505")]


def mix(s):
    s = I(s)
    return [(1 - s) * x + s * y for x, y in zip(A, B)]


def one_change(u="1"):
    """Example 1: laws A and B (a transfer of 0.15 between atoms 0 and 6)."""
    return Economy(ALPHA, C, atoms(), {"A": A, "B": B}, u)


CROSS2 = I("2.07")


def two_change(u="1"):
    """Example 2: add P2, moving 1e-6 from atom 0 to atom 5 of B, with
    e_5 = 1/2 - (q^5 - 1)/2.07, so that P2 beats B exactly when v < 2.07."""
    e5 = I("0.5") - (Q ** 5 - 1) / CROSS2
    P2 = list(B)
    P2[0] = B[0] - I("0.000001")
    P2[5] = B[5] + I("0.000001")
    return Economy(ALPHA, C, atoms(e5), {"A": A, "B": B, "P2": P2}, u)


CROSS_AB = 4 * (Q ** 6 - 1)     # A beats B exactly when v > 4 (q^6 - 1)
