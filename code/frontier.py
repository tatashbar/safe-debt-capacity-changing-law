"""Certified brackets of sure-funding frontiers (used by check_examples.py)."""
from decimal import Decimal, getcontext
from debtclock import I, iv, lo, hi

getcontext().prec = 40


def bracket(E, names, m_safe, m_trap, width="1e-7", schedule=None,
            last_switch=0, maxsteps=400):
    """Bisect on the adoption issue.  Returns (m_lo, m_hi, path_lo, path_hi):
    the slow minimum path from m_lo reaches strict SAFE with every earlier
    state in the region U; the one from m_hi reaches a strict trap (at a date
    >= last_switch, so that the law is constant from then on) with every
    earlier state in the region U."""
    a, b = Decimal(m_safe), Decimal(m_trap)
    va, pa = E.path(names, str(a), maxsteps, schedule)
    vb, pb = E.path(names, str(b), maxsteps, schedule)
    assert va == 'SAFE', (a, va)
    assert vb == 'TRAP' and len(pb) - 1 >= last_switch, (b, vb)
    while b - a > Decimal(width):
        c = (a + b) / 2
        c = c.quantize(Decimal(width) / 10)
        vc, pc = E.path(names, str(c), maxsteps, schedule)
        if vc == 'SAFE':
            a, pa = c, pc
        elif vc == 'TRAP' and len(pc) - 1 >= last_switch:
            b, pb = c, pc
        else:
            raise RuntimeError("undecided issue %s (%s)" % (c, vc))
    return str(a), str(b), pa, pb


def binding_boxes(E, pa, pb):
    """Enclosures of the binding path (b_t, x_t, v_t) for the dates covered by
    both bracketing paths: m_t is between the two m paths and m_t v_t between
    the two m v paths (Lemmas 4 and 5 of the paper)."""
    out = []
    for (Ma, Va), (Mb, Vb) in zip(pa, pb):
        M = iv.mpf([lo(Ma), hi(Mb)])
        P = iv.mpf([lo(Ma * Va), hi(Mb * Vb)])
        V = iv.mpf([lo(iv.mpf(lo(P)) / iv.mpf(hi(M))),
                    hi(iv.mpf(hi(P)) / iv.mpf(lo(M)))])
        out.append((M, P, V))
    return out
