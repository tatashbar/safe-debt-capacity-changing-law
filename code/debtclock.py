"""Interval-arithmetic tools for the rollover economy with log utility.

Normalized units (see Section 3 of the paper): the slowest growth payoff is 1,
atom j has payoff Y_j(v) = a_j + v * e_j at normalized installed stock v,
the quote r solves  sum_j p_j * m r / (Y_j + (m-1) r) = 1,
the slow requirement ratio is R = m r / C, the share of next saving needed
after atom j is (m-1) r / (C a_j), and the stock moves as
v' = v**alpha * (C/m')**(1-alpha) * a_j**(-alpha).
Debt coordinate b = log m, stock coordinate x = log(m v / C).

Every quantity is enclosed by an interval (mpmath.iv); every test returns
True only when it holds for the whole interval.  Only mpmath is needed.
"""
from mpmath import iv, mp, mpf

iv.dps = 30
mp.dps = 30


def lo(x):
    return mpf(x._mpi_[0])


def hi(x):
    return mpf(x._mpi_[1])


def I(x):
    """Exact-enclosing interval from a string, integer or pair."""
    if isinstance(x, (tuple, list)):
        return iv.mpf([str(x[0]), str(x[1])])
    return iv.mpf(str(x))


class Economy:
    def __init__(self, alpha, C, atoms, laws, u, slow=0):
        # alpha, C, u: strings or numbers; atoms: list of (a_j, e_j) intervals
        # laws: dict name -> list of masses (intervals); slow: index of a_j = 1
        self.alpha = I(alpha)
        self.h = 1 - self.alpha
        self.C = I(C)
        self.atoms = atoms
        self.laws = laws
        self.u = I(u)
        self.slow = slow

    # ---------------------------------------------------------------- quotes
    def _psi(self, p, m, v, r):
        s = 0
        for pj, (a, e) in zip(p, self.atoms):
            s = s + pj / (a + v * e + (m - 1) * r)
        return m * r * s - 1

    def _root_point(self, p, m, v):
        """Enclosure of the quote at a point (m, v) given as thin intervals."""
        pf = [(lo(pj) + hi(pj)) / 2 for pj in p]
        mf, vf = (lo(m) + hi(m)) / 2, (lo(v) + hi(v)) / 2
        af = [((lo(a) + hi(a)) / 2, (lo(e) + hi(e)) / 2) for a, e in self.atoms]
        # floating-point bisection, then Newton steps at 30 digits; the
        # result is only a candidate, certified below in interval arithmetic
        P = [float(x) for x in pf]
        AE = [(float(a), float(e)) for a, e in af]
        m_, v_ = float(mf), float(vf)
        a_, b_ = 0.0, 2 * max(a + v_ * e for a, e in AE)
        for _ in range(70):
            mid = (a_ + b_) / 2
            val = m_ * mid * sum(pj / (a + v_ * e + (m_ - 1) * mid)
                                 for pj, (a, e) in zip(P, AE)) - 1
            if val < 0:
                a_ = mid
            else:
                b_ = mid
        r = mpf(a_)
        for _ in range(3):
            den = [a + vf * e + (mf - 1) * r for a, e in af]
            f = mf * r * sum(pj / d for pj, d in zip(pf, den)) - 1
            fp = mf * sum(pj * (a + vf * e) / d ** 2
                          for pj, (a, e), d in zip(pf, af, den))
            r = r - f / fp
        eps = mpf(10) ** (-24)
        rl, rh = r - eps, r + eps
        if not hi(self._psi(p, m, v, iv.mpf(rl))) < 0:
            raise ArithmeticError("lower root bound not certified")
        if not lo(self._psi(p, m, v, iv.mpf(rh))) > 0:
            raise ArithmeticError("upper root bound not certified")
        return rl, rh

    def root(self, p, M, V):
        """Enclosure of quotes for all m in M, v in V (quote is nondecreasing
        in m and increasing in v under log utility)."""
        rl, _ = self._root_point(p, iv.mpf(lo(M)), iv.mpf(lo(V)))
        _, rh = self._root_point(p, iv.mpf(hi(M)), iv.mpf(hi(V)))
        return iv.mpf([rl, rh])

    def Rlaw(self, name, M, V):
        return M * self.root(self.laws[name], M, V) / self.C

    def Renv(self, names, M, V):
        rs = [self.Rlaw(n, M, V) for n in names]
        return iv.mpf([max(lo(r) for r in rs), max(hi(r) for r in rs)])

    # ------------------------------------------------------------ dynamics
    def adoption(self, M):
        return self.C * self.u * M ** (-self.h)

    def step(self, names, M, V, atom=None):
        """Minimum funded step after draw `atom` (default: slow) when the quote
        is the envelope of the laws in `names`.  Returns (M', V') or None
        when funding is not certified."""
        j = self.slow if atom is None else atom
        a, _ = self.atoms[j]
        R = self.Renv(names, M, V)
        share = (M - 1) * R / M / a          # (m-1) r / (C a)
        if not hi(share) < 1:
            return None
        M2 = 1 / (1 - share)
        V2 = V ** self.alpha * (self.C / M2) ** self.h * a ** (-self.alpha)
        return M2, V2

    # ------------------------------------------------------- state tests
    def axis_R(self, names, M):
        return self.Renv(names, M, self.C / M)

    def strictly_safe(self, names, M, V):
        if not hi(self.axis_R(names, M)) < 1:          # b < b*
            return False
        return hi(M * V) < lo(self.C) or hi(self.Renv(names, M, V)) < 1

    def in_C(self, names, M, V):
        return (lo(M * V) > hi(self.C) and lo(self.Renv(names, M, V)) > 1
                and hi(self.axis_R(names, M)) < 1)

    def strict_trap(self, names, M, V):
        return lo(self.axis_R(names, M)) > 1 and lo(M * V) >= hi(self.C)

    def path(self, names, m0, maxsteps=400, schedule=None):
        """Slow minimum path from adoption issue m0 (string).  `schedule`, if
        given, is a function t -> list of law names used at date t (default:
        the envelope `names` at every date).  Returns (verdict, states), with
        verdict 'SAFE' (strict SAFE reached, all earlier states in the region U),
        'TRAP' (strict trap reached, all earlier states in the region U), or 'OPEN'."""
        M = I(m0)
        V = self.adoption(M)
        states = [(M, V)]
        for t in range(maxsteps):
            ns = names if schedule is None else schedule(t)
            if self.strictly_safe(ns, M, V):
                return 'SAFE', states
            if self.strict_trap(ns, M, V):
                return 'TRAP', states
            if not self.in_C(ns, M, V):
                return 'OPEN', states
            nxt = self.step(ns, M, V)
            if nxt is None:
                return 'OPEN', states
            M, V = nxt
            states.append((M, V))
        return 'OPEN', states


def fmt(x, n=8):
    return "[%s, %s]" % (mp.nstr(lo(x), n), mp.nstr(hi(x), n))
