# Programs for "Safe debt capacity when the pricing law can change"

Python 3.11.0 with `mpmath` 1.3.0 (see `requirements.txt`). Each program runs from any folder in isolated mode
(`python3 -I code/<name>.py`, or the full path to the program) and writes its printed output to `results/`
(or to the file named as its first argument). Assertions must be enabled (do not use `python -O`): the
programs stop if a checked statement fails. No data are read. Run times are wall times of one run on a desktop
computer.

Sections, theorems, propositions, lemmas and examples are those of the paper.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `debtclock.py` | - | - | module: the normalized economy of Section 3 in interval arithmetic (`mpmath.iv`): certified enclosures of quotes, the requirement ratio of a law and of the envelope, the minimum step after the slow outcome, the tests for strictly safe states, the region U and traps, and slow minimum paths |
| `examples.py` | - | - | module: the primitives of Examples 1 and 2 |
| `frontier.py` | - | - | module: bisection for a certified bracket of a frontier (lower issue reaches a strictly safe state through U, upper issue reaches a trap through U) and enclosures of the binding path between the two bracketing paths (Lemmas 4 and 5) |
| `check_examples.py` | 4 min | `results/check_examples.out` | Example 1: bracket of the rectangular capacity, adoption box in U, binding stocks at dates 0 and 1 relative to the crossing (L = 2), capacities against A and B alone, the lower bound of the no-change capacity by a cover of the segment by 40 pieces, the penalty, and the bound of Theorem 3 for K = 0. Example 2: bracket, adoption box, stocks at dates 0 to 2 (L = 3), the upper bound of the one-change capacity from the schedule "A, then B", and the bounds of Theorem 3 for K = 0, 1. The case N = 3 of Proposition 3: bracket and stocks at dates 0 to 3 (L = 4) |
| `check_lemmas.py` | 12 min | `results/check_lemmas.out` | random tests, in 50-digit arithmetic, of Lemma 1 (quote in the payoff range and solving the pricing equation; monotone in leverage and stock; stock elasticity at most Omega(v); sign rule for a transfer; maximum over the hull at a vertex), the expansion inequality of Lemma 2(c), and Lemma 3 (safe states stay safe after a minimum step under any law and outcome), on 100 random economies with 3 to 6 outcomes; the random generator has a fixed seed, so every run gives the same output |

## Notes

- `check_examples.py` uses interval arithmetic with 30 significant digits: every quote is enclosed by an
  interval whose end points are certified by the sign of the pricing equation, using the monotonicity of the
  quote in leverage and stock (Lemma 1), and every inequality is checked for the whole interval. The programs
  check finite paths; the passage to infinite histories uses the lemmas and theorems of the paper.
- `check_lemmas.py` is a test, not a proof: it uses 50-digit floating arithmetic with small tolerances, and its
  derivative of the quote is a finite difference.
- The bisections stop at fixed widths (1e-8 in Example 1, 1e-10 in Examples 2 and 3), so the brackets in the
  output are the certified results at those widths.
