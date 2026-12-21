# Safe debt capacity when the pricing law can change

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25307239 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25307240

## What this is

A paper (`paper/safe_debt_changing_law.pdf`, with its LaTeX source), the programs behind its computations
(`code/`), and their saved outputs (`results/`).

## Summary

How much debt can a government roll over for sure when it does not know the probability law with which
investors price its debt, and that law may change over time? In an overlapping-generations economy with
capital, the government has no taxes and must refinance maturing debt from new sales to the young. The law of
productivity growth and capital survival lies in a known set (a polytope of laws) and is chosen by an adverse
Nature. A rectangular stress test lets the law change at every date; a fixed-law test never lets it change.
The paper allows at most K changes on any history and compares the safe capacities. Under log utility, and
when the frontier issue starts in the region where debt builds up:

- **Rectangular capacity.** It is reached along one deterministic path of slow-growth outcomes (the binding
  path), and the plan that issues the minimum each date, which needs no knowledge of the law, attains it.
- **How many changes.** K changes reproduce the rectangular capacity if and only if K >= L - 1, where L is the
  smallest number of blocks of consecutive dates in which one law is the worst on the binding path; with fewer
  changes capacity is strictly larger.
- **Convergence.** The excess of the K-change capacity over the rectangular capacity, in logarithms, is bounded
  by a quantity that falls geometrically in K. The excess of the fixed-law capacity is bounded linearly in the
  total-variation size of the set of laws.
- **Transfers.** When the set of laws is spanned by transfers of probability between two outcomes, L - 1 is at
  most the number of payoff crossings passed on the binding path; for a single transfer, one change suffices.
- **Examples.** Constructed examples need exactly one, two and three changes, and for every N there is one that
  needs exactly N. In the one-change example the fixed-law test overstates the safe debt share by 0.124 to 0.126
  percentage points of saving; in the two-change example the second change is worth at most 6.1e-9 in the
  issue ratio.

Limits. The results are proved for log utility, a finite set of outcomes and a polytope of laws, and assume
that the frontier issue starts in the region where debt builds up; this is checked in the examples, not
derived from primitives. Capacity means funding on every admitted history, with debt priced as a safe asset;
pricing of debt that may default, taxes and welfare are not studied. The penalties of fewer changes are bounded
only from above. The examples are constructed and are not estimates. The closest earlier work is on robust
decision problems in which parameters may deviate a bounded number of times (Mannor, Mebel and Xu, 2012, 2016),
which is solved by adding a counter to the state; here the counter is not needed for the frontier, which
reduces to the blocks of worst laws on one path. The last section of the paper lists which statements are
proved and which are checked by computation.

## How to run

Python 3.11.0 with `mpmath` 1.3.0 (`requirements.txt`). From any folder:

    python3 -I code/check_examples.py
    python3 -I code/check_lemmas.py

(On Windows, `py -3 -I` in place of `python3 -I`; give the path to the program.) The first certifies, in
interval arithmetic, every number of the examples of Section 5 and writes `results/check_examples.out`; the
second tests the lemmas of Section 3 on random economies and writes `results/check_lemmas.out`.
Together they take about sixteen minutes. `code/README.md` gives the run times and the statements supported. To rebuild the paper: `pdflatex
safe_debt_changing_law.tex`, three times, in `paper/`; the reference list is written out in the source.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. The author chose the
problem, directed the work at each stage, decided which results to pursue and set the standards of
verification. Under that direction the AI systems were used to derive and check the proofs, to write the
programs, to run the computations and to draft the text. The author has read the statements of the results and
followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line
verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and
corrected them where needed. The author is responsible for the content and for any errors. The results have not
yet been peer reviewed.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Safe debt capacity when the pricing law can change.* Version 1.0, 16 December 2026. https://doi.org/10.5281/zenodo.25307239 (all versions); https://github.com/tatashbar/safe-debt-capacity-changing-law.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
