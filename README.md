# Binary prediction with optional batch observations

Computational companion to Atsuo Sadahiro, [Sharp moment requirements for binary prediction with optional batch observations](https://hexagonmath.org/2612.02659v1). Version 1.0.0.

Run from this directory with Python 3.9+ and the standard library.

    python3 verify.py > actual.txt
    diff -u expected.txt actual.txt

The calculations use rational arithmetic. Decimal margins are rounded for display. The script checks bounds for the two critical constants using alternating series, ten strict inequalities, a further exponent interval and 3,383 finite lattice tails. These are selected checks, not a formal verification or proof of the asymptotic results.

For “Identical observations, opposite predictions”, the two weight vectors use denominator 56. The code compares moments and batch probabilities, then evaluates two immediate predictions and all sixteen batch rules. The minimum equal-prior average regret lower-bounds worst-case regret even for mixtures. A fair mixture of two batch rules attains that bound for both priors. The value 9/1792 applies to this pair only.

The numerical checks adapt the author's MX99 audit. The two-prior enumeration was added for this release. OpenAI ChatGPT assisted with derivations, writing and code. MIT applies to this repository. The linked paper is separate.
