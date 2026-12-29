# Computations on designs and permanents

Four sets of reproducible calculations on projective planes and related regular matrices. The goal is to test individual steps in a research program on the Ryser design conjecture. The general conjecture remains open in this work.

| Directory | What the computations check |
|---|---|
| [Dense complements](dense/) | Exact low-order walk coefficients and support counts used in a comparison for plane orders q ≥ 7 |
| [Recovery](recovery/) | Reconstruction from small four-cycle counts |
| [Reconstruction](reconstruction/) | Three-interchange cases and order-21 local comparisons |
| [Rank two](rank-two/) | Rank-two deviations, low cycle counts and selected permanent calculations |

Run each set from its own directory with assertions enabled. Use Python 3.10+ and Node.js 18+ for the JavaScript checks. Files under results are reference outputs. Some scripts recompute them in place, so work from a fresh checkout.

This is a computational companion. The manuscripts are being reviewed separately. Finite checks alone cannot establish a theorem for all parameter values.

These are AI-assisted research materials. OpenAI Codex contributed to derivations, code, checks and writing. The results are working claims for independent review. No peer review or priority is claimed.
