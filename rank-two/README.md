# Reproducing the eight-four-cycle classification and permanent calculations


Run from the root of the computational archive. The file `paper/plane-rank-two-reproduction-v0.1.md` lists the eight earlier commands used for the general rank-two result, the order-five permanent table and the four-cycle gap through seven. To reproduce the new results, follow the commands below in order.

```text
python src/eight_small_coverage.py
python src/eight_cycle_patterns.py
node src/eight_moment_pairs.js
python src/verify_eight_moment_pairs.py
python src/eight_core_stage99.py
node src/four_cycles_grid_stage99.js
python src/verify_eight_grid.py
python src/eight_order21_stage99.py
python src/eight_neighbours_stage99.py
node src/eight_escape_barrier.js
```

The first two commands verify supplied isomorphisms covering the generated signed supports. The next two screen all orders allowed by the analytic bound. The independent version groups by determinants evaluated at ten shifts. This gives a necessary compatibility test even if two distinct polynomials were to agree at those shifts. It recomputes the quadratic forms by subset summation and checks the complete survivor list against the first implementation.

The exterior covers and grid enumerations complete the binary realizability tests described in the manuscript. The eighth command computes permanents by direct integer subset dynamic programming and enumerates all four-move repairs. The ninth independently checks every neighbor by a modular two-column expansion whose modulus product exceeds (21!). The final command separately evaluates the path matrices by grouped inclusion--exclusion, checks the plane endpoints and compares the best peaks with the full first-step lower bounds.

For just the strict local minimum and its escape heights, use the last two commands with the included `results/eight-order21-stage99.json`. The representative is `classes[2].rows`. Each row is an unsigned integer mask, least significant bit first. The labelled witness and both permanent sequences appear in `results/eight-escape-barrier-stage99.json`. The first-step proof is independent of the exhaustive classification.

This is a local research draft. The human initiator selected the problem. AI assisted substantively with the mathematics, programming, computation, source search and drafting. Public authorship, human verification and the historical priority review remain pending.
