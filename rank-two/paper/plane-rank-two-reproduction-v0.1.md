# Reproducing the plane rank-two calculations

The manuscript is in `paper/plane-rank-two-v0.1.tex`. The separate TeX archive contains the same file named `main.tex`. A local build needs pdfLaTeX and two passes. The computational archive uses Node.js (18 or later) and Python (3.10 or later). All verification commands use their standard libraries. Run from the root of the extracted archive with Python assertions enabled.

```
node src/affine_subset_orbits.js
node src/verify_affine_subsets.js
node src/plane_shuffle_ryser.js
python src/verify_plane_shuffle_glynn.py
python src/verify_plane_shuffle_q4.py
python -c "import sys; sys.path.insert(0, 'src'); from low_quadrangle_patterns import verify_patterns; print(verify_patterns())"
node src/order_plane_small_cycles.js
python src/verify_all_orders_small_cycles.py
```

The first two commands construct the orbits of all affine point subsets over fields of orders 2, 3 and 5 and verify them by a separate full affine-group enumeration. The third computes the design permanents and one-exchange increments by inclusion--exclusion. The fourth computes each exchange size in the reported table directly by a sign sum, including both choices at order five. The fifth constructs an order-four plane from a cyclic difference set and uses direct integer subset dynamic programming.

The last three commands verify the signed Gram pattern catalogue, solve for every possible order from a column moment, and independently check the finite range implied by the norm bound. Three input files provide the positive graph extension certificates, signed pattern representatives and relabellings. Their certification uses only Python. The optional discovery function in `low_quadrangle_patterns.py` uses python-igraph to search for relabellings. It is unnecessary for reproducing the proof.

Reports live in `results/`. Long permanents in the numerical reports are decimal strings. The numerical kernels use exact integer arithmetic, with the small within-direction sums in JavaScript bounded by `5*31**5` before conversion to BigInt. The function `permanent` in `audit_three_shore.py` is the only routine used from that earlier project file. The analytic reconstruction proof is in the manuscript.

This is a local review version. The human initiator chose the problem. AI contributed substantively to derivations, programming, verification, literature search and writing. Public authorship, historical priority and human review remain pending.
