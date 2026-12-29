# Reproducing the plane reconstruction and order-21 results


Use Python 3.10+ and Node.js 18+. The explicit order-21 certificate and its permanent checker run with standard libraries. Paths below are relative to the extracted package.

## Check the order-21 local minimum

1. Run `node src/order21_radius_permanents.js`. This recomputes both exact permanents of each of the 55 representatives by grouped Ryser summation and a positive subset recurrence.
2. Run `python src/verify_order21_radius.py`. This replays the paths to the representatives and all 3,372 certified identifications from a one-switch neighbour. Seven pairs of representatives with equal permanent pairs are compared by exact graph-isomorphism search, including possible transposition.

The matrix comparisons use the quotient by independent permutations of rows and columns and by transposition. The proof of first-neighbour transitivity is in the paper.

## Recreate the orbit and reconstruction results

1. Run `python src/plane_biclique_orbits.py` and `node src/nearest_plane_permanents.js` to recreate the orbit representatives and the order-13 and order-21 permanent tables.
2. For the independent cyclic-plane construction and the census producer, install Python `igraph==1.0.0` or make that version available in the local Python environment. Run `python src/verify_plane_biclique_orbits.py` and `python src/order21_radius_two.py`. The first command checks the Burnside formula, canonical class sizes, reverse reconstructions and full-matrix permanents. The second regenerates the order-21 paths and exact vertex permutations.
3. Repeat the two commands under “Check the order-21 local minimum” if using the regenerated census.

## Earlier sections

Run `python src/nearest_biclique.py`, `python src/verify_fano_biclique.py`, `python src/design_cut_distances.py`, and `node src/verify_design_cut_distances.js` for the earlier order-2 and order-3 results. The final radius-four paragraph about order 13 also uses the earlier project archive `ryser-switch-ball-certificates.zip` (SHA-256 `76a28a7980bc6a3e56308345c03f84f4d2b38291ad653413548e82a986284812`). Extract its `results/orbit-bfs-certified-r4/orbit_ball.json` into the same relative directory and run `node src/near_design_six_cuts.js`.
