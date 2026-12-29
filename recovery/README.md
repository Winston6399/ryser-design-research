# Recovery from a small number of four-cycles


## Reproduce the calculations

Use Python 3.10 or later with assertions enabled. The scripts require only the standard library. Run from the extracted archive directory.

```text
python src/verify_plane_stability.py
python src/recover_plane_stage100.py results/plane-stability-example-stage100.json
```

The first command generates `results/plane-stability-stage100.json`. It checks all eight labelled three-incidence patterns by local matrix arithmetic and by counting common neighbours in actual projective-plane perturbations at orders 17 and 223. It also checks single interchanges, row intersections of size three and compositions of switches. For the large cases it visits all pairs involving a changed row or column. Pairs of unchanged rows or columns have their original plane intersections. At order 17 a second run uses the generic input-only routine on all row and column pairs. The program compares each recovered signed incidence with the planted change.

The second command takes only a binary matrix, supplied as its order parameter `q` and the list `rows` of its zero-based column-neighbour lists. It computes both complete common-neighbour matrices. It outputs the two covers and the triples of the signed correction `D=A-P`. Subtract these entries to get the recovered plane. For the supplied example the result is 49 four-cycles and three removed incidences. Its measured covers verify the local recovery lemma beyond the sufficient uniform range. For inputs beyond that range the program reports when the measured covers are too large. Computing all pairs in this reference routine suits modest orders.
