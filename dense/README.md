# Reproduce the effective complementary permanent comparison


From the root of the reproduction archive run Python 3.10 or newer with assertions enabled:

    python src/check_dense_gap_walks.py
    python src/audit_dense_gap_catalog.py

The program uses the standard library. It rebuilds all connected edge supports through eleven edges, checks the included catalogue, reproduces its first nine levels by partition pairs, and evaluates four matching polynomials separately. It also checks the walk bound through length 60 for the planes of orders two and three. The output should match the parsed JSON in [the reference report](results/dense-gap-walks-stage102.json). For each small degree the first reported millionth is rounded down and the three losses are rounded up. A smaller sufficient margin used across all finite degrees is $1/50$. The general-degree certificate needs only the margin $9/10$ at degrees at least 32.

The second command independently reconstructs all 445 coefficients through eleven edges using integer row degrees and multisets of column vectors. It has its own connectivity, leaf-removal, and isomorphism routines. Its output is [the separate catalogue audit](results/dense-gap-catalog-audit-stage102.json). The catalogue uses row bitmasks for the pruned bipartite support, the number of discarded leaves, and the exact rational coefficient in the formal logarithm. The empty core represents a tree whose homomorphism count carries a factor equal to the order of the matrix. The scripts keep the two colours distinguished. All arithmetic entering the comparison uses integers and fractions.

The proof and scripts were developed with substantial AI assistance. The author field awaits confirmation by the prospective human author.
