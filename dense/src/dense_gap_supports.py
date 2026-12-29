"""Connected logarithmic matching coefficients by unlabelled edge supports."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import factorial, prod


def transpose(rows):
    return tuple(sum(1 << i for i, m in enumerate(rows) if m >> j & 1)
                 for j in range(max(rows).bit_length()))


@cache
def canonical(rows):
    """Keep the two colours distinguished; permute only the smaller part."""
    rev = len(rows) > max(rows).bit_length()
    cols = rows if rev else transpose(rows)
    size = max(cols).bit_length()
    key = min(tuple(sorted(sum((m >> old & 1) << i for i, old in enumerate(order))
                           for m in cols)) for order in permutations(range(size)))
    return key if rev else transpose(key)


def extensions(rows):
    width = max(rows).bit_length()
    for i in range(len(rows)):
        for c in range(width+1):
            if not rows[i] & (1 << c):
                r = list(rows)
                r[i] |= 1 << c
                yield canonical(tuple(sorted(r)))
    for c in range(width):
        yield canonical(tuple(sorted((*rows, 1 << c))))


def automorphisms(rows):
    if len(rows) < max(rows).bit_length():
        rows = transpose(rows)
    base = sorted(rows)
    copies = prod(factorial(base.count(x)) for x in set(base))
    return copies * sum(
        sorted(sum((m >> old & 1) << i for i, old in enumerate(order)) for m in rows) == base
        for order in permutations(range(max(rows).bit_length())))


def prune(rows):
    leaves = 0
    while True:
        if sum(x.bit_count() for x in rows) == len(rows)+max(rows).bit_length()-1:
            return (), leaves+len(rows)+max(rows).bit_length()-1
        if any(m.bit_count()==1 for m in rows):
            leaves += sum(m.bit_count()==1 for m in rows)
            rows = tuple(m for m in rows if m.bit_count()>1)
            continue
        cols = transpose(rows)
        if all(m.bit_count()>1 for m in cols):
            return canonical(tuple(sorted(rows))), leaves
        leaves += sum(m.bit_count()==1 for m in cols)
        rows = transpose(tuple(m for m in cols if m.bit_count()>1))


def support_catalog(order):
    result = [defaultdict(Fraction) for _ in range(order+1)]
    layer = {(1,)}
    for e in range(1,order+1):
        for rows in layer:
            key = prune(rows)
            cols = transpose(rows)
            edges = [(i,j) for i,m in enumerate(rows) for j in range(len(cols)) if m>>j&1]
            aut = automorphisms(rows)
            for j in range(e,order+1):
                for added in combinations_with_replacement(range(e),j-e):
                    dr = [m.bit_count() for m in rows]
                    dc = [m.bit_count() for m in cols]
                    multiplicities = [1]*e
                    for h in added:
                        a,b=edges[h]
                        dr[a]+=1
                        dc[b]+=1
                        multiplicities[h]+=1
                    numerator=prod(factorial(v-1) for v in dr+dc)
                    denominator=aut*prod(factorial(v) for v in multiplicities)
                    result[j][key] += (-1)**(len(dr)+len(dc))*Fraction(numerator,denominator)
        if e<order:
            layer={h for rows in layer for h in extensions(rows)}
    return result
