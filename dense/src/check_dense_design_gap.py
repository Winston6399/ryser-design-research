"""Exact finite checks of the logarithmic coefficient argument. Standard library only."""
import json
from collections import Counter
from functools import cache
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def partitions(n):
    if n == 0:
        yield ()
        return
    bit = 1 << (n - 1)
    for blocks in partitions(n - 1):
        yield blocks + (bit,)
        for i, block in enumerate(blocks):
            yield blocks[:i] + (block | bit,) + blocks[i + 1:]


def mobius(blocks):
    return prod((-1)**(b.bit_count()-1) * factorial(b.bit_count()-1)
                for b in blocks)


@cache
def canonical(row_masks):
    """Canonical column masks under permutations within each distinguished side."""
    r = len(row_masks)
    c = max(m.bit_length() for m in row_masks)
    columns = [sum(1 << i for i, m in enumerate(row_masks) if m & (1 << j))
               for j in range(c)]
    return min(tuple(sorted(sum(1 << i for i, old in enumerate(order)
                                if col & (1 << old)) for col in columns))
               for order in permutations(range(r)))


def core_key(row_blocks, column_blocks):
    rows = [sum(1 << j for j, b in enumerate(column_blocks) if a & b)
            for a in row_blocks]
    v = len(rows) + len(column_blocks)
    # Connectivity on row vertices through shared columns.
    reached = rows[0]
    while True:
        expanded = reached
        for row in rows:
            if row & reached:
                expanded |= row
        if expanded == reached:
            break
        reached = expanded
    if reached.bit_count() != len(column_blocks):
        return None
    if sum(m.bit_count() for m in rows) == v - 1:
        return (v-1, ())
    while True:
        kept = [m for m in rows if m.bit_count() >= 2]
        repeated = seen = 0
        for m in kept:
            repeated |= seen & m
            seen |= m
        new = [m & repeated for m in kept]
        if new == rows:
            break
        rows = new
    indices = [j for j in range(repeated.bit_length()) if repeated & (1 << j)]
    masks = tuple(sorted(sum(1 << i for i, j in enumerate(indices) if m & (1 << j))
                         for m in rows))
    return (v-len(masks)-len(indices), canonical(masks))


def coefficient_catalog(j):
    groups = {}
    col_data = []
    for blocks in partitions(j):
        shape = tuple(sorted(b.bit_count() for b in blocks))
        if shape not in groups:
            groups[shape] = [blocks, 0]
        groups[shape][1] += 1
        col_data.append((blocks, mobius(blocks)))
    catalog = Counter()
    for row_blocks, multiplicity in groups.values():
        weight = multiplicity * mobius(row_blocks)
        for col_blocks, col_weight in col_data:
            key = core_key(row_blocks, col_blocks)
            if key is not None:
                catalog[key] += weight * col_weight
    return {key: w for key, w in catalog.items() if w}


def matching_counts(rows):
    n = len(rows)
    states = {0: 1}
    for row in rows:
        new = states.copy()
        for mask, ways in states.items():
            unused = row & ~mask
            while unused:
                bit = unused & -unused
                unused ^= bit
                nxt = mask | bit
                new[nxt] = new.get(nxt, 0) + ways
        states = new
    counts = [0] * (n+1)
    for mask, ways in states.items():
        counts[mask.bit_count()] += ways
    return counts


def log_derivative(counts):
    # Coefficients of z R'(z)/R(z) through degree nine.
    r = counts + [0] * 10
    values = [0]
    for j in range(1, 10):
        values.append(j*r[j]-sum(values[i]*r[j-i] for i in range(1, j)))
    return values


def permanent(rows):
    dp = {0: 1}
    for row in rows:
        nxt = Counter()
        for mask, ways in dp.items():
            unused = row & ~mask
            while unused:
                bit = unused & -unused
                unused ^= bit
                nxt[mask | bit] += ways
        dp = nxt
    return dp.get((1 << len(rows))-1, 0)


def core_hom(rows, columns):
    n = len(rows)
    if not columns:
        return n
    r = max(m.bit_length() for m in columns)
    classes = Counter(columns)
    total = 0
    for row_indices in product(range(n), repeat=r):
        weight = 1
        for mask, exponent in classes.items():
            common = (1 << n)-1
            for i in range(r):
                if mask & (1 << i):
                    common &= rows[row_indices[i]]
            weight *= common.bit_count()**exponent
        total += weight
    return total


def cyclic(n, shifts):
    return tuple(sum(1 << ((i+j) % n) for j in shifts) for i in range(n))


def switch(rows):
    result = list(rows)
    a, b = rows[:2]
    x, y = a & ~b, b & ~a
    toggles = (x & -x) | (y & -y)
    result[0] ^= toggles
    result[1] ^= toggles
    return tuple(result)


def inspect(rows, catalogs):
    n = len(rows)
    k = rows[0].bit_count()
    r = matching_counts(rows)
    jb = log_derivative(r)
    hom = cache(lambda cols: core_hom(rows, cols))
    for j, catalog in enumerate(catalogs, start=1):
        total = sum(w*k**leaves*hom(cols) for (leaves, cols), w in catalog.items())
        assert total == factorial(j-1)*jb[j], (n, k, j)
    complement = tuple(((1 << n)-1) ^ a for a in rows)
    p = permanent(complement)
    assert p == sum((-1)**j*a*factorial(n-j) for j,a in enumerate(r))
    s = sum(comb((a & b).bit_count(), 2) for a,b in combinations(rows,2))
    return dict(four_cycles=s, complementary_permanent=p, j_times_log_coefficients=jb[1:])


def explicit_error(k):
    """Upper bound for all matrices at the projective-plane margins, Section 5."""
    a = Fraction(3, 2)
    terms = {5: Fraction(12,k)}
    for j in range(6,13):
        bound = 60*(a/k)**(j-4)
        if j >= 8:
            bound += 16*a**(j-4)/k**(j-6)
        terms[j] = factorial(j)*bound
    terms["tail"] = 16*4**13*a**9/k**4
    total = sum(terms.values())
    assert total < Fraction(856,1000) < Fraction(7,8)
    return dict(k=k, q=k-1, terms={j: str(v) for j,v in terms.items()},
                total=str(total), decimal=float(total))


def main():
    catalogs = [coefficient_catalog(j) for j in range(1,10)]
    cases = []
    for n, design_shifts, lam in [(7,(0,1,3),1), (7,(2,4,5,6),2),
                                  (11,(1,3,4,5,9),2), (13,(0,1,3,9),1)]:
        P = cyclic(n, design_shifts)
        k = len(design_shifts)
        assert all((a & b).bit_count() == lam for a,b in combinations(P,2))
        base = inspect(P, catalogs)
        cases.append(dict(n=n,k=k,index=lam,kind="design",**base))
        for name, a in [("switch",switch(P)),("interval",cyclic(n,range(k)))]:
            result = inspect(a,catalogs)
            M = result["four_cycles"]-base["four_cycles"]
            delta = [x-y for x,y in zip(result["j_times_log_coefficients"],
                                        base["j_times_log_coefficients"])]
            assert delta[:5] == [0,0,0,4*M,-40*(k-1)*M]
            assert k-lam <= M or (k-lam-M)**2 <= 4*M
            cases.append(dict(n=n,k=k,index=lam,kind=name,excess=M,**result))
    report = dict(check="all connected partition terms versus direct matching DP through degree 9",
                  term_counts=[len(c) for c in catalogs], cases=cases,
                  explicit_error=explicit_error(2000))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
