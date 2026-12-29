"""Recover a labelled projective plane from its perturbed binary incidence rows."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import argparse
import json


def gram_deviation(lines):
    result = {}
    for i, j in combinations(range(len(lines)), 2):
        value = len(lines[i] & lines[j]) - 1
        if value:
            result.setdefault(i, {})[j] = value
            result.setdefault(j, {})[i] = value
    return result


def cover(q, n, deviation, other, opposite_neighbors):
    counts = [0] * n
    for j in other:
        for i in opposite_neighbors(j):
            counts[i] += 1
    t = len(other)
    k = q + 1
    assert sum(counts) == k*t
    assert n*sum(x*x for x in counts) - (k*t)**2 == q*t*(n-t)
    positive = {i:sum(max(0, v) for v in row.values()) for i, row in deviation.items()}
    for i, row in deviation.items():
        assert sum(row.values()) == 0
        assert all(k-counts[j] <= positive[i]+positive[j] for j in row)
    chosen = {i for i in range(n) if 4*positive.get(i, 0) >= q or 2*counts[i] >= q}
    assert all(i in chosen or j in chosen for i, row in deviation.items() for j in row)
    return chosen


def private_neighbors(own, other, neighbors, required):
    count = defaultdict(int)
    for a in own:
        for j in neighbors(a):
            if j not in other:
                count[j] += 1
    witnesses = {a:sorted(j for j in neighbors(a) if count[j] == 1) for a in own}
    assert all(len(js) >= required for js in witnesses.values())
    return witnesses


def recover_from_deviations(q, row_neighbors, col_neighbors, e, f):
    """Input E and F contain only nonzero deviations. Return D=A-P as signed triples."""
    n = q*q + q + 1
    four_norm = sum(x*x for row in e.values() for x in row.values())
    assert four_norm == sum(x*x for row in f.values() for x in row.values())
    m, rem = divmod(four_norm, 4)
    assert not rem
    u = cover(q, n, e, f, col_neighbors)
    v = cover(q, n, f, e, row_neighbors)
    guaranteed = 72*m <= q*q
    if guaranteed:
        assert max(len(u), len(v))*q <= 18*m
    h = q+2-len(u)-len(v)
    if h <= 0:
        raise ValueError("The detected covers are too large for the recovery lemma.")
    cols = private_neighbors(u, v, row_neighbors, h)
    rows = private_neighbors(v, u, col_neighbors, h)
    changes = []
    for a in sorted(u):
        for b in sorted(v):
            delta = e.get(rows[b][0], {}).get(a, 0)
            assert all(e.get(i, {}).get(a, 0) == delta for i in rows[b])
            assert all(f.get(j, {}).get(b, 0) == delta for j in cols[a])
            if delta:
                assert int(b in row_neighbors(a))-delta in (0, 1)
                changes.append((a, b, delta))
    d = sum(val > 0 for _, _, val in changes)
    assert len(changes) == 2*d and d*h <= m
    assert d*(q+1-d) <= m <= d*(q+1)+d*(d-1)//2
    return dict(quadrangles=m, distance=d, guaranteed_range=guaranteed, rows=sorted(u),
                columns=sorted(v), private_lower=h, correction=changes)


def recover(q, rows):
    if type(q) is not int or q < 2:
        raise ValueError("The plane order q must be an integer of at least two.")
    n, k = q*q+q+1, q+1
    if len(rows) != n:
        raise ValueError("Incorrect order for the supplied q.")
    if any(len(line) != k or len(set(line)) != k or
           any(type(j) is not int or not 0 <= j < n for j in line) for line in rows):
        raise ValueError("Row entries must be distinct zero-based column indices with the stated margin.")
    lines = [set(line) for line in rows]
    cols = [set() for _ in lines]
    for i, line in enumerate(lines):
        for j in line:
            cols[j].add(i)
    if any(len(c) != k for c in cols):
        raise ValueError("Incorrect column margin.")
    result = recover_from_deviations(q, lines.__getitem__, cols.__getitem__,
                                     gram_deviation(lines), gram_deviation(cols))
    for i, j, val in result['correction']:
        if val == 1:
            lines[i].remove(j)
        else:
            lines[i].add(j)
    assert all(len(line) == k for line in lines) and not gram_deviation(lines)
    assert all(sum(j in line for line in lines) == k for j in range(n))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='JSON object containing q and rows of zero-based column indices')
    data = json.loads(parser.parse_args().input.read_text(encoding='utf-8'))
    print(json.dumps(recover(data['q'], data['rows']), indent=2))
