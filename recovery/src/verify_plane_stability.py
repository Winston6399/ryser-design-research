"""Exact witnesses for the reconstruction and the complete three-incidence table."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import json
import random

from recover_plane_stage100 import recover, recover_from_deviations


class PrimePlane:
    def __init__(self, q):
        assert q >= 2 and all(q % d for d in range(2, isqrt(q)+1))
        self.q = q
        self.n = q*q+q+1
        self.by_row = defaultdict(set)
        self.by_col = defaultdict(set)

    def original_row(self, i):
        q = self.q
        if i < q*q:
            x, y = divmod(i, q)
            return {a*q+(y-a*x) % q for a in range(q)} | {q*q+x}
        direction = i-q*q
        return set(range(direction*q, direction*q+q)) | {self.n-1}

    def original_col(self, j):
        q = self.q
        if j < q*q:
            a, b = divmod(j, q)
            return {q*x+(a*x+b) % q for x in range(q)} | {q*q+a}
        if j == self.n-1:
            return set(range(q*q, self.n))
        return set(range(q*(j-q*q), q*(j-q*q)+q)) | {self.n-1}

    def row(self, i):
        return self.original_row(i) ^ self.by_row.get(i, set())

    def col(self, j):
        return self.original_col(j) ^ self.by_col.get(j, set())

    def toggle(self, i, j):
        self.by_row[i].symmetric_difference_update({j})
        self.by_col[j].symmetric_difference_update({i})

    def switch(self, a, b, x, y):
        assert self.row(a) & {x,y} == {x} and self.row(b) & {x,y} == {y}
        for i, j in product((a,b), (x,y)):
            self.toggle(i, j)

    def actual_difference(self):
        return sorted((i,j,1 if j in self.row(i) else -1)
                      for i,cols in self.by_row.items() for j in cols)


def three_cycle(q, bits):
    plane = PrimePlane(q)
    points = [0, 1, q]
    lines = []
    for i, p in enumerate(points):
        choices = [j for j in plane.row(p) if points[i-1] not in plane.col(j)
                   and (points[(i+1)%3] in plane.col(j)) == bool(bits[(i+1)%3])]
        lines.append(min(choices))
    assert len(set(lines)) == 3
    for i, p in enumerate(points):
        plane.toggle(p, lines[i])
        plane.toggle(p, lines[(i+1)%3])
    return plane


def direct_counts(n, touched, neighbors, opposite):
    """Count common neighbours by actual length-two paths, including missing pairs."""
    selected = {i for i, ports in touched.items() if ports}
    result = {}
    m = 0
    for i in sorted(selected):
        paths = Counter(j for a in neighbors(i) for j in opposite(a))
        for j in range(n):
            if j == i or (j in selected and j < i):
                continue
            c = paths[j]
            m += c*(c-1)//2
            if c != 1:
                result.setdefault(i, {})[j] = c-1
                result.setdefault(j, {})[i] = c-1
    return m, result


def check(plane, label, expected=None, blind=False):
    q, n = plane.q, plane.n
    m, e = direct_counts(n, plane.by_row, plane.row, plane.col)
    mf, f = direct_counts(n, plane.by_col, plane.col, plane.row)
    assert m == mf and (expected is None or m == expected)
    answer = recover_from_deviations(q, plane.row, plane.col, e, f)
    assert answer['quadrangles'] == m
    assert answer['correction'] == plane.actual_difference()
    if blind:
        assert recover(q, [plane.row(i) for i in range(n)]) == answer
    return dict(case=label, q=q, quadrangles=m, distance=answer['distance'],
                covers=[len(answer['rows']),len(answer['columns'])],
                max_positive_deviation=max((x for row in e.values() for x in row.values()), default=0),
                all_pairs_input_only=blind, within_uniform_bound=answer['guaranteed_range'])


def local_offsets():
    def transpose(a):
        return list(zip(*a))
    def mul(a,b):
        return [[sum(x*y for x,y in zip(row,col)) for col in transpose(b)] for row in a]
    d = [[int(j==(i+1)%3)-int(j==i) for j in range(3)] for i in range(3)]
    h = mul(d,transpose(d))
    answer = {}
    for bits in product(range(2),repeat=3):
        p = [[int(i==j)+bits[i]*int(j==(i-1)%3) for j in range(3)] for i in range(3)]
        l = mul(p,transpose(d))
        value = sum((l[i][j]+l[j][i]+h[i][j])**2 - 2*l[i][j]**2
                    for i,j in product(range(3),repeat=2))
        assert value == (-12 if sum(bits) in (0,3) else -8)
        answer[''.join(map(str,bits))] = value//4
    return answer


def test():
    offsets = local_offsets()
    examples = []
    for q in (17, 223):
        examples.append(check(PrimePlane(q), 'plane', 0, blind=q==17))
        single = PrimePlane(q)
        a,b = 0,1
        single.switch(a,b,min(single.row(a)-single.row(b)),min(single.row(b)-single.row(a)))
        examples.append(check(single,'one switch',2*(q-1),blind=q==17))
        for key, offset in offsets.items():
            examples.append(check(three_cycle(q,list(map(int,key))), 'three '+key,
                                  3*q+offset, blind=q==17))
        repeated = PrimePlane(q)
        for _ in range(2):
            x = min(repeated.row(a)-repeated.row(b))
            y = min(repeated.row(b)-repeated.row(a))
            partner = min(s for s in repeated.col(y)-repeated.col(x) if s not in (a,b))
            repeated.switch(a,partner,x,y)
        examples.append(check(repeated,'row overlap three',blind=q==17))
        assert examples[-1]['max_positive_deviation'] >= 2
    rng = random.Random(100)
    for steps in (2,4,8,12):
        plane = PrimePlane(223)
        for _ in range(steps):
            a,b = rng.sample(range(plane.n),2)
            x = rng.choice(sorted(plane.row(a)-plane.row(b)))
            y = rng.choice(sorted(plane.row(b)-plane.row(a)))
            plane.switch(a,b,x,y)
        examples.append(check(plane,'random switches '+str(steps)))
    return dict(local_offsets=offsets, cases=examples)


if __name__ == '__main__':
    report = test()
    dest = Path(__file__).resolve().parents[1]/'results'/'plane-stability-stage100.json'
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(len(report['cases']), 'exact witnesses', flush=True)
