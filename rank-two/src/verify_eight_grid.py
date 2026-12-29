"""Independent grid census by choosing each symbol's transversal separately."""
from itertools import combinations,permutations,product
from collections import Counter
from eight_cycle_patterns import RESULTS
import json


def matching(rest):
    if not rest:
        yield ()
        return
    for v in rest[1:]:
        for tail in matching(tuple(x for x in rest[1:] if x!=v)):
            yield ((rest[0],v),)+tail


def sorted_pairs(pairs):
    return tuple(sorted(tuple(sorted(p)) for p in pairs))


def pair_orbits(groups):
    reps=set()
    allpairs={sorted_pairs(p) for p in matching(tuple(range(8))) if all(i//2!=j//2 for i,j in p)}
    for g in groups:
        orbit=set()
        for p in permutations(range(4)):
            for flips in product(range(2),repeat=4):
                image=[2*p[x//2]+((x%2)^flips[x//2]) for x in range(8)]
                orbit.add(sorted_pairs((image[i],image[j]) for i,j in g))
        assert not reps&orbit
        reps.update(orbit)
    assert reps==allpairs
    return len(reps)


def arrays(rows,e):
    opts=[]
    for v in rows[1]:
        want=[1+e[u][v] for u in rows[0]]
        opts.append([sum(1<<(4*a+b) for a,b in enumerate(seq))
                     for seq in product(range(4),repeat=4) if [seq.count(i) for i in range(4)]==want])
    return [(a,b,c,d) for a in opts[0] for b in opts[1] if not a&b
            for c in opts[2] if not (a|b)&c for d in opts[3] if (a|b|c|d)==65535]


def fit(a,b,r,s,e):
    return all((x&y).bit_count()==1+e[i][j] for x,i in zip(a,r) for y,j in zip(b,s))


def norm(table):
    def perm(v):
        return tuple(next(i for i,row in enumerate(table[1]) if row>>(4*v+b)&1) for b in range(4))
    indices=sorted(range(4),key=perm)
    return tuple(tuple(sum(((row>>(4*idx))&15)<<(4*t) for t,idx in enumerate(indices))
                       for row in a) for a in table)


if __name__=='__main__':
    cases=json.loads((RESULTS/'four-cycles-grid-stage99.json').read_text())
    e=json.loads((RESULTS/'eight-large-support-stage99.json').read_text())['levels'][0][0]
    flip=next(p for p in permutations(range(4)) if p[0]%2 and all(e[i][j]==e[p[i]][p[j]] for i,j in combinations(range(4),2)))
    assert flip[2]%2 and pair_orbits([v['grouping'] for v in cases])>0
    report=[]
    for case in cases:
        rows=[[4*(i//2)+(i%2)+t for i in group for t in (0,2)] for group in case['grouping']]
        root=tuple(0x1111<<i for i in range(4))
        xs,ys,zs=[arrays([rows[0],r],e) for r in rows[1:]]
        seen=Counter()
        for x in xs:
            candidates_y=[y for y in ys if fit(x,y,rows[1],rows[2],e)]
            candidates_z=[z for z in zs if fit(x,z,rows[1],rows[3],e)]
            for y in candidates_y:
                for z in candidates_z:
                    if fit(y,z,rows[2],rows[3],e):seen[norm((root,x,y,z))]+=1
        assert set(seen)=={tuple(map(tuple,t)) for t in case['examples']}
        report.append(dict(anchored_solutions=sum(seen.values()),sorted_solutions=len(seen)))
    print(report)
    (RESULTS/'eight-grid-independent-stage99.json').write_text(json.dumps(report,indent=2))
