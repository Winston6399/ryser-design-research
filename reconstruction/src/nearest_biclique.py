"""Exact small-order witnesses for nearest K3,3 copies in projective planes."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import json

from audit_three_shore import permanent

OUT = Path(__file__).resolve().parents[1]/'results/nearest-biclique-stage95.json'


def fano():
    n = 7
    a = tuple(sum(1<<j for j in range(n) if not ((i+1)&(j+1)).bit_count()%2) for i in range(n))
    targets = []
    for rs in combinations(range(n),3):
        others = sorted(set(range(n))-set(rs))
        for cs in combinations(range(n),3):
            mask = sum(1<<j for j in cs)
            for missing in permutations(sorted(set(range(n))-set(cs))):
                b = [mask]*n
                for i,j in zip(others,missing):
                    b[i] = 127^mask^(1<<j)
                targets.append(tuple(b))

    def errors(b,t):
        return sum((r&~s).bit_count() for r,s in zip(b,t))

    @cache
    def steps(b):
        ans = []
        for i,j in combinations(range(n),2):
            for x in range(n):
                if not (b[i]&~b[j])>>x&1:
                    continue
                for y in range(n):
                    if (b[j]&~b[i])>>y&1:
                        flip = (1<<x)|(1<<y)
                        nxt = list(b)
                        nxt[i] ^= flip
                        nxt[j] ^= flip
                        ans.append(((i,j,x,y),tuple(nxt)))
        return ans

    def solve(t,b,left):
        delta = errors(b,t)
        if not delta:
            return []
        if delta > 2*left:
            return None
        for switch,nxt in steps(b):
            path = solve(t,nxt,left-1)
            if path is not None:
                return [switch]+path
        return None

    # First establish the strict lower bound from the q=2 triangle obstruction
    # (given in the manuscript), then exhaust every candidate at distance four.
    first = None
    count = 0
    for t in targets:
        path = solve(t,a,4)
        if path is not None:
            count += 1
            if first is None:
                first = (t,path)
    distance = 4
    if not count:
        distance = 5
        for t in sorted(targets,key=lambda t:errors(a,t)):
            path = solve(t,a,5)
            if path is not None:
                first = (t,path)
                break
    if first is None:
        raise RuntimeError('additional search depth needed')
    return dict(root=a,examined_targets=len(targets),count_at_most_four=count,
                distance=distance,witness_rows=first[0],path=first[1])


def ternary():
    pts=sorted(v for v in product(range(3),repeat=3) if next((x for x in v if x),0)==1)
    a=tuple(sum(1<<j for j,v in enumerate(pts) if sum(x*y for x,y in zip(u,v))%3==0) for u in pts)
    incidences=lambda i,j: (a[i]>>j)&1
    all_ends=set()
    representative=None
    spectra=Counter()
    for vertices in combinations(range(13),3):
        sides=[]
        for i in vertices:
            j,k=(v for v in vertices if v!=i)
            common=a[j]&a[k]
            assert common.bit_count()==1
            sides.append(common.bit_length()-1)
        if len(set(sides))!=3:
            continue
        options=[]
        for i,line in zip(vertices,sides):
            options.append([(p,h) for p in range(13) if p not in vertices and incidences(p,line)
                            for h in range(13) if h not in sides and incidences(i,h) and not incidences(p,h)])
        assert all(len(choices)==2 for choices in options)
        ends=[]
        for ports in product(*options):
            b=list(a)
            for i,line,(p,h) in zip(vertices,sides,ports):
                change=(1<<line)|(1<<h)
                b[i]^=change
                b[p]^=change
            b=tuple(b)
            assert b not in all_ends
            all_ends.add(b)
            assert sum((b[i]&b[j]&b[k]).bit_count()>=3 for i,j,k in combinations(range(13),3))==1
            ends.append(b)
        if representative is None:
            representative=dict(vertices=vertices,sides=sides)
            for b in ends:
                spectra[(permanent(b),permanent([8191^x for x in b]))]+=1
    assert len(all_ends)==(comb(13,3)-13*comb(4,3))*8
    return dict(labelled_endpoints=len(all_ends),one_triangle=representative,
                permanent_pairs=[dict(sparse=p,dense=q,per_triangle=n) for (p,q),n in sorted(spectra.items())])


if __name__=='__main__':
    result=dict(q3=ternary(),q2=fano(),AI_assisted=True)
    OUT.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(result)
