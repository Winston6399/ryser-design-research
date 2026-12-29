"""Semilinear triangle parameters and small-plane parent reconstruction."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import json

from plane_biclique_recovery import parents

RESULTS=Path(__file__).resolve().parents[1]/'results'


def orbit(q,p,seed,dual=True):
    m=q-1
    minus=m//2 if p!=2 else 0
    todo=[seed]
    seen={seed}
    while todo:
        t,x,y,z=todo.pop()
        moves=[(t,y,z,x),(-t,-y,-x,-z),(p*t,p*x,p*y,p*z)]
        if dual:
            moves.append((minus-t-x-y-z,x,y,z))
        for v in moves:
            w=tuple(a%m for a in v)
            if w not in seen:
                seen.add(w)
                todo.append(w)
    return seen


def catalogue(q,p,dual):
    seen=set()
    records=[]
    for t in range(q-1):
        for xyz in product(range(1,q-1),repeat=3):
            seed=(t,*xyz)
            if seed not in seen:
                block=orbit(q,p,seed,dual)
                seen.update(block)
                records.append((seed,len(block)))
    assert len(seen)==(q-1)*(q-2)**3
    return records


def small_plane(q):
    def mul(a,b):
        if q!=4:
            return a*b%q
        v=(a if b&1 else 0)^((a<<1) if b&2 else 0)
        return v^7 if v&4 else v

    gen=2
    powers=[1]
    for i in range(1,q-1):
        powers.append(mul(powers[-1],gen))
    assert len(set(powers))==q-1
    points=sorted(v for v in product(range(q),repeat=3) if next((a for a in v if a),0)==1)

    def normalization(v):
        first=next(a for a in v if a)
        inv=powers[-powers.index(first)%(q-1)]
        return tuple(mul(a,inv) for a in v)

    def dot(a,b):
        x,y,z=[mul(t,s) for t,s in zip(a,b)]
        return x^y^z if q==4 else (x+y+z)%q

    root=tuple(sum(1<<j for j,w in enumerate(points) if not dot(v,w)) for v in points)
    vertices=[points.index(tuple(int(k==i) for k in range(3))) for i in range(3)]
    def row(i,r):
        v=[0]*3
        v[(i+1)%3]=powers[r%(q-1)]
        v[(i+2)%3]=1
        return points.index(normalization(v))

    def endpoint(pvalues,ratios):
        matrix=list(root)
        minus=(q-1)//2 if q%2 else 0
        for i,(a,x) in enumerate(zip(pvalues,ratios)):
            point=row(i,a)
            line=row(i,minus-a-x)
            vertex=vertices[i]
            flip=(1<<vertex)|(1<<line)
            assert matrix[vertex]&flip==1<<line and matrix[point]&flip==1<<vertex
            matrix[vertex]^=flip
            matrix[point]^=flip
        return tuple(matrix)
    return root,endpoint


def classify_small(q):
    p=2 if q==4 else q
    root,endpoint=small_plane(q)
    n=len(root)
    triangles=comb(n,3)-n*comb(q+1,3)
    records=[]
    for (t,*ratios),size in catalogue(q,p,True):
        rows=endpoint((t,0,0),ratios)
        ancestry=parents(rows,q)
        assert root in ancestry
        records.append(dict(parameter=[t,*ratios],parameter_orbit=size,rows=rows,
                            parent_planes=len(ancestry),labelled_from_fixed_plane=size*(q-1)**2*triangles))
    assert sum(v['labelled_from_fixed_plane'] for v in records)==triangles*((q-1)*(q-2))**3
    return dict(q=q,design_rows=root,triangles=triangles,classes=records)


if __name__=='__main__':
    table={}
    for q,p in [(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13),(16,2)]:
        table[q]={'side_preserving':len(catalogue(q,p,False)),
                  'with_duality':len(catalogue(q,p,True))}
    small={q:classify_small(q) for q in (3,4)}
    result=dict(orbit_counts=table,planes=small,AI_assisted=True)
    (RESULTS/'nearest-plane-orbits-stage96.json').write_text(json.dumps(result,indent=2)+'\n')
    print(table)
    for q,row in small.items():
        print(q,[(c['parameter'],c['parent_planes'],c['labelled_from_fixed_plane']) for c in row['classes']])
