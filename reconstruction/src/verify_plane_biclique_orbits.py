"""Independent checks by Burnside counting, cyclic planes, and exact graph canonization."""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, prod
from pathlib import Path
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'vendor'))
import igraph as ig
from audit_three_shore import permanent


def class_counts(p,e):
    m=p**e-1
    minus=0 if p==2 else m//2
    ordinary,correlations=0,0
    for power in range(e):
        for lengths,sign,multiplicity in [((1,1,1),1,1),((2,1),-1,3),((3,),1,2)]:
            a=sign*p**power
            d=[gcd(m,a**l-1) for l in lengths]
            w=[sum(a**j for j in range(l)) for l in lengths]
            ordinary+=multiplicity*gcd(m,a-1)*prod(n-1 for n in d)
            for s in range(1<<len(d)):
                included=[i for i in range(len(d)) if s>>i&1]
                g=gcd(m,1+a,*(w[i]*(m//d[i]) for i in included))
                if minus%g==0:
                    correlations+=multiplicity*(-1)**(len(d)-len(included))*g*prod(d[i] for i in included)
    assert ordinary%(6*e)==0 and (ordinary+correlations)%(12*e)==0
    return dict(side_preserving=ordinary//(6*e),with_duality=(ordinary+correlations)//(12*e))


def canonical(rows,with_order=False):
    n=len(rows)
    edges=[(i,n+j) for i,r in enumerate(rows) for j in range(n) if r>>j&1]
    graph=ig.Graph(n=2*n,edges=edges)
    # Keep a prefix for the relevant colour before serializing the canonical graph.
    def code(left):
        order=graph.canonical_permutation(color=[left]*n+[1-left]*n)
        position={old:new for new,old in enumerate(order)}
        image=sorted(tuple(sorted((position[i],position[j]))) for i,j in edges)
        return tuple(image),order
    a,b=code(0),code(1)
    best=min((a,b),key=lambda result:result[0])
    return (best if with_order else (a[0],best[0]))


def direct(q,record,statistics):
    n=q*q+q+1
    diff={3:(0,1,3,9),4:(0,1,4,14,16)}[q]
    model=tuple(sum(1<<((j+d)%n) for d in diff) for j in range(n))
    assert all((a&b).bit_count()==1 for a,b in combinations(model,2))
    assert canonical(model)==canonical(record['design_rows'])
    points=(0,1,2)
    cols=[(model[points[(i+1)%3]]&model[points[(i+2)%3]]).bit_length()-1 for i in range(3)]
    assert len(set(cols))==3
    options=[]
    for x,l in zip(points,cols):
        options.append([(y,h) for y in range(n) for h in range(n) if y not in points and h not in cols
                        and model[y]>>l&1 and model[x]>>h&1 and not model[y]>>h&1])
    sides,full=Counter(),Counter()
    for ports in product(*options):
        b=list(model)
        for x,l,(y,h) in zip(points,cols,ports):
            change=(1<<l)|(1<<h)
            b[x]^=change;b[y]^=change
        one,both=canonical(b)
        sides[one]+=1;full[both]+=1
    output=[]
    for item,expected in zip([{'rows':model}]+record['classes'],[statistics['design']]+statistics['endpoints']):
        r=item['rows']
        if 'parameter' in item:
            assert full.pop(canonical(r)[1])==item['parameter_orbit']*(q-1)**2
        values=[permanent(r),permanent([((1<<n)-1)^x for x in r])]
        assert values==[int(expected['sparse']),int(expected['dense'])]
        output.append(values)
    assert not full
    return dict(permanent_pairs=output,side_preserving_classes=len(sides),number_of_decorations=prod(map(len,options)))


def direct_parents(rows):
    # Reverse increasing switches on a K3,3, using no two-overlap filter.
    n=len(rows)
    tri,cm=next((v,rows[v[0]]&rows[v[1]]&rows[v[2]]) for v in combinations(range(n),3)
                if (rows[v[0]]&rows[v[1]]&rows[v[2]]).bit_count()==3)
    sides=[j for j in range(n) if cm>>j&1]
    pts=[i for i in range(n) if not rows[i]&cm]
    exterior_lines=[h for h in range(n) if all(not rows[i]>>h&1 for i in tri)]
    ports=[(p,h) for p in pts for h in exterior_lines if rows[p]>>h&1]
    found=set()
    for triples in permutations(ports,3):
        if any(len(set(v))<3 for v in zip(*triples)):
            continue
        # Before any inverse switch, untouched rows must already meet pairwise in one column.
        touched=set(tri)|{p for p,h in triples}
        if any((rows[i]&rows[j]).bit_count()!=1 for i,j in combinations(set(range(n))-touched,2)):
            continue
        for ls in permutations(sides):
            b=list(rows)
            for x,l,(p,h) in zip(tri,ls,triples):
                flip=(1<<l)|(1<<h)
                b[x]^=flip;b[p]^=flip
            if all((a&c).bit_count()==1 for a,c in combinations(b,2)):
                found.add(tuple(b))
    return found


if __name__=='__main__':
    data=json.loads((ROOT/'results/nearest-plane-orbits-stage96.json').read_text())
    stats=json.loads((ROOT/'results/nearest-plane-permanents-stage96.json').read_text())
    counts={str(p**e):class_counts(p,e) for p,e in [(3,1),(2,2),(5,1),(7,1),(2,3),(3,2),(11,1),(13,1),(2,4)]}
    assert counts==data['orbit_counts']
    checks={}
    for name,record in data['planes'].items():
        q=int(name)
        checks[name]=direct(q,record,stats[name])
        assert checks[name]['side_preserving_classes']==counts[name]['side_preserving']
        for c in record['classes']:
            found=direct_parents(c['rows'])
            assert len(found)==c['parent_planes'] and tuple(record['design_rows']) in found
    result=dict(burnside=counts,direct=checks,all_parent_counts_rechecked=True,AI_assisted=True)
    (ROOT/'results/nearest-plane-independent-stage96.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
