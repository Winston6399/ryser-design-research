"""Exact moment conditions for at most seven quadrangles in a 21-by-21 matrix."""
from collections import Counter
from itertools import combinations
from math import isqrt
from pathlib import Path
import json

RESULTS=Path(__file__).resolve().parents[1]/'results'


def det(rows):
    a=[r[:] for r in rows]
    sign=den=1
    for k in range(len(a)-1):
        if not a[k][k]:
            i=next((t for t in range(k+1,len(a)) if a[t][k]),None)
            if i is None:return 0
            a[k],a[i]=a[i],a[k]
            sign=-sign
        pivot=a[k][k]
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                num=a[i][j]*pivot-a[i][k]*a[k][j]
                assert num%den==0
                a[i][j]=num//den
        den=pivot
    return sign*a[-1][-1]


def powers(e):
    result=[e]
    for _ in range(13):
        a=result[-1]
        result.append([[sum(x*y for x,y in zip(row,col)) for col in zip(*e)] for row in a])
    return result


def candidates(e,ep,fp):
    targets=[tuple(4*fp[h][j][j]+fp[h+1][j][j] for h in range(4)) for j in range(len(fp[0]))]
    valid={key:[] for key in targets}
    for w in range(6):
        for support in combinations(range(len(e)),w):
            if any(e[i][j]<0 for i,j in combinations(support,2)):continue
            key=tuple(sum(matrix[i][j] for i in support for j in support) for matrix in ep[:4])
            if key in valid:valid[key].append(sum(1<<i for i in support))
    return [valid[t] for t in targets]


def name(e):
    nbr=[{j for j,x in enumerate(r) if x} for r in e]
    if sorted(map(len,nbr))==[2]*6+[6]*2:
        centers={i for i,v in enumerate(nbr) if len(v)==6}
        leaves=set(range(8))-centers
        assert all(nbr[i]==leaves for i in centers) and all(nbr[j]==centers for j in leaves)
        assert set(x for row in e for x in row)=={-1,0,1}
        return 'K2,6'
    if len(e)==12 and all(len(v)==2 for v in nbr):
        component={0}
        while True:
            expanded=component.union(*(nbr[v] for v in component))
            if expanded==component:break
            component=expanded
        assert len(component)==6
        remaining=set(range(12))-component
        other={min(remaining)}
        for _ in range(5):other.update(set.union(*(nbr[v] for v in list(other))))
        assert other==remaining and all(sorted(x for x in row if x)==[-1,1] for row in e)
        return 'C6+C6'
    if len(e)==14 and all(sorted(x for x in row if x)==[-1,1] for row in e):
        reached={0}
        for _ in range(13):
            reached.update(set.union(*(nbr[i] for i in list(reached))))
        if len(reached)==14:return 'C14'
    if sorted(map(len,nbr))==[2]*6+[4]*4:return 'ten-vertex pattern'
    return 'unclassified'


def test(catalog):
    eligible={}
    for idx,e in enumerate(catalog):
        v=det([[x+4*(i==j) for j,x in enumerate(row)] for i,row in enumerate(e)])
        if v>=0 and isqrt(v)**2==v:
            ep=powers(e)
            sig=tuple(sum(a[i][i] for i in range(len(e))) for a in ep)
            eligible[idx]=(e,ep,sig)
    possible={}
    matched=0
    for i,(e,ep,sig) in eligible.items():
        for j,(f,fp,tau) in eligible.items():
            if sig!=tau:continue
            matched+=1
            cols=candidates(e,ep,fp)
            rows=candidates(f,fp,ep)
            if all(cols) and all(rows):
                possible[f'{i},{j}']={'types':[name(e),name(f)],'col_options':list(map(len,cols)),
                                       'row_options':list(map(len,rows))}
                if name(f)=='ten-vertex pattern':
                    central=[t for t,row in enumerate(f) if sum(bool(x) for x in row)==4]
                    for a,b,c in combinations(central,3):
                        if not any((u&v).bit_count()<=1+f[a][b] and (u&w).bit_count()<=1+f[a][c]
                                   and (v&w).bit_count()<=1+f[b][c]
                                   for u in cols[a] for v in cols[b] for w in cols[c]):
                            possible[f'{i},{j}']['incompatible_columns']=[a,b,c]
                            break
    return dict(patterns=len(catalog),square_determinants=len(eligible),cospectral_pairs=matched,survivors=possible)


if __name__=='__main__':
    from low_quadrangle_patterns import verify_patterns
    counts=verify_patterns()
    families=json.loads((RESULTS/'order21-low-gram-patterns-stage97.json').read_text())
    output={m:test(records) for m,records in families.items()}
    print(output)
    result=dict(signed_case_counts=counts,energies=output,AI_assisted=True)
    (RESULTS/'order21-low-gram-audit-stage97.json').write_text(json.dumps(result,indent=2)+'\n')
