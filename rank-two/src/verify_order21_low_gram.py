"""Independent subset determinant, vector moment and order-four plane checks."""
from itertools import combinations,permutations,product
from math import isqrt
from collections import defaultdict
from pathlib import Path
import json

BASE=Path(__file__).resolve().parents[1]/'results'


def determinant(e):
    n=len(e)
    dp=[1]+[0]*((1<<n)-1)
    for s in range(1,1<<n):
        i=s.bit_count()-1
        for j in range(n):
            if s>>j&1:
                sign=(-1)**((s>>(j+1)).bit_count())
                dp[s]+=sign*(e[i][j]+4*int(i==j))*dp[s^(1<<j)]
    return dp[-1]


def moments(e,v,h):
    vec=v[:]
    result=[]
    for _ in range(h):
        vec=[sum(x*y for x,y in zip(row,vec)) for row in e]
        result.append(sum(x*y for x,y in zip(v,vec)))
    return result


def summaries(e):
    n=len(e)
    powers=[moments(e,[int(i==j) for i in range(n)],14) for j in range(n)]
    traces=tuple(map(sum,zip(*powers)))
    diagonal={tuple(4*v[h]+v[h+1] for h in range(4)) for v in powers}
    allowed=set()
    for mask in range(1<<n):
        if mask.bit_count()>5:continue
        if any(e[i][j]==-1 and mask>>i&mask>>j&1 for i,j in combinations(range(n),2)):continue
        allowed.add(tuple(moments(e,[mask>>i&1 for i in range(n)],4)))
    return traces,diagonal,allowed


def classify_planes():
    ls=[]
    def extend(rows):
        if len(rows)==4:
            ls.append(tuple(rows))
            return
        for row in permutations(range(4)):
            if all(len(set(col))==len(rows)+1 for col in zip(*rows,row)):
                extend(rows+[row])
    extend([tuple(range(4))])
    def orth(a,b):
        return len({(x,y) for r,s in zip(a,b) for x,y in zip(r,s)})==16
    triples=[(i,j,k) for i,a in enumerate(ls) if [r[0] for r in a]==list(range(4))
             for (j,b),(k,c) in combinations(enumerate(ls),2) if orth(a,b) and orth(b,c) and orth(c,a)]
    assert len(ls)==24 and len(triples)==1
    return dict(normalized_squares=len(ls),complete_normalized_triples=triples)


if __name__=='__main__':
    families=json.loads((BASE/'order21-low-gram-patterns-stage97.json').read_text())
    reference=json.loads((BASE/'order21-low-gram-audit-stage97.json').read_text())
    verified={}
    for m,patterns in families.items():
        good={}
        for idx,e in enumerate(patterns):
            d=determinant(e)
            if d>=0 and isqrt(d)**2==d:good[idx]=summaries(e)
        passes=[f'{i},{j}' for i,(t,e,a) in good.items() for j,(s,f,b) in good.items()
                if t==s and e<=b and f<=a]
        v=reference['energies'][m]
        assert len(good)==v['square_determinants'] and set(passes)==v['survivors'].keys()
        verified[m]=passes
    actual=reference['energies']['6']['survivors']
    assert sorted(v['types'] for v in actual.values())==[['C6+C6']*2,['K2,6']*2]
    assert not any(verified[str(i)] for i in range(1,6))
    seventh=reference['energies']['7']['survivors']
    assert sorted(v['types'] for v in seventh.values())==[['C14']*2,['ten-vertex pattern']*2]
    for pair,record in seventh.items():
        i,j=map(int,pair.split(','))
        e,f=families['7'][i],families['7'][j]
        if len(f)==14:
            for matrix in (e,f):
                assert all(sorted(x for x in row if x)==[-1,1] for row in matrix)
                reached={0}
                for _ in range(14):
                    reached|={k for v in reached for k,x in enumerate(matrix[v]) if x}
                assert len(reached)==14
            continue
        central=[t for t,row in enumerate(f) if sum(x!=0 for x in row)==4]
        assert len(central)==4
        options=[]
        for t in central:
            d=moments(f,[int(t==v) for v in range(len(f))],5)
            target=[4*x+y for x,y in zip(d,d[1:])]
            allowed=[]
            for k in range(6):
                for sub in combinations(range(len(e)),k):
                    if all(e[a][b]>=0 for a,b in combinations(sub,2)) and moments(e,[int(v in sub) for v in range(len(e))],4)==target:
                        allowed.append(set(sub))
            options.append(allowed)
        assert all(options) and not any(all(len(a&b)<=1+f[t][v] for (t,a),(v,b) in combinations(zip(central,assignment),2)) for assignment in product(*options))
        assert 'incompatible_columns' in record
    report=dict(independent_pattern_survivors=verified,plane_uniqueness=classify_planes(),AI_assisted=True)
    (BASE/'order21-low-gram-independent-stage97.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
