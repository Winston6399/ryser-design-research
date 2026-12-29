"""Bound q a priori, then test integer determinants and exact quadratic forms."""
from collections import defaultdict
from itertools import combinations
from math import isqrt
from pathlib import Path
import json

RESULTS = Path(__file__).resolve().parents[1]/'results'


def powers_and_polynomial(e):
    n=len(e)
    edges=[[(j,v) for j,v in enumerate(row) if v] for row in e]
    powers=[e]
    for h in range(1,max(n,5)):
        old=powers[-1]
        powers.append([[sum(v*old[j][k] for j,v in edge) for k in range(n)] for edge in edges])
    traces=[sum(x[i] for i,x in enumerate(p)) for p in powers]
    coefs=[1]
    for k in range(1,n+1):
        c=-sum(coefs[k-j]*traces[j-1] for j in range(1,k+1))
        assert c%k==0
        coefs.append(c//k)
    while coefs[-1]==0:
        coefs.pop()
    return powers[:5],tuple(coefs)


def hits(q,ep,fp):
    n=len(ep[0])
    targets={tuple(q*a[j][j]+b[j][j] for a,b in zip(fp,fp[1:])) for j in range(len(fp[0]))}
    for k in range(min(q+1,n)+1):
        for sub in combinations(range(n),k):
            if any(ep[0][i][j]<0 for i,j in combinations(sub,2)):
                continue
            key=tuple(sum(p[i][j] for i in sub for j in sub) for p in ep[:4])
            targets.discard(key)
            if not targets:return True
    return False


def audit(families):
    report={}
    for m,data in families.items():
        m=int(m)
        bound=2*m*m+isqrt(4*m)
        groups=defaultdict(list)
        matrices=[]
        # -E has the same trace-power representation with alternating signs.
        for i,e in enumerate(data):
            powers,poly=powers_and_polynomial(e)
            groups[poly].append(i)
            matrices.append(powers)
        trials=0
        for poly,indices in groups.items():
            r=len(poly)-1
            for q in range(5,bound+1):
                # q^(r mod 2) times the nonzero spectral determinant.
                value=sum((-1)**k*c*q**(r-k) for k,c in enumerate(poly))*q**(r%2)
                if value<0 or isqrt(value)**2!=value:continue
                for i in indices:
                    ep=matrices[i]
                    capacity=sum(sum(max(0,v) for v in row)**2 for row in ep[0])
                    for j in indices:
                        fp=matrices[j]
                        if any(q*fp[1][t][t]+fp[2][t][t]>capacity for t in range(len(fp[0]))):
                            continue
                        trials+=1
                        assert not (hits(q,ep,fp) and hits(q,fp,ep)),(m,q,i,j)
        report[m]={'order_upper_bound':bound,'patterns':len(data),'moment_tests':trials,'survivors':0}
        print(m,report[m],flush=True)
    return report


if __name__=='__main__':
    families=json.loads((RESULTS/'order21-low-gram-patterns-stage97.json').read_text())
    report=audit(families)
    (RESULTS/'all-orders-small-cycles-independent-stage98.json').write_text(json.dumps(report,indent=2))
