"""Independent determinant evaluations and direct quadratic-form checks."""
from collections import defaultdict
from itertools import combinations
from math import isqrt
from eight_cycle_patterns import catalog,RESULTS
from order21_six_cycles import det
import json


def powers(e):
    out=[e]
    for _ in range(4):
        out.append([[sum(x*y for x,y in zip(a,b)) for b in zip(*e)] for a in out[-1]])
    return out


def quadratic_forms(e,ep):
    found={}
    for k in range(len(e)+1):
        for sub in combinations(range(len(e)),k):
            if any(e[i][j]<0 for i,j in combinations(sub,2)):continue
            key=tuple(sum(p[i][j] for i in sub for j in sub) for p in ep[:4])
            found.setdefault(key,k)
    return found


def run():
    matrices=catalog()
    reference=json.loads((RESULTS/'eight-moment-pairs-stage99.json').read_text())
    groups=defaultdict(list)
    for idx,e in enumerate(matrices):
        fingerprint=[]
        for q in range(4,14):
            a=[r[:] for r in e]
            for i in range(len(a)):a[i][i]+=q
            fingerprint.append(det(a)*q**(16-len(e)))
        groups[tuple(fingerprint)].append(idx)
    opts={}
    ps={}
    def passes(q,i,j):
        for v in (i,j):
            if v not in ps:ps[v]=powers(matrices[v])
        if i not in opts:opts[i]=quadratic_forms(matrices[i],ps[i])
        return all(opts[i].get(tuple(q*a[t][t]+b[t][t] for a,b in zip(ps[j],ps[j][1:])),99)<=q+1
                   for t in range(len(matrices[j])))
    report={}
    for q in range(4,14):
        good=[]
        for key,entries in groups.items():
            v=key[q-4]
            if v<0 or isqrt(v)**2!=v:continue
            good.extend((i,j) for i in entries for j in entries if passes(q,i,j) and passes(q,j,i))
        assert sorted(good)==sorted(tuple(v) for v in reference[str(q)]['survivors'])
        report[q]=sorted(good)
        print(q,len(good),flush=True)
    (RESULTS/'eight-moments-independent-stage99.json').write_text(json.dumps(report,indent=2))


if __name__=='__main__':run()
