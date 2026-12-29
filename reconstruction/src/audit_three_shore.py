"""Check labelled coverage, witnesses, and the lower Pareto boundary."""
from functools import cache
from itertools import combinations
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]
def report(name):
    return json.loads((ROOT/'results'/name).read_text())

def labelled(d):
    targets=[4-v for v in d]+[4]*(10-len(d))
    @cache
    def fill(i,cap):
        if i==10:return int(not any(cap))
        result=0
        for cols in combinations(range(9),targets[i]):
            nxt=list(cap)
            for j in cols:nxt[j]-=1
            if min(nxt)>=0 and max(nxt)<=9-i:
                result+=fill(i+1,tuple(sorted(nxt)))
        return result
    return fill(0,(4,)*9)

def permanent(rows):
    n=len(rows)
    ways=[1]+[0]*((1<<n)-1)
    for m in range((1<<n)-1):
        bits=rows[m.bit_count()]&~m
        while bits:
            bit=bits&-bits
            ways[m|bit]+=ways[m]
            bits-=bit
    return ways[-1]

def check_witness(Y,d):
    assert len(Y)==10 and [4-m.bit_count() for m in Y]==list(d)+[0]*(10-len(d))
    assert all(0<=m<512 for m in Y) and all(sum(m>>j&1 for m in Y)==4 for j in range(9))
    port=0
    rows=list(Y)
    for i,v in enumerate(d):
        rows[i]|=((1<<v)-1)<<(9+port)
        port+=v
    rows.extend([7680]*3)
    assert all(m.bit_count()==4 for m in rows)
    assert all(sum(m>>j&1 for m in rows)==4 for j in range(13))
    return permanent(rows),permanent([8191^m for m in rows])

def main():
    domains={}
    for p in ('211','1111'):
        d=list(map(int,p))
        r=report(f'three-shore-{p}-stage93.json')
        v=report(f'three-shore-positive-{p}-stage93.json')
        keys=['profile','minimum','marked_minimizers','coverage','witness']
        assert all(r[k]==v[k] for k in keys)
        assert labelled(d)==r['coverage']['mass']
        sparse,dense=check_witness(r['witness'],d)
        assert dense==r['minimum']
        domains[p]=dict(min9=dense,per4_at_witness=sparse,marked=r['marked_minimizers'],
                        orbits=r['coverage']['count'],mass=r['coverage']['mass'])
    joint=report('three-shore-joint-stage93.json')
    assert joint['coverage']==report('three-shore-1111-stage93.json')['coverage']
    assert sum(x['count'] for x in joint['bins'].values())==joint['lowCases']
    best=None
    frontier=[]
    for p,x in sorted((int(k),v) for k,v in joint['bins'].items()):
        assert check_witness(x['witness'],[1]*4)==(6*p,x['min9'])
        if best is None or x['min9']<best:
            best=x['min9']
            frontier.append((6*p,best))
    assert frontier==[(x['per4'],x['per9']) for x in joint['pareto']]
    assert frontier[0][0]==4584 and best==domains['1111']['min9']
    assert frontier[-1][0]<=6*joint['verifiedThreshold']
    equality=[check_witness(y,[1]*4) for y in joint['minimumWitnesses']]
    assert len(equality)==domains['1111']['marked']==len(set(equality))
    assert all(q==best for _,q in equality)
    assert all(r['marked_classes']==1 for r in joint['pareto'])
    # All other tight-cut classes are strictly dominated by the last frontier point.
    old=report('order13-tight-cut-audit-stage92.json')['splits']
    cut=report('order13-two-cut-audit-stage91.json')
    disc=report('order13-disconnected-stage90.json')['splits']['4+9']
    bounds=[(v['min4'],v['min9']) for v in old.values()]
    bounds.extend([(cut['min4'],cut['min9']),(disc['per4_min'],disc['per9_min']),
                   (6*824,domains['211']['min9'])])
    assert all(x>frontier[-1][0] and y>best for x,y in bounds)
    result=dict(passed=True,profiles=domains,frontier=frontier,global_tight_cut_min9=best,
                design_complement=64803969,other_domains_bounds=bounds,
                dense_minimizers_sparse_values=sorted(p for p,_ in equality),
                low_range_descriptions=joint['lowCases'],
                same_matrix_attains_both=(len(frontier)==1),AI_assisted=True)
    (ROOT/'results/three-shore-audit-stage93.json').write_text(json.dumps(result,indent=2))
    print(result)
if __name__=='__main__':
    main()
