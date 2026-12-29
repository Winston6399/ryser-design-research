"""Exterior-column covers and the order-five equality witness."""
from itertools import combinations
from eight_cycle_patterns import catalog,RESULTS
import json


def cover(e,k):
    todo=[]
    for size in range(1,k+1):
        for chosen in combinations(range(len(e)),size):
            if all(sum(row[i] for i in chosen)==0 for row in e) and all(e[i][j]>=0 for i,j in combinations(chosen,2)):
                todo.append(set(chosen))
    available=[(i,j) for i,j in combinations(range(len(e)),2) if e[i][j]==0]
    pairs=[]
    while todo:
        p=max(available,key=lambda pair:sum(set(pair)<=s for s in todo))
        remain=[s for s in todo if not set(p)<=s]
        assert len(remain)<len(todo)
        todo=remain
        pairs.append(p)
    return pairs


def count_cycles(rows):
    return sum(v*(v-1)//2 for a,b in combinations(rows,2) for v in [(a&b).bit_count()])


def switch_count(rows):
    n=len(rows)
    for i,j in combinations(range(n),2):
        for x in range(n):
            if not (rows[i]&~rows[j])>>x&1:continue
            for y in range(n):
                if (rows[j]&~rows[i])>>y&1:
                    b=rows[:]
                    toggle=(1<<x)|(1<<y)
                    b[i]^=toggle
                    b[j]^=toggle
                    yield b


if __name__=='__main__':
    matrices=catalog()
    report=json.loads((RESULTS/'eight-moment-pairs-stage99.json').read_text())
    audit={}
    for i,j in report['5']['survivors']:
        assert i==j
        if i==22769:continue
        pairs=cover(matrices[i],6)
        v=31-len(matrices[i])
        upper=5*v//(36-v)
        lower=v-len(pairs)
        assert lower>upper
        audit[i]=dict(cover=pairs,exterior_rows=v,minimum_external_only=lower,maximum_external_only=upper)
    e=matrices[22769]
    a,b=[r for r,row in enumerate(e) if sum(x!=0 for x in row)==8]
    assert len(e)==10 and e[a][b]==0 and e[a].count(1)==4 and e[a].count(-1)==4
    assert all(e[a][t]==-e[b][t] for t in range(10))
    assert all(e[i][j]==0 for i in range(10) for j in range(10) if not {i,j}&{a,b})
    plane=[sum(1<<((d+i)%31) for d in (0,1,3,8,12,18)) for i in range(31)]
    assert count_cycles(plane)==0 and all(r.bit_count()==6 for r in plane)
    witness=next(switch_count(plane))
    assert count_cycles(witness)==8
    # Only the two switched rows can change their pair intersections.
    repairs=[]
    for b in switch_count(witness):
        changes=[i for i in range(31) if b[i]!=witness[i]]
        if any((b[i]&b[j]).bit_count()!=1 for i in changes for j in range(31) if j!=i):continue
        if count_cycles(b)==0:repairs.append(b)
    assert repairs==[plane]
    cuts=sum(1 for _ in switch_count(plane))
    assert cuts==11625 and not any(report[str(q)]['survivors'] for q in range(6,14))
    result=dict(excluded=audit,remaining_pair=[22769,22769],plane=plane,witness=witness,
                repairs_of_witness=len(repairs),plane_switches=cuts)
    (RESULTS/'eight-exterior-stage99.json').write_text(json.dumps(result,indent=2))
    print({i:(v['minimum_external_only'],v['maximum_external_only']) for i,v in audit.items()})
