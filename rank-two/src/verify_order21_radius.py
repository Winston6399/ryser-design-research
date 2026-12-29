"""Verify radius-two coverage certificates and separate tied classes without BLISS."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import json

RESULTS=Path(__file__).resolve().parents[1]/'results'


def switched(rows,move):
    i,j,x,y=move
    bits=(1<<x)|(1<<y)
    assert i<j and x!=y and rows[i]&bits==1<<x and rows[j]&bits==1<<y
    b=list(rows)
    b[i]^=bits;b[j]^=bits
    return b


def neighbourhood(row):
    return [(i,j,x,y) for i,j in combinations(range(21),2)
            for x in range(21) if (row[i]&~row[j])>>x&1
            for y in range(21) if (row[j]&~row[i])>>y&1]


def tagged_edges(rows,order):
    assert sorted(order)==list(range(42))
    assert all(v<21 for v in order[:21]) or all(v>=21 for v in order[:21])
    rename={v:i for i,v in enumerate(order)}
    return {tuple(sorted((rename[i],rename[21+j]))) for i,r in enumerate(rows) for j in range(21) if r>>j&1}


def adjacent(rows):
    return [[21+j for j in range(21) if row>>j&1] for row in rows]+[
        [i for i,row in enumerate(rows) if row>>j&1] for j in range(21)]


def equivalent(a,b):
    # Simultaneous equitable refinement, followed by exact individualization.
    adj=(adjacent(a),adjacent(b))
    def search(c,d):
        while True:
            tags={}
            nc,nd=([tags.setdefault((cs[i],tuple(sorted(cs[j] for j in nbr))),len(tags))
                    for i,nbr in enumerate(graph)] for cs,graph in zip((c,d),adj))
            freq=Counter(nc)
            if freq!=Counter(nd):
                return False
            prev=len(set(c))
            c,d=nc,nd
            if len(freq)==prev:
                break
        if max(freq.values())==1:
            mapping={i:d.index(col) for i,col in enumerate(c)}
            return all({mapping[j] for j in adj[0][i]}==set(adj[1][mapping[i]]) for i in range(42))
        col=min((n,k) for k,n in freq.items() if n>1)[1]
        i=c.index(col)
        for j in range(42):
            if d[j]==col:
                nc,nd=c[:],d[:]
                nc[i]=nd[j]=max(freq)+1
                if search(nc,nd):
                    return True
        return False
    colors=[0]*21+[1]*21
    return search(colors,colors) or search(colors,colors[::-1])


if __name__=='__main__':
    get=lambda name:json.loads((RESULTS/name).read_text())
    census=get('order21-radius-two-stage96.json')
    values=get('order21-radius-values-stage96.json')
    reps=census['classes']
    root=reps[0]['rows']
    assert root==get('nearest-plane-orbits-stage96.json')['planes']['4']['design_rows']
    first=reps[1]['rows']
    assert len(neighbourhood(root))==census['root_neighbours']==3360
    target=[]
    for r in reps:
        current=root
        for move in r['path']:
            current=switched(current,move)
        assert current==r['rows'] and len(r['path'])==r['depth']
        target.append(tagged_edges(current,r['order']))
    required=set(neighbourhood(first))
    cert=(RESULTS/'order21-radius-isomorphisms-stage96.bin').read_bytes()
    size=47
    assert len(cert)==size*len(required)
    hits=Counter()
    for k in range(0,len(cert),size):
        move=tuple(cert[k:k+4])
        required.remove(move)
        idx=cert[k+4]
        assert tagged_edges(switched(first,move),cert[k+5:k+size])==target[idx]
        hits[idx]+=1
    assert not required and all(hits[i]==v['from_first'] for i,v in enumerate(reps))
    groups=defaultdict(list)
    for i,rec in enumerate(values['records']):
        assert i==rec['index'] and rec['depth']==reps[i]['depth']
        groups[rec['sparse'],rec['dense']].append(i)
    assert len(values['records'])==len(reps)
    pairs=0
    for group in groups.values():
        for i,j in combinations(group,2):
            assert not equivalent(reps[i]['rows'],reps[j]['rows'])
            pairs+=1
    report=dict(checked_transitions=len(cert)//size,classes=len(reps),distinct_permanent_pairs=len(groups),
                tied_pairs_proved_nonisomorphic=pairs,all_witnesses_replayed=True,AI_assisted=True)
    (RESULTS/'order21-radius-audit-stage96.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
