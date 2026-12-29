"""Support 14..16: split each balanced vertex into alternating degree-two clones."""
from itertools import combinations
from pathlib import Path
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results'


def partitions(n,least=2):
    if not n:
        yield ()
    for k in range(least,n+1):
        for tail in partitions(n-k,k):
            yield (k,)+tail


def initial():
    for parts in partitions(8):
        a=[[0]*16 for _ in range(16)]
        i=0
        for k in parts:
            for j in range(2*k):
                r,s=i+j,i+(j+1)%(2*k)
                a[r][s]=a[s][r]=(-1)**j
            i+=2*k
        yield a


def children(a):
    n=len(a)
    for i,j in combinations(range(n),2):
        if a[i][j] or any(x and y for x,y in zip(a[i],a[j])):
            continue
        b=[row[:] for row in a]
        for k in range(n):
            b[i][k]=b[k][i]=a[i][k]+a[j][k]
        yield [[b[r][s] for s in range(n) if s!=j] for r in range(n) if r!=j]


def produce():
    sys.path.insert(0,str(ROOT/'vendor'))
    import igraph
    levels=[list(initial())]
    transitions=[]
    for _ in range(2):
        reps=[]
        index={}
        maps=[]
        for a in levels[-1]:
            for b in children(a):
                n=len(b)
                labels=[0]*n
                edges=[]
                for i,j in combinations(range(n),2):
                    if b[i][j]:
                        v=len(labels)
                        labels.append(1 if b[i][j]==1 else 2)
                        edges.extend([(i,v),(j,v)])
                perm=igraph.Graph(n=len(labels),edges=edges).canonical_permutation(color=labels)
                p=[x for x in perm if x<n]
                c=[[b[i][j] for j in p] for i in p]
                key=bytes(x+1 for row in c for x in row)
                if key not in index:
                    index[key]=len(reps)
                    reps.append(c)
                maps.append([index[key],p])
        levels.append(reps)
        transitions.append(maps)
    dest=RESULTS/'eight-large-support-stage99.json'
    dest.write_text(json.dumps(dict(levels=levels,maps=transitions),separators=(',',':')))


def verify():
    d=json.loads((RESULTS/'eight-large-support-stage99.json').read_text())
    assert d['levels'][0]==list(initial()) and len(d['levels'])==3 and len(d['maps'])==2
    for layer,maps,next_layer in zip(d['levels'],d['maps'],d['levels'][1:]):
        it=iter(maps)
        reached=set()
        for a in layer:
            for b in children(a):
                idx,p=next(it)
                assert sorted(p)==list(range(len(b))) and [[b[i][j] for j in p] for i in p]==next_layer[idx]
                reached.add(idx)
        assert next(it,None) is None and reached==set(range(len(next_layer)))
    return [a for layer in d['levels'] for a in layer]


def catalog():
    old=json.loads((RESULTS/'signed-energy8-certificate.json').read_text())
    return [r['matrix'] for r in old['classes']]+verify()


if __name__=='__main__':
    if '--produce' in sys.argv:produce()
    print('additional patterns:',len(verify()))
