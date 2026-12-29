"""Signed Gram patterns for 1..7 quadrangles with baseline pair intersection one."""
from itertools import combinations
from pathlib import Path
import json
import struct
import sys

ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results'


def positive_levels():
    data=json.loads((RESULTS/'positive-graphs-through-7.json').read_text())
    levels=data['levels']
    assert levels[0]==[[]]
    for m in range(1,8):
        witnesses=iter(data['transitions'][m-1])
        reached=set()
        for graph in levels[m-1]:
            n=len(graph)
            choices=[(i,j,n) for i in range(n) for j in range(i) if not graph[i][j]]
            choices += [(i,n,n+1) for i in range(n)]+[(n,n+1,n+2)]
            for i,j,s in choices:
                w=next(witnesses)
                b=[[(graph[x][y] if x<n and y<n else 0) for y in range(s)] for x in range(s)]
                b[i][j]=b[j][i]=1
                p=w['permutation']
                assert sorted(p)==list(range(s))
                assert [[b[x][y] for y in p] for x in p]==levels[m][w['target']]
                reached.add(w['target'])
        assert next(witnesses,None) is None and reached==set(range(len(levels[m])))
    return levels


def signed(levels,m):
    for doubled in range(m//3+1):
        for positive in levels[m-2*doubled]:
            n=len(positive)
            pairs=[(i,j) for i in range(n) for j in range(i) if positive[i][j]]
            for double_edges in combinations(pairs,doubled):
                e=[row[:] for row in positive]
                for i,j in double_edges:e[i][j]=e[j][i]=2
                degree=[sum(row) for row in e]
                def fill(i):
                    if i<0:
                        yield [row[:] for row in e]
                        return
                    candidates=[j for j in range(i) if degree[j] and not e[i][j]]
                    for chosen in combinations(candidates,degree[i]):
                        for j in chosen:
                            degree[j]-=1
                            e[i][j]=e[j][i]=-1
                        yield from fill(i-1)
                        for j in chosen:
                            degree[j]+=1
                            e[i][j]=e[j][i]=0
                yield from fill(n-1)


def produce():
    sys.path.insert(0,str(ROOT/'vendor'))
    import igraph as ig
    levels=positive_levels()
    records={}
    maps=bytearray()
    for m in range(1,8):
        indices={}
        records[m]=[]
        for e in signed(levels,m):
            n=len(e)
            edges=[]
            colors=[0]*n
            for i,j in combinations(range(n),2):
                if e[i][j]:
                    h=len(colors)
                    colors.append({-1:1,1:2,2:3}[e[i][j]])
                    edges.extend([(i,h),(j,h)])
            order=[v for v in ig.Graph(n=len(colors),edges=edges).canonical_permutation(color=colors) if v<n]
            matrix=[[e[i][j] for j in order] for i in order]
            key=bytes(v+1 for row in matrix for v in row)
            idx=indices.get(key)
            if idx is None:
                idx=len(indices)
                indices[key]=idx
                records[m].append(matrix)
            maps.extend(struct.pack('<H',idx)+bytes(order))
    (RESULTS/'order21-low-gram-patterns-stage97.json').write_text(json.dumps(records,separators=(',',':')))
    (RESULTS/'order21-low-gram-maps-stage97.bin').write_bytes(maps)
    print({m:len(v) for m,v in records.items()})


def verify_patterns():
    levels=positive_levels()
    data=json.loads((RESULTS/'order21-low-gram-patterns-stage97.json').read_text())
    maps=(RESULTS/'order21-low-gram-maps-stage97.bin').read_bytes()
    offset=0
    counts={}
    for m in range(1,8):
        reached=set()
        counts[m]=0
        for e in signed(levels,m):
            idx=struct.unpack_from('<H',maps,offset)[0]
            n=len(e)
            p=maps[offset+2:offset+2+n]
            offset+=2+n
            assert sorted(p)==list(range(n))
            assert [[e[i][j] for j in p] for i in p]==data[str(m)][idx]
            assert not any(map(sum,e)) and sum(x*x for row in e for x in row)==4*m
            reached.add(idx)
            counts[m]+=1
        assert reached==set(range(len(data[str(m)])))
    assert len(maps)==offset
    return counts


if __name__=='__main__':
    produce()
    print(verify_patterns())
