"""Compact explicit isomorphism witnesses for every support of size at most 13."""
import json
import struct
import sys
from itertools import combinations
from eight_cycle_patterns import RESULTS


def small_signed():
    data=json.loads((RESULTS/'positive-graphs-through-8.json').read_text())
    levels=data['levels']
    assert levels[0]==[[]]
    for m in range(1,9):
        it=iter(data['transitions'][m-1])
        reached=set()
        for graph in levels[m-1]:
            n=len(graph)
            choices=[(i,j,n) for i in range(n) for j in range(i) if not graph[i][j]]
            choices+=[(i,n,n+1) for i in range(n)]+[(n,n+1,n+2)]
            for i,j,s in choices:
                w=next(it)
                p=w['permutation']
                assert sorted(p)==list(range(s))
                b=[[graph[r][c] if r<n and c<n else 0 for c in range(s)] for r in range(s)]
                b[i][j]=b[j][i]=1
                assert [[b[r][c] for c in p] for r in p]==levels[m][w['target']]
                reached.add(w['target'])
        assert next(it,None) is None and reached==set(range(len(levels[m])))
    for doubled in range(3):
        for g in levels[8-2*doubled]:
            n=len(g)
            if n>13:continue
            edges=[(i,j) for i in range(n) for j in range(i) if g[i][j]]
            for marked in combinations(edges,doubled):
                e=[r[:] for r in g]
                for i,j in marked:e[i][j]=e[j][i]=2
                left=list(map(sum,e))
                def extend(i):
                    if i==n:
                        yield e
                        return
                    choices=[j for j in range(i+1,n) if left[j] and not e[i][j]]
                    for chosen in combinations(choices,left[i]):
                        for j in chosen:
                            left[j]-=1
                            e[i][j]=e[j][i]=-1
                        yield from extend(i+1)
                        for j in chosen:
                            left[j]+=1
                            e[i][j]=e[j][i]=0
                yield from extend(0)


def audit(compress=False):
    targets=json.loads((RESULTS/'signed-energy8-certificate.json').read_text())['classes']
    compact=RESULTS/'eight-small-maps-stage99.bin'
    if compress:
        source=(RESULTS/'signed-energy8-cases.jsonl').open()
        binary=bytearray()
    else:
        binary=compact.read_bytes()
    pos=total=0
    seen=set()
    for e in small_signed():
        n=len(e)
        if compress:
            item=json.loads(next(source))
            assert bytes(v+1 for row in e for v in row)==bytes.fromhex(item['key'])
            idx,p=item['target'],item['permutation']
            binary.extend(struct.pack('<H',idx)+bytes(p))
        else:
            idx=struct.unpack_from('<H',binary,pos)[0]
            p=binary[pos+2:pos+2+n]
        assert sorted(p)==list(range(n))
        assert [[e[r][c] for c in p] for r in p]==targets[idx]['matrix']
        seen.add(idx)
        pos+=2+n
        total+=1
    assert pos==len(binary) and seen==set(range(len(targets)))
    if compress:
        assert next(source,None) is None
        source.close()
        compact.write_bytes(binary)
    print('small signed cases and covered representatives:',total,len(seen))
    return total,len(seen)


if __name__=='__main__':audit('--compress' in sys.argv)
