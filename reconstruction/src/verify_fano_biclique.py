"""Reverse breadth-first certificate for the order-two distance.

Start at the unique cubic seven-by-seven K3,3-containing matrix type.
Sort rows after every move. Column labels remain fixed.
"""
from itertools import combinations
import json
from pathlib import Path

RESULTS=Path(__file__).resolve().parents[1]/'results'


def neighbours(rows):
    for i,j in combinations(range(7),2):
        a,b=rows[i],rows[j]
        left=a&~b
        while left:
            x=left&-left
            left-=x
            right=b&~a
            while right:
                y=right&-right
                right-=y
                nxt=list(rows)
                nxt[i]=a^(x|y)
                nxt[j]=b^(x|y)
                yield tuple(sorted(nxt))


if __name__=='__main__':
    root=tuple(sorted([7]*3+[120^(1<<i) for i in range(3,7)]))
    frontier={root}
    seen={root}
    sizes=[]
    for depth in range(5):
        sizes.append(len(frontier))
        assert not any(all((a&b).bit_count()<=1 for a,b in combinations(m,2)) for m in frontier)
        if depth<4:
            nxt={t for m in frontier for t in neighbours(m)}-seen
            seen.update(nxt)
            frontier=nxt
    data=json.loads((RESULTS/'nearest-biclique-stage95.json').read_text())['q2']
    m=list(data['root'])
    assert all(x.bit_count()==3 for x in m)
    assert all((a&b).bit_count()==1 for a,b in combinations(m,2))
    for i,j,x,y in data['path']:
        bits=(1<<x)|(1<<y)
        assert i!=j and x!=y and m[i]&bits==1<<x and m[j]&bits==1<<y
        m[i]^=bits
        m[j]^=bits
    assert m==data['witness_rows'] and len(data['path'])==5
    assert any((a&b&c).bit_count()==3 for a,b,c in combinations(m,3))
    report=dict(reverse_ball_layers_up_to_row_permutations=sizes,
                plane_in_reverse_ball_through_four=False,verified_path_length=5,AI_assisted=True)
    (RESULTS/'fano-biclique-audit-stage95.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
