"""Enumerate the second interchange neighbourhood of the order-four plane."""
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from verify_plane_biclique_orbits import canonical

RESULTS=Path(__file__).resolve().parents[1]/'results'


def switches(rows):
    for i,j in combinations(range(len(rows)),2):
        left=rows[i]&~rows[j]
        while left:
            x=left&-left
            left-=x
            right=rows[j]&~rows[i]
            while right:
                y=right&-right
                right-=y
                nxt=list(rows)
                nxt[i]^=x|y
                nxt[j]^=x|y
                yield [i,j,x.bit_length()-1,y.bit_length()-1],tuple(nxt)


if __name__=='__main__':
    root=tuple(json.loads((RESULTS/'nearest-plane-orbits-stage96.json').read_text())['planes']['4']['design_rows'])
    first_move,first=next(switches(root))
    base_code,base_order=canonical(root,True)
    first_code,first_order=canonical(first,True)
    assert base_code!=first_code
    entries=[{'depth':0,'path':[],'rows':root,'order':base_order},
             {'depth':1,'path':[first_move],'rows':first,'order':first_order}]
    indices={base_code:0,first_code:1}
    totals=Counter()
    witnesses=bytearray()
    for move,nxt in switches(first):
        code,order=canonical(nxt,True)
        if code not in indices:
            indices[code]=len(entries)
            entries.append(dict(depth=2,path=[first_move,move],rows=nxt,order=order))
        index=indices[code]
        entry=entries[index]
        entry['from_first']=entry.get('from_first',0)+1
        totals[entry['depth']]+=1
        witnesses.extend([*move,index,*order])
    result=dict(root_neighbours=sum(1 for _ in switches(root)),from_first_depth_counts=dict(totals),
                classes=entries,AI_assisted=True)
    (RESULTS/'order21-radius-two-stage96.json').write_text(json.dumps(result,indent=2)+'\n')
    (RESULTS/'order21-radius-isomorphisms-stage96.bin').write_bytes(witnesses)
    print(len(entries),totals)
