"""Independent degree-table enumeration of every coefficient through eleven."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
import json


def integer_partitions(n,largest):
    if n==0:
        yield ()
    for part in range(min(n,largest),0,-1):
        for tail in integer_partitions(n-part,part):
            yield (part,)+tail


@cache
def column_options(remaining):
    return [(c,sum(c),prod(factorial(i) for i in c),tuple(a-b for a,b in zip(remaining,c)))
            for c in product(*(range(v+1) for v in remaining)) if any(c)]


@cache
def core_from_columns(columns,row_count):
    """Return the pruned graph and the number of leaves, or None if disconnected."""
    vertices=list(range(row_count+len(columns)))
    neighbors={u:set() for u in vertices}
    for j,mask in enumerate(columns,start=row_count):
        for i in range(row_count):
            if mask & (1<<i):
                neighbors[j].add(i)
                neighbors[i].add(j)
    seen={0}
    fringe=[0]
    while fringe:
        for u in neighbors[fringe.pop()]-seen:
            seen.add(u)
            fringe.append(u)
    if len(seen)!=len(vertices):
        return None
    pending=[u for u in vertices if len(neighbors[u])==1]
    while pending:
        u=pending.pop()
        if u not in neighbors or len(neighbors[u])!=1:
            continue
        v=next(iter(neighbors.pop(u)))
        neighbors[v].remove(u)
        if len(neighbors[v])==1:
            pending.append(v)
    leaves=len(vertices)-len(neighbors)
    if len(neighbors)==1:
        return ((),leaves)
    left=sorted(u for u in neighbors if u<row_count)
    right=sorted(u for u in neighbors if u>=row_count)
    # A separate isomorphism key: sorted row masks minimized over column permutations.
    return min(tuple(sorted(sum((v in neighbors[u])<<i for i,v in enumerate(perm))
                            for u in left)) for perm in permutations(right)),leaves


def swap(columns,r):
    return tuple(sorted(sum(((m>>i)&1)<<j for j,m in enumerate(columns)) for i in range(r)))


def raw_catalog(order):
    counts=Counter()
    for rows in integer_partitions(order,order):
        r=len(rows)
        if 2*r>order+1:
            continue
        row_factor=prod(factorial(i-1) for i in rows)
        row_divisor=prod(factorial(i) for i in Counter(rows).values())

        def fill(rem,last,run,columns,numer,denom,remaining):
            c=len(columns)
            if not remaining:
                if c<r or r+c>order+1:
                    return
                cols=tuple(sorted(columns))
                key=core_from_columns(cols,r)
                if key is None:
                    return
                value,extra=divmod(factorial(order)*numer,denom)
                assert extra==0
                if (r+c)%2:
                    value=-value
                counts[key]+=value
                if c>r:
                    counts[core_from_columns(swap(cols,r),c)]+=value
                return
            if c+r>=order+1 or c+remaining<r:
                return
            for vector,size,cell_factor,nxt in column_options(rem):
                if vector<last:
                    continue
                copies=run+1 if vector==last else 1
                bitmask=sum((x>0)<<i for i,x in enumerate(vector))
                fill(nxt,vector,copies,columns+(bitmask,),
                     numer*factorial(size-1),denom*cell_factor*copies,remaining-size)

        fill(rows,(),0,(),row_factor,row_divisor,order)
    return {key:Fraction(w,factorial(order)) for key,w in counts.items() if w}


def main():
    p=Path(__file__).resolve().parents[1]/"results/dense-gap-supports-stage102.json"
    target=json.loads(p.read_text(encoding="utf8"))
    summary=[]
    for j in range(1,12):
        expected={}
        for rows,leaves,w in target[j]:
            if rows:
                key,zero=core_from_columns(swap(rows,max(rows).bit_length()),len(rows))
                assert zero==0
            else:
                key=()
            assert (key,leaves) not in expected
            expected[key,leaves]=Fraction(w)
        assert expected==raw_catalog(j), j
        summary.append(len(expected))
    print(json.dumps(dict(method="integer margin vectors and unlabelled columns",
                          exact_terms_by_degree=summary,all_equal=True),indent=2))


if __name__=="__main__":
    main()
