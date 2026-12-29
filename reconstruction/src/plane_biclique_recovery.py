"""Recover candidate parent incidence planes from an unlabelled-in-origin endpoint."""
from itertools import combinations, permutations, product


def transpose(rows):
    return tuple(sum(((r>>j)&1)<<i for i,r in enumerate(rows)) for j in range(len(rows)))


def exterior_ports(rows, triangle, sides, q):
    side_mask=sum(1<<j for j in sides)
    exterior=[i for i,r in enumerate(rows) if i not in triangle]
    groups=[[] for _ in range(3)]
    for i in exterior:
        if rows[i]&side_mask:
            continue
        overlaps=[(rows[i]&rows[j]).bit_count() for j in triangle]
        if sum(overlaps)!=1:
            continue
        twos=sum((rows[i]&rows[j]).bit_count()==2 for j in exterior if j!=i)
        if twos==q-1:
            groups[overlaps.index(1)].append(i)
    return groups


def parents(rows,q):
    n=q*q+q+1
    assert len(rows)==n and all(0<=r<1<<n and r.bit_count()==q+1 for r in rows)
    cols=transpose(rows)
    assert all(c.bit_count()==q+1 for c in cols)
    triples=[(rs,rows[rs[0]]&rows[rs[1]]&rows[rs[2]])
             for rs in combinations(range(n),3)
             if (rows[rs[0]]&rows[rs[1]]&rows[rs[2]]).bit_count()>=3]
    if len(triples)!=1 or triples[0][1].bit_count()!=3:
        return set()
    vertices,mask=triples[0]
    sides=[j for j in range(n) if mask>>j&1]
    row_groups=exterior_ports(rows,vertices,sides,q)
    col_groups=exterior_ports(cols,sides,vertices,q)
    result=set()
    for pts,lines,order in product(product(*row_groups),product(*col_groups),permutations(range(3))):
        restored=list(rows)
        for i,j in enumerate(order):
            x,p=vertices[i],pts[i]
            l,h=sides[j],lines[j]
            flip=(1<<l)|(1<<h)
            if (rows[x]&flip)!=1<<l or (rows[p]&flip)!=1<<h:
                break
            restored[x]^=flip
            restored[p]^=flip
        else:
            if all((a&b).bit_count()==1 for a,b in combinations(restored,2)):
                result.add(tuple(restored))
    return result
