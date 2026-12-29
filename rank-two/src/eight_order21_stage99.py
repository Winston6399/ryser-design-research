"""Class representatives, exterior obstructions, direct permanents and four-move repairs."""
from itertools import combinations,product
from eight_cycle_patterns import catalog,RESULTS
from eight_core_stage99 import cover,count_cycles
from verify_order21_radius import equivalent,neighbourhood,switched
from verify_order21_low_gram import classify_planes
from audit_three_shore import permanent
import json


def grid_rows(table):
    return [mask|(1<<(16+g)) for g,row in enumerate(table) for mask in row]+[
        (15<<(4*a))|(1<<20) for a in range(4)]+[31<<16]


def repairs(rows):
    cycles=[]
    for i,j in combinations(range(21),2):
        for x,y in combinations([v for v in range(21) if (rows[i]&rows[j])>>v&1],2):
            cycles.append(((i,j),(x,y)))
    assert len(cycles)==8 and all(len({v for pair in cycles for v in pair[t]})==16 for t in (0,1))
    solutions={}
    def fill(rem,mat,moves):
        if not rem:
            assert count_cycles(mat)==0
            assert tuple(mat) not in solutions
            solutions[tuple(mat)]=moves
            return
        i=rem[0]
        for j in rem[1:]:
            left=[h for h in rem if h not in (i,j)]
            future={v for h in left for v in cycles[h][0]}
            final=[h for h in range(21) if h not in future]
            for a,x in product(*cycles[i]):
                for b,y in product(*cycles[j]):
                    if mat[a]>>y&1 or mat[b]>>x&1:continue
                    move=(a,b,x,y) if a<b else (b,a,y,x)
                    next_rows=switched(mat,move)
                    if all((next_rows[r]&next_rows[s]).bit_count()==1 for r,s in combinations(final,2)):
                        fill(left,next_rows,moves+[move])
    fill(list(range(8)),rows,[])
    return dict(pairs=cycles,planes=len(solutions),example=next(iter(solutions.values()),None),
                all_repairs=list(solutions.values()))


def side(rows):
    E=[[(a&b).bit_count()-1-4*(i==j) for j,b in enumerate(rows)] for i,a in enumerate(rows)]
    return sorted(sum(x!=0 for x in row) for row in E if any(row))


if __name__=='__main__':
    m=catalog()
    classify_planes()
    # The simultaneous two-switch repair uses precisely two signed K_{2,4}
    # components. Check the identification directly from the catalogue.
    e=m[23547]
    centers=[i for i,row in enumerate(e) if sum(v!=0 for v in row)==4]
    leaves={i:frozenset(j for j,v in enumerate(e[i]) if v) for i in centers}
    components=set(leaves.values())
    assert len(e)==12 and len(centers)==4 and len(components)==2
    assert set(centers).isdisjoint(set.union(set(),*components)) and len(set.union(set(),*components))==8
    for subset in components:
        i,j=[c for c in centers if leaves[c]==subset]
        assert e[i].count(1)==2 and all(e[i][t]==-e[j][t] for t in subset)
        assert all(sum(x!=0 for x in e[t])==2 for t in subset)
    q4=json.loads((RESULTS/'eight-moment-pairs-stage99.json').read_text())['4']['survivors']
    covers={i:cover(m[i],5) for i in (6980,8196,25059)}
    for i,j in [(6980,6980),(6980,23547),(8196,8196)]:
        v=21-len(m[i])
        full=21-len(m[j])-len(covers[i])
        assert full>=3 and 3*5-3>v
    assert len(covers[25059])==4 and len(m[25059])==16
    assert not any(all(sum(row[j] for j in sub)==0 for row in m[25059]) for sub in combinations(range(16),4))
    assert set(map(tuple,q4))=={(a,b) for a,b in [(2223,22769),(22769,2223),(6980,6980),
          (6980,23547),(23547,6980),(23547,23547),(8196,8196),(25055,25055),(25059,25059)]}
    root=[sum(1<<((i+d)%21) for d in (0,1,4,14,16)) for i in range(21)]
    assert count_cycles(root)==0
    parent=switched(root,neighbourhood(root)[0])
    reps=[]
    counts=[]
    second=neighbourhood(parent)
    for move in second:
        b=switched(parent,move)
        if count_cycles(b)!=8:continue
        for idx,r in enumerate(reps):
            if equivalent(b,r):counts[idx]+=1;break
        else:reps.append(b);counts.append(1)
    assert len(reps)==2
    grids=json.loads((RESULTS/'four-cycles-grid-stage99.json').read_text())
    grids=[grid_rows(t) for g in grids for t in g['examples']]
    assert len(grids)==16 and all(equivalent(b,grids[0]) for b in grids)
    assert not any(equivalent(b,grids[0]) for b in reps)
    reps.append(grids[0])
    result=[]
    for rows in reps:
        assert count_cycles(rows)==8
        cols=[sum((r>>j&1)<<i for i,r in enumerate(rows)) for j in range(21)]
        assert all(r.bit_count()==5 for r in rows+cols)
        result.append(dict(rows=rows,sparse=permanent(rows),dense=str(permanent([r^((1<<21)-1) for r in rows])),
                           supported_degrees=[side(rows),side(cols)]))
    fixed=repairs(grids[0])
    record=dict(classes=result,grid_four_step_repairs=fixed,second_transitions=len(second),
                second_layer_counts=counts,covers=covers)
    (RESULTS/'eight-order21-stage99.json').write_text(json.dumps(record,indent=2))
    print([(c['sparse'],c['dense']) for c in result],fixed,flush=True)
