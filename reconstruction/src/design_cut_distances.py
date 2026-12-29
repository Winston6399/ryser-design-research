"""Sharp switch distances from PG(2,3) to specified cut sizes and shore dimensions."""
from functools import cache
from itertools import combinations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
N = 13
FULL = (1 << N) - 1


POINTS = sorted(v for v in product(range(3), repeat=3) if next((a for a in v if a), 0) == 1)


def plane():
    points = POINTS
    return tuple(sum(1 << j for j, v in enumerate(points) if sum(a*b for a, b in zip(u, v)) % 3 == 0)
                 for u in points)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def densest(rows, r, c):
    best, example = -1, None
    for selected in combinations(range(N), r):
        degree = [sum((rows[i] >> j) & 1 for i in selected) for j in range(N)]
        cols = sorted(range(N), key=lambda j: -degree[j])[:c]
        inside = sum(degree[j] for j in cols)
        if inside > best:
            best, example = inside, (list(selected), sorted(cols))
    return best, example


@cache
def actions():
    def transform(fn):
        perm = []
        for v in POINTS:
            image = tuple(x%3 for x in fn(*v))
            scale = next(x for x in image if x)
            perm.append(POINTS.index(tuple(x*scale%3 for x in image)))
        table = [0]*(1<<N)
        for mask in range(1,1<<N):
            bit = mask & -mask
            table[mask] = table[mask-bit] | (1<<perm[bit.bit_length()-1])
        return table
    swap = lambda x,y,z:(y,x,z)
    cycle = lambda x,y,z:(z,x,y)
    return [(transform(g),transform(h)) for g,h in
            [(swap,swap),(cycle,cycle),(lambda x,y,z:(x+y,y,z),lambda x,y,z:(x,y-x,z))]]


def orbit(start, step):
    seen = {start}
    todo = [start]
    while todo:
        for item in step(todo.pop()):
            if item not in seen:
                seen.add(item)
                todo.append(item)
    return seen


def candidates(rows, r, c, inside):
    maps = actions()
    row_seen, pair_seen = set(), set()
    col_sets = list(combinations(range(N), c))
    for rs in combinations(range(N), r):
        rm = sum(1<<i for i in rs)
        if rm in row_seen:
            continue
        row_seen.update(orbit(rm,lambda x:(g[x] for g,h in maps)))
        deg = [sum((rows[i]>>j)&1 for i in rs) for j in range(N)]
        for cs in col_sets:
            if sum(deg[j] for j in cs) != inside:
                continue
            cm = sum(1<<j for j in cs)
            if (rm,cm) in pair_seen:
                continue
            yield list(rs), list(cs)
            pair_seen.update(orbit((rm,cm),lambda p:((g[p[0]],h[p[1]]) for g,h in maps)))


def descent(rows, rs, cs, target):
    cmask = sum(1 << j for j in cs)
    outside = sorted(set(range(N))-set(rs))
    initial = sum((rows[i] & cmask).bit_count() for i in rs)
    failed = set()

    def visit(matrix, needed):
        if needed == 0:
            return []
        if matrix in failed:
            return None
        for i in rs:
            for j in outside:
                for x in bits(matrix[i] & ~matrix[j] & ~cmask):
                    for y in bits(matrix[j] & ~matrix[i] & cmask):
                        flip = (1 << x) | (1 << y)
                        nxt = list(matrix)
                        nxt[i] ^= flip
                        nxt[j] ^= flip
                        path = visit(tuple(nxt), needed-1)
                        if path is not None:
                            return [[i, j, x, y]] + path
        failed.add(matrix)
        return None

    return visit(rows, target-initial)


def main():
    rows = plane()
    cells = []
    for r, c in [(n, n) for n in range(3, 7)] + [(n+1, n) for n in range(3, 7)]:
        best, _ = densest(rows, r, c)
        start_cut = 4*(r+c)-2*best
        for cut in (0, 2, 4, 6):
            # u and v must be nonnegative integers, and the two internal
            # blocks are simple and have maximum degree four.
            if cut < 4*abs(r-c):
                continue
            inside = (4*(r+c)-cut)//2
            if inside > min(r*c, 4*min(r,c)):
                continue
            path = None
            for extra in (0,1):
                for rs,cs in candidates(rows,r,c,best-extra):
                    path = descent(rows,rs,cs,inside)
                    if path is not None:
                        break
                if path is not None:
                    break
            if path is None:
                raise RuntimeError(('no monotone witness found', r, c, cut))
            assert len(path) == (start_cut-cut)//2 + extra
            cells.append(dict(r=r,c=c,cut=cut,max_plane_incidences=best,
                              incidence_bound_slack=extra,distance=len(path),rows=rs,cols=cs,switches=path))
    result = dict(root_rows=rows, cut_convention='smaller shore, up to transposition',
                  cells=cells, AI_assisted=True)
    (ROOT/'results/design-cut-distances-stage95.json').write_text(
        json.dumps(result, indent=2)+'\n', encoding='utf-8')
    for cell in cells:
        print(*(cell[key] for key in ('r','c','cut','distance')))


if __name__ == '__main__':
    main()
