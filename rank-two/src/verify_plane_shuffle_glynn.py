"""Independently sum the sign-vector formula over actual h-reshufflings."""
from functools import lru_cache
from itertools import combinations
from math import comb, prod
from pathlib import Path
import json

RESULTS = Path(__file__).resolve().parents[1] / 'results'


@lru_cache(None)
def factors(values, h, shift):
    return sum(prod(v + (shift if i in chosen else 0) for i, v in enumerate(values))
               for chosen in combinations(range(len(values)), h))


def exact(q, reps, dense):
    directions = range(q+1)
    lines = [[sum(1 << (x+q*y) for x in range(q) for y in range(q)
                  if (x if d == q else (y-d*x) % q) == b) for b in range(q)] for d in directions]
    n = q*q+q+1
    degree = q*q if dense else q+1
    total = [0]*(q//2+1)
    for mask, mass in reps:
        affine = mask.bit_count()
        counts = [sorted((mask & l).bit_count() for l in parallel) for parallel in lines]
        for infinity in range(1 << (q+1)):
            k = infinity.bit_count()
            selected = affine+k
            infinity_sum = 2*(affine if dense else k)-degree
            if not infinity_sum:
                continue
            weight = mass * (-1)**(n-selected) * infinity_sum
            signs = [1 if infinity & (1<<d) else -1 for d in directions]
            groups = []
            for sign, counts_d in zip(signs, counts):
                bit = (sign+1)//2
                vals = [v+bit for v in counts_d]
                if dense:
                    vals = [selected-v for v in vals]
                groups.append(tuple(2*v-degree for v in vals))
            base = [prod(g) for g in groups]
            zeros = base.count(0)
            if zeros > 2:
                continue
            nonzero = prod(v for v in base if v)
            for i, j in combinations(directions, 2):
                if zeros != int(base[i]==0)+int(base[j]==0):
                    continue
                common = weight*(nonzero//((base[i] or 1)*(base[j] or 1)))
                shift = (signs[j]-signs[i])*(-1 if dense else 1)
                for h in range(len(total)):
                    total[h] += common*factors(groups[i], h, shift)*factors(groups[j], h, -shift)
    values = []
    for h, numerator in enumerate(total):
        denom = (1<<n)*comb(q+1,2)*comb(q,h)**2
        value, remainder = divmod(numerator,denom)
        assert not remainder
        values.append(str(value))
    return values


if __name__ == '__main__':
    recorded = json.loads((RESULTS/'plane-shuffle-ryser-stage98.json').read_text())
    report = {}
    for q in (2,3,5):
        reps = json.loads((RESULTS/f'affine-subsets-q{q}-stage98.json').read_text())
        results = [exact(q,reps,dense) for dense in (False,True)]
        assert results == [r['values'] for r in recorded[str(q)]]
        report[q] = results
        print(q, results, flush=True)
    (RESULTS/'plane-shuffle-glynn-stage98.json').write_text(json.dumps(report,indent=2))
