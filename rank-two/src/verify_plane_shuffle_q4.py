"""Direct whole-matrix integer permanents in the three q=4 cases."""
from itertools import combinations
from pathlib import Path
import json
from audit_three_shore import permanent

q=4
n=21
plane=[sum(1<<((i+d)%n) for d in (0,1,4,14,16)) for i in range(n)]
assert all((a&b).bit_count()==1 for a,b in combinations(plane,2))
u,v=[[i for i in range(n) if (a & ~b)>>i & 1] for a,b in (plane[:2],plane[1::-1])]
report=[]
for h in range(3):
    rows=plane[:]
    flip=sum(1<<i for i in u[:h]+v[:h])
    rows[0]^=flip
    rows[1]^=flip
    m=sum(k*(k-1)//2 for a,b in combinations(rows,2) for k in [(a&b).bit_count()])
    assert m==2*h*(q-h)
    report.append([str(permanent(rows)),str(permanent([((1<<n)-1)^r for r in rows]))])
for col in range(2):
    a,b,c=(int(row[col]) for row in report)
    assert 3*(c-a)==4*(b-a)
print(report)
file=Path(__file__).resolve().parents[1]/'results/plane-shuffle-q4-stage98.json'
file.write_text(json.dumps(report,indent=2))
