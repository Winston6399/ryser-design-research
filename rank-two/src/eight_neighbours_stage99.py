"""Run both certified switch kernels on the three new census inputs."""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile
import json
import struct
import subprocess
from eight_cycle_patterns import ROOT,RESULTS
from verify_order21_radius import switched,neighbourhood
from eight_core_stage99 import count_cycles


if __name__=='__main__':
    classes=json.loads((RESULTS/'eight-order21-stage99.json').read_text())['classes']
    cover=[sum(1<<((i+d)%21) for d in (0,1,4,14,16)) for i in range(21)]
    result=[]
    with TemporaryDirectory() as tmp:
        w=Path(tmp)
        s=w/'src'
        r=w/'results'
        s.mkdir()
        r.mkdir()
        for name in ('order21_third_switch.js','verify_order21_third_arithmetic.js'):
            copyfile(ROOT/'src'/name,s/name)
        (r/'order21-radius-two-stage96.json').write_text(json.dumps({'classes':[{'rows':cover}]+classes}))
        (r/'order21-radius-values-stage96.json').write_text(json.dumps({'records':[{}]+classes}))
        for name in ('order21_third_switch.js','verify_order21_third_arithmetic.js'):
            subprocess.run(['node',str(s/name),'1','2','3'],check=True)
        for t,c in enumerate(classes,1):
            sparse=int(c['sparse'])
            dense=int(c['dense'])
            rows=c['rows']
            score={}
            for *move,x,y in struct.iter_unpack('<4BIQ',(r/'order21-third-stage97'/f'parent-{t}.bin').read_bytes()):
                score[tuple(move)]=(x,y)
            assert set(score)==set(neighbourhood(rows))
            sm=min(v[0] for v in score.values())
            dm=min(v[1] for v in score.values())
            signs=Counter((int(x>sparse)-int(x<sparse),int(y>dense)-int(y<dense)) for x,y in score.values())
            cycles=Counter(count_cycles(switched(rows,move)) for move in score)
            result.append(dict(legal_switches=len(score),min_sparse=sm,min_dense=str(dm),
                               min_sparse_moves=[k for k,v in score.items() if v[0]==sm],
                               min_dense_moves=[k for k,v in score.items() if v[1]==dm],
                               signs={str(k):n for k,n in sorted(signs.items())},quadrangles=cycles))
    print([(r['signs'],r['min_sparse'],r['min_dense']) for r in result])
    (RESULTS/'eight-neighbours-stage99.json').write_text(json.dumps(result,indent=2))
