from sections import Q,settings,down
from deficit import calc
from pathlib import Path
import json,traceback,collections
a=json.loads(Path('proposed.json').read_text())
assert len(a)==384
for h in (5,8,10,12):
 d=settings(h);U=d['L']
 ok=[];bad=collections.Counter()
 for row in a:
    if row[0]!=h:continue
    j=row[1];lo=down(1-2*U*Q(j+1,256),10**13);hi=down(1-2*U*Q(j,256),10**13)+Q(1,10**13)
    try:out=calc(row,h,j,lo,hi)
    except AssertionError as e:
        bad[traceback.extract_tb(e.__traceback__)[-1].lineno]+=1
        continue
    ok.append(row)
 print('ACCEPTED_ROWS',h,len(ok),sorted(set(range(128,224))-set(r[1] for r in ok))[:28],'rejected check',bad,flush=True)
 Path('accepted%02d.json'%h).write_text(json.dumps(ok,separators=(',',':'))+'\n')
