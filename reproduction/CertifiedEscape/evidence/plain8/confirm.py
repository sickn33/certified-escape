import csv,hashlib
from pathlib import Path
curve=list(csv.DictReader(open('curve.csv')))
rows=list(csv.DictReader(open('replay.csv')))
assert rows and {r['id'] for r in rows}=={r['checkpoint'] for r in curve if r['upper_mm_s'] and not r['state'].startswith('identical')}
for row in curve:
    assert hashlib.sha256(Path(row['checkpoint']+'.net').read_bytes()).hexdigest()==row['sha256']
    if not row['upper_mm_s']:continue
    match=next(r for r in rows if r['sha256']==row['sha256'])
    assert row['upper_mm_s']==match['upper_mm_s']
    if row['checkpoint']!='r0':assert match['strict_margin']=='0.001'
print('All archived ceilings reproduced.')
