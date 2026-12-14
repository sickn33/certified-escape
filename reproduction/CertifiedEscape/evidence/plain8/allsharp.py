from trace_replay import *
data={}
for row in csv.DictReader(open('curve.csv')):
 if not row['upper_mm_s']:continue
 tag=row['checkpoint'];h=row['sha256']
 if h not in data:data[h]=sharp(tag)
 print(tag,*data[h],flush=True)
