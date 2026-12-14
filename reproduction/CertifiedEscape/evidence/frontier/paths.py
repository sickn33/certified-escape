"""Generate three reference knot tables. They define a continuum only after exact replay."""
from shoot import generate
import json
from pathlib import Path
if __name__=='__main__':
    d=dict(top=4451,n=2048,refs=[generate(i*.004451/2,2048,8.0e-7) for i in range(3)])
    Path('family.json').write_text(json.dumps(d,separators=(',',':'))+'\n')
