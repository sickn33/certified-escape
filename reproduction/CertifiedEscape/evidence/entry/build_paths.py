"""Generate two incoming comparison probes. No physical launch is asserted."""
import json
from pathlib import Path
from false_entry import generate
for name,p in [('near',-.0945),('far',-.152)]:
    Path(name+'.json').write_text(json.dumps(generate(p),separators=(',',':'))+'\n')
