"""Rebuild the article in a clean directory, keeping the archived PDF unchanged."""
from pathlib import Path
import tempfile,hashlib,shutil,subprocess,os,argparse,re
if not __debug__:raise RuntimeError('Assertions required')
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--offline',action='store_true',help='Use only previously cached TeX resources')
    a.add_argument('--identical',action='store_true',help='Require byte identity with the archived PDF')
    a.add_argument('--output',type=Path,help='Optional fresh destination for the new PDF')
    opt=a.parse_args()
    with tempfile.TemporaryDirectory(prefix='escape-article-') as name:
        d=Path(name)
        for f in ['paper.tex','values.tex']:shutil.copyfile(ROOT/f,d/f)
        for area,pattern in [('source','*.tex'),('figures','*.pdf'),('results','*.tex')]:
            (d/area).mkdir()
            for f in (ROOT/area).glob(pattern):shutil.copyfile(f,d/area/f.name)
        env=dict(os.environ,SOURCE_DATE_EPOCH='1797379200',TZ='UTC')
        engine=['tectonic','--keep-logs']
        if opt.offline:engine.append('--only-cached')
        subprocess.run(engine+['paper.tex'],cwd=d,env=env,check=True)
        log=(d/'paper.log').read_text(errors='replace')
        assert not re.search(r'Overfull|undefined references?|undefined citations?|Reference .+ undefined|Citation .+ undefined',log,re.I)
        ref=ROOT/'paper.pdf';built=d/'paper.pdf'
        if shutil.which('pdfinfo'):
            info=subprocess.check_output(['pdfinfo',built],text=True,env={**env,'LC_ALL':'C'})
            assert re.search(r'(?m)^Pages:\s+17\s*$',info)
            print('PAGES 17')
        if shutil.which('qpdf'):subprocess.run(['qpdf','--check',built],check=True)
        if shutil.which('pdftotext'):
            def body(p):return subprocess.check_output(['pdftotext','-layout',p,'-'])
            assert body(ref)==body(built)
            print('EXTRACTED_TEXT_MATCH')
        match=sha(ref)==sha(built)
        print('PDF_SHA256',sha(built),'IDENTICAL',match)
        if opt.identical:assert match
        if opt.output:
            with opt.output.open('xb') as f:f.write(built.read_bytes())
if __name__=='__main__':main()
