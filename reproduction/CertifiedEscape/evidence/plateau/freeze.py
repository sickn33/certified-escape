"""Generate just the 2D right-hand test at the mass hinge. The other
side, the whole interior layer, the guard and dry trace remain unchanged."""
from pathlib import Path
import sys
def source(src):
    for old,new in [
        ('if(mode==2&&zero)st[0].d=1;', 'if(mode!=2||zero)abort();st[0].d=1;'),
        ('ds=y.s;', 'ds=I(0);'),
        ('neural_jet(X.v,Z.v,S,scale,extra,ex,ez,es);','neural_jet(X.v,Z.v,S,scale,extra,ex,ez,es);es=J(0);'),
        ('for(int mode=0;mode<(zero?3:4);mode++)if(!ck.verify(i,j,mode))bad++;', 'if(!ck.verify(i,j,2))bad++;'),
        ('if(argc<5)return 2;', 'if(argc!=5||string(argv[4])!="1")return 2;'),
        ('if(!cin||n!=18||m!=20)return 2;', 'if(!cin||n!=18||m!=20||zero||span!=0.1)return 2;')]:
        assert src.count(old)==1,old
        src=src.replace(old,new)
    return src
if __name__=="__main__":
    Path('frozen.cpp').write_text(source(Path('dual.cpp').read_text()))
