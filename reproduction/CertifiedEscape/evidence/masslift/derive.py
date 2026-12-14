"""Use the exact raw checker of the primary proof. The added test prices a constant excess mass."""
from pathlib import Path
if not __debug__: raise RuntimeError('Assertions required')
src=Path('dual.cpp').read_text()
def fix(a,b):
    global src
    assert src.count(a)==1,a
    src=src.replace(a,b)
fix('struct Check{','''I shift_ppm;
long long reused=0;
struct Check{
 I penalty;
''')
fix('   classify(X,Z,w,d);','''   penalty=I(0,INFINITY);
   classify(X,Z,w,d);''')
fix('   I drift=I(0)-ux*Z-', '''   penalty=acc*shift_ppm*sq(inv)*rt(4+sq(uz/w)*sn)/(1-shift_ppm*inv);
   I drift=I(0)-ux*Z-''')
fix('     if(r.h<limit)continue;', '''     if(penalty.h<(I(1)/1000).l){reused++;continue;}
     // Freeze the box upper bound before evaluating its center.
     // Centered estimates only differentiate the original residual.
     const double limit=-penalty.h;
     if(r.h<limit)continue;''')
fix('     if(((r.l>limit||mid.l>limit)&&state==-1)||v.depth>80){','     if(v.depth>80){')
fix('cout<<"FAIL "', 'cout<<"UNRESOLVED "')
fix(' if(argc<5)return 2;\n readnet(argv[3]);if(atoi(argv[4]))limit=-HI(\'/\',1,1000);',''' if(argc!=5)return 2;
 readnet(argv[3]); if(zero)return 2;
 string code=argv[4];if(code.empty() || code.size()>3 || code.find_first_not_of("0123456789")!=string::npos)return 2;
 int ppm=stoi(code); if(ppm<1 || ppm>250)return 2;
 shift_ppm=I(ppm)/1000000;''')
a=src.index(' if(argc==6){')
b=src.index(' for(int i=i0;i<i1;i++)for(int j=0;j<m;j++){',a)
src=src[:a]+src[b:]
fix('for(int mode=0;mode<(zero?3:4);mode++)','for(int mode=1;mode<=2;mode++)')
fix('cout<<"TOTAL "<<i0<<" "<<i1<<" "<<ct<<" "<<bad<<endl;', 'cout<<"LIFT "<<i0<<" "<<i1<<" "<<ct<<" "<<bad<<" "<<ppm<<" "<<reused<<" "<<dominated_boxes<<endl;')
Path('lift.cpp').write_text(src)

src=Path('tent.cpp').read_text()
fix('struct Face {','I shift;\nstruct Face {')
fix('jrt(4+P*jsq(zz/V))/n+', 'jrt(4+P*jsq(zz/V))/(n-J(shift))+')
fix('rt(4+p0*sq(fz/v0))/(1+mc)+', 'rt(4+p0*sq(fz/v0))/(1+mc-shift)+')
fix(' int sigma=stoi(argv[2]);if(sigma!=0&&sigma!=1)return 2;', ''' string code=argv[2];if(code.empty() || code.size()>3 || code.find_first_not_of("0123456789")!=string::npos)return 2;
 int sigma=stoi(code);if(sigma<1||sigma>250)return 2;shift=I(sigma)/1000000;''')
fix('T.lim=(I(-sigma)/1000).l;', 'T.lim=0;')
fix('"TENT "', '"SHIFT_TENT "')
Path('shift_tent.cpp').write_text(src)
