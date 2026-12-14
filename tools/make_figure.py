"""Generate Figure 1 from archived results. No neural or HJB computation."""
from pathlib import Path
import csv
import json
from decimal import Decimal as D
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[1]
SNAP = ROOT / 'reproduction' / 'CertifiedEscape'
def read(name):
    return json.loads((SNAP / 'results' / name).read_text(encoding='utf-8'))

def floor_at(file, tag, mode, column):
    rows = (SNAP / 'evidence' / file).read_text().splitlines()
    [nm] = [int(s.split()[column]) for s in rows if s.startswith(tag+' '+mode+' ')]
    return D(nm // 1000) / 10**6

def points(mode):
    f2 = floor_at('layers/results/pair.log','PAIR_PASS',mode,4)
    f3 = floor_at('cascade/results/flow.log','CASCADE_PASS',mode,4)
    assert f3 == floor_at('cascade/results/other-flow.log','ALT_CASCADE_PASS',mode,3)
    return f2, f3

with (SNAP/'results/curve.csv').open() as f:
    [row] = [r for r in csv.DictReader(f) if r['checkpoint']=='C22']
assert row['raw_margin_0p001']=='yes'
raw = D(row['raw_m_s'])
final = D(row['offset_exact_radius_m_s'])
flight = D(read('flight.json')['lower_um_s'])/10**6
assert final == D(read('offset.json')['c22']['exit']['mm_s'])/1000
assert final-flight == D(row['gap_this_step_m_s'])
assert points('strict')[1]-raw == D('0.013527')
assert points('weak')[1]-final == D('0.028986')

for style in ['Regular','Bold']:
    matplotlib.font_manager.fontManager.addfont(ROOT/'tools'/'fonts'/f'Barlow-{style}.ttf')
plt.rcParams.update({'font.family':'Barlow','pdf.fonttype':42,'font.size':8.3})
navy,sea,rust,grey = '#112f45','#00695f','#9b4317','#405f71'
fig = plt.figure(figsize=(6.40,2.81))
ax = fig.add_axes((0,0,1,1))
ax.set(xlim=(0,640),ylim=(0,281))
ax.axis('off')
def label(x,y,s,c=navy,sz=8.2,b=False,align='left'):
    ax.text(x,y,s,color=c,fontsize=max(sz+.45,8.35),weight='bold' if b else 'normal',
            ha=align,va='center')
def line(x,y,X,Y,c,lw=.7):
    ax.plot([x,X],[y,Y],c=c,lw=lw,solid_capstyle='butt')

for left,head,mode,value,name in [
    (0,'A    Fixed margin of 0.001','strict',raw,'C22'),
    (328,'B    Sign condition','weak',final,'Corrected C22')]:
    label(left+3,268,head,navy,9.4,True)
    label(left+3,246,'Certificate trace',grey,7.6)
    label(left+309,246,'m/s',grey,7.6,False,'right')
    line(left+3,235,left+309,235,'#88a4b0')
    v2,v3 = points(mode)
    for y,tag,v,lim in [(217,'Two intervals',v2,True),(192,'Three intervals',v3,True),(167,name,value,False)]:
        label(left+3,y,tag,rust if lim else sea,8,not lim)
        start=left+102
        line(start,y,start+107,y,'#cedadd',.65)
        # Common scale for differences from each panel's own certificate.
        x = start + 5 + float(v-value)*735
        if lim:
            ax.annotate('',(start+108,y),(x,y),
                        arrowprops=dict(color=rust,arrowstyle='-|>',shrinkA=0,shrinkB=0,lw=1.1))
            ax.plot(x,y,'o',mfc='white',mec=rust,mew=1,ms=4.5,zorder=4)
        else:
            ax.plot(x,y,'D',color=sea,ms=4.4)
        label(left+309,y,('> '+format(v,'.6f') if lim else '≤ '+format(v,'.3f')),
              rust if lim else sea,8,not lim,'right')
    label(left+3,139,'Below the three-interval floor by',grey,7.4)
    label(left+309,139,f'{v3-value:.6f} m/s',navy,8,True,'right')
line(320,130,320,280,'#bcced6')
ax.add_patch(Rectangle((0,0),640,118,fc='#edf5f5',ec='none'))
label(13,100,'C    Physical optimum  S',navy,9.4,True)
label(627,100,'Two-body escape speed  ·  m/s',grey,7.8,False,'right')
label(28,71,'Feasible flight exceeds',grey,7.6)
label(612,71,'Global upper bound',grey,7.6,False,'right')
line(29,48,611,48,sea,1.9)
ax.plot(29,48,'o',mfc='white',mec=sea,mew=1.4,ms=6.4)
ax.plot(611,48,'s',mfc=sea,mec=sea,ms=5.8)
label(26,21,format(flight,'.6f'),navy,9.2,True)
label(614,21,format(final,'.3f'),navy,9.2,True,'right')
ax.add_patch(Rectangle((210,29),220,38,fc=sea,ec='none',zorder=3))
label(320,48,f'Width   {final-flight:.6f} m/s','white',9.4,True,'center')
pdf=ROOT/'figures'/'separation.pdf'
fig.savefig(pdf,metadata={'CreationDate':None,'ModDate':None,'Title':'Certificate floors and the physical interval'})
plt.close(fig)
print(pdf.name, points('strict'),raw,points('weak'),final,flight)
