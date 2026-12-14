"""Plot measured checkpoints only. Every numerical label comes from the proof ledgers."""
from tables import *
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
plt.rcParams.update({'font.size':8.4,'axes.labelsize':8.6,'xtick.labelsize':7.9,'ytick.labelsize':7.9,
                     'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,
                     'axes.linewidth':.6,'xtick.major.size':2.8,'ytick.major.size':2.8,'axes.labelpad':3,
                     'pdf.fonttype':42,'axes.formatter.useoffset':False,'figure.facecolor':'white',
                     'axes.edgecolor':'#91a7b3','xtick.color':'#3e5a69','ytick.color':'#3e5a69'})
navy='#163850';teal='#007367';ochre='#a34a15';gray='#627986';blue='#c9dfe9'
def save(fig,file):
    fig.savefig('figures/'+file+'.pdf',metadata={'CreationDate':None,'ModDate':None,'Creator':'Reproducible plots'})
    plt.close(fig)
def style(ax,title):
    ax.set_title(title,loc='left',size=8.9,weight='bold',color=navy,pad=6)
    ax.set_axisbelow(True);ax.grid(axis='y',color='#d8e2e7',lw=.55)
def progress():
    rows=read('case319-curve.csv')
    lower=obj('flight.json')['lower_um_s']
    X={r['id']:i for i,r in enumerate(rows)}
    a0=X['a1'];b0=X['b01'];c0=X['c01']
    fig,(l,r)=plt.subplots(1,2,figsize=(6.61,1.98),gridspec_kw={'width_ratios':[1.28,1]})
    fig.subplots_adjust(left=.077,right=.985,top=.81,bottom=.18,wspace=.265)
    style(l,'A   All proposed checkpoints')
    l.set_ylabel('Gap to flight (m/s)',color=navy)
    x=list(range(len(rows)))
    l.set_xlim(-1,len(rows));l.set_ylim(-.5,7.1)
    l.set_yticks([0,2,4,6])
    l.axhline(1,lw=.86,color=ochre,ls=(0,(3,2)))
    l.step(x,[(int(t['best_mm_s'])*1000-lower)/1e6 for t in rows],where='post',color=navy,lw=1.15,zorder=3)
    for i,t in enumerate(rows):
        if t['decision'].startswith('identical to '):
            parent=t['decision'].split()[-1]
            previous=rows[X[parent]]
            assert X[parent]<i and previous['network_sha256']==t['network_sha256']
            l.plot(i,int(previous['gap_um_s'])/1e6,'s',ms=2.65,mec=teal,mew=.35,mfc=teal,zorder=4)
        elif t['ceiling_mm_s']:
            l.plot(i,int(t['gap_um_s'])/1e6,'o',ms=2.7,mec=navy,mew=.25,mfc='white',zorder=4)
        else:
            assert 'rejected' in t['decision']
            l.plot(i,-.285,'x',ms=3,mew=.8,color=ochre,clip_on=False)
    ticks=['r0','a1','a15','a30','b08',rows[-1]['id']]
    l.set_xticks([X[t] for t in ticks],[t.upper() for t in ticks],rotation=0)
    style(r,'B   Incoming comparison')
    q=read('clearance-curve.csv');idc=[row['id'] for row in q]
    xi=np.arange(1,len(q)+1);r.set_xlim(.6,len(q)+.4)
    strict=np.array([int(t['strict_ceiling_mm_s'])*1000-lower for t in q])/1e6
    local=obj('tent.json');lift=obj('offset.json')
    xp=[k+1 for k,key in enumerate(idc) if key in lift]
    yp=[lift[key]['gap_um_s']/1e6 for key in idc if key in lift]
    r.vlines(xp,yp,strict[np.array(xp)-1],color='#8ab2b8',lw=1.1)
    r.scatter(xi,strict,c=navy,marker='o',s=13,zorder=4,label='Strict')
    r.scatter(xp,yp,c=teal,marker='D',s=13,zorder=5,label='Translated')
    r.axhline(1,lw=.86,color=ochre,ls=(0,(3,2)))
    r.set_ylim(0,1.98);r.set_yticks([v/4 for v in range(0,8)])
    j=list(range(0,len(q),3))
    if (len(q)-1)-j[-1]>1:j+=[len(q)-1]
    else:j[-1]=len(q)-1
    r.set_xticks([k+1 for k in j],[idc[k].upper() for k in j])
    r.legend(loc='upper right',fontsize=7.2,frameon=False,borderpad=.05,handlelength=1,handletextpad=.45)
    save(fig,'progress')
def mass():
    rows=read('hinges.csv');arc=read('slope.csv')
    assert len(rows)==83 and len(arc)==1254
    fig,(l,r)=plt.subplots(1,2,figsize=(6.61,2.18))
    fig.subplots_adjust(left=.085,right=.982,top=.82,bottom=.245,wspace=.26)
    style(l,'A   Trace floor by mass breakpoint')
    l.set_xlim(0,.271);l.set_ylim(1730.50,1731.96)
    l.set_yticks([1730.6,1731,1731.4,1731.8]);l.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    l.set_xticks([0,.05,.1,.15,.2,.25])
    l.set_xlabel('Distance from dry mass, $h$')
    for row in rows:
        a,b,v=[int(row[k]) for k in ('h_lo_ppm','h_hi_ppm','floor_nm_s')]
        y=v/1e9
        if b>0:l.plot([a/1e6,b/1e6],[y,y],solid_capstyle='projecting',c=navy,lw=1.6,zorder=3)
        else:l.annotate('',xy=(.27,y),xytext=(a/1e6,y),arrowprops=dict(arrowstyle='->',color=navy,lw=1.25))
    fixed=obj('fixed.json')['trace_floor_nm_s']/1e9
    l.scatter([.10],[fixed],color=ochre,s=19,zorder=5)
    l.annotate('Fixed hinge',xy=(.1,fixed),xytext=(.122,1731.49),fontsize=7.5,color=ochre,arrowprops=dict(arrowstyle='-',lw=.7,color=ochre))
    post=next(int(r['ceiling_mm_s'])/1000 for r in read('case319-curve.csv') if r['id']=='c09')
    l.axhline(post,lw=1.1,color=teal,ls='--')
    l.text(.011,post+.05,'C09    %.3f m/s'%post,fontsize=7.4,color=teal)
    style(r,'B   Mass secant minus dry tangent')
    vals=np.array([[float(row[k]) for k in ('x_low','x_high','deficit_low','deficit_high')] for row in arc])/1e8
    for x0,x1,y0,y1 in vals:
        r.fill_between([x0,x1],y0,y1,color=teal,lw=.32,edgecolor=teal)
    r.set_ylim(-.12,2.87);r.set_yticks([0,.5,1,1.5,2,2.5])
    r.axhline(0,color=ochre,lw=1,ls=(0,(3,2)))
    r.text(.285,.18,'Secant condition requires $\\mathcal{D}\\leq 0$',color=ochre,fontsize=7.3)
    r.text(.29,1.19,'All 1,254 pieces have $\\mathcal{D}>1.65$',color=teal,fontsize=7.2)
    r.set_xlim(.23,1.015);r.set_xticks([.25,.5,.75,1])
    r.set_xlabel('Normalized radius, $x$')
    save(fig,'mass')
if __name__=='__main__':progress();mass()
