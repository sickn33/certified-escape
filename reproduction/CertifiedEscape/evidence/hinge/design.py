"""Generate exact interval endpoints for a hinge sweep using exploratory shooting.
The final verifier checks coverage independent of the method of choosing endpoints.
"""
from segment import *
import numeric,csv
from scipy.optimize import brentq
from pathlib import Path
route=[2842,2980,3080,3180,3300,3460,3720]
factor=.9999991
cut=230000
first=10000
def estimated():
    _,r0,_=dry(route[0],fac=factor)
    begin=(r0*v[route[0]])**2-2/x[route[0]]
    seed={}
    edges=[]
    end=cut
    while end>first:
        h1=end/1.e6
        numeric.h=h1
        high=[]
        for i,k in enumerate(route):
            start,r1=boundary(k,factor*b/(1+h1),seed.get(k))
            seed[k]=start
            high.append((k,(route+[N])[i+1],(r1*v[k])**2-2/x[k]))
        def test(h0):
            low=begin
            for k,finish,value in high:
                dt=time[k:finish+1]
                def field(t,y):
                    vv,ff,kk,r=fit(t)
                    ax=kk+ff*(y+r); control=factor*np.array([b,b/(1+h1)])
                    at=np.sqrt(np.maximum(0,(control-ax)*(control+ax)))
                    at[0]+=(y[1]-y[0])*b/(2*h0*c*np.sqrt(y[0]+r))
                    return 2*at*vv
                y=solve_ivp(field,[dt[0],dt[-1]],np.array([low,value]),method="DOP853",rtol=2.e-8,atol=2.e-10).y
                low=y[0,-1]
            return V*np.sqrt(low)
        target=1731.009
        left=max(first/1.e6,.54*h1)
        if test(left)>target:lower=left
        else:lower=brentq(lambda p:test(p)-target,left,h1,xtol=5.e-7)
        start=max(first,int(np.ceil(1.e6*lower)))
        assert start<end
        edges.append((start,end))
        print(len(edges),start,end,flush=True)
        end=start
    with open('plan.csv','w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerows([(0,first)]+edges[::-1]+[(cut,-1)])
if __name__=='__main__':estimated()
