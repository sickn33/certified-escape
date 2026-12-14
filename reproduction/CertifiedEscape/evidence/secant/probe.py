from segment import *
grid=json.load(open('best.json'))
def coef(X,Z):
    i=np.clip(np.searchsorted(grid['x'],X)-1,0,17)
    j=np.clip(np.searchsorted(grid['z'],Z)-1,0,19)
    def basis(U,key,a):
        q=(U-grid[key][a])/(grid[key][a+1]-grid[key][a])
        return np.array([(1-q)*(1-2*q),4*q*(1-q),q*(2*q-1)])
    sl=np.s_[2*i:2*i+3,2*j:2*j+3]
    D=(np.array(grid['H'])[sl]-np.array(grid['U'])[sl])/.1
    return basis(X,'x',i)@D@basis(Z,'z',j)
if __name__=='__main__':
    for k in [1800,2200,2400,2600,2800,2842,2920,3020,3120,3220,3320,3420,3520,3620,3720,3820,3920,4020,4096]:
        tau=b/c*(time[-1]-time[k])
        a=tau/(tau+.05)
        try:
            r0=dry(k,1)[1]
            y0=(r0*v[k])**2-2/x[k]
        except:continue
        D=coef(x[k],z[k])
        tests=[]
        for dn in [.015,.025,.05,.075,.1,.15,.23]:
            if tau>=dn:continue
            try:
                r1=dry(k,1+dn)[1]
                y1=(r1*v[k])**2-2/x[k]
            except:continue
            A=a*(dn+.05)/dn
            line=(1-A)*y0+A*y1+D*(tau-A*min(dn,.1))
            tests.append((round(124.54*(line-E[k]),4),dn,round((y1-y0)/dn,5)))
        if tests:print(k,round(D,5),max(tests),tests[-min(3,len(tests))],flush=True)
