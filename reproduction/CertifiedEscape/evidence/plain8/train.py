from model import *
assert t.cuda.is_available()
net=Net()
net.restore('zero')
print(t.cuda.get_device_name(),B,C,flush=True)
def active(net,N=12):
    pts=[]
    for _ in range(N):
        P=batch(24576)
        L=field(P)
        r=residual(net,L).detach()
        pts.append(P[r.topk(256).indices])
    P=t.cat(pts)
    for it in range(10):
        for j in [2,3,4]:
            candidates=[]
            for sign in [0,-1,1]:
                new=P.clone()
                new[:,j]=(P[:,j]+sign*(.125/2**it)).clamp(0,2 if j==4 else 1)
                candidates.append(new)
            group=t.stack(candidates,1)
            scores=residual(net,field(group.flatten(0,1))).detach().reshape(-1,3)
            P=group[t.arange(len(P),device=device),scores.argmax(1)]
    return P
def audit(tag):
    P=active(net,16);L=field(P)
    r=residual(net,L).detach()
    order=r.argsort(descending=True)
    print(tag,'maximum',r.max().item(),'active',L[order[0]].tolist(),flush=True)
    hints=[]
    for i,j,a,v,d in P[order[:128]].tolist():
        for m in ([0,1] if d<1 else [0,1,2,3] if d==1 else [2,3]):
            coord=d if m<2 else 1.1*(2-d)/(1.1-.95*(d-1)) if d>1 else 1
            if m>=2:
                s=(1+d)/3
                coord=min(1.,1.1*(1-s)/(1-.95*s))
            hints.append([int(i),int(j),m,a,v,coord])
    np.savetxt(tag+'.pts',hints,fmt=['%d']*3+['%.17g']*3)
    np.savetxt(tag+'.csv',t.cat([P,L,r[:,None]],1)[order[:256]].cpu().numpy(),delimiter=',')
    net.save(tag)
    return P[order]
pool=audit('r0')
if len(sys.argv)>1:sys.exit()
opt=t.optim.Adam([{'params':net.f[:4].parameters(),'lr':.004},{'params':net.f[4].parameters(),'lr':.00015}])
for rnd in range(1,5):
    freeze=field(pool[:4096])
    mult=t.zeros(len(freeze),device=device)
    for it in range(1200):
        fresh=field(batch(12288))
        # every batch also carries at most 4096 active cuts; add boundary-only samples
        add=batch(18432)
        data=t.cat([freeze,fresh,field(add[:4608])])
        r=residual(net,data)
        g=(r+.00125)*1000
        pos=t.relu(g)
        loss=pos.max()**2+100*(pos**2).mean()+(mult*pos[:len(freeze)]).mean()
        opt.zero_grad()
        loss.backward()
        t.nn.utils.clip_grad_norm_(net.parameters(),10)
        opt.step()
        if it%50==49:mult=(mult+pos[:len(freeze)].detach()).clamp(max=100)
        if it%300==299:print('step',rnd,it+1,r.max().item(),flush=True)
    new=audit('r'+str(rnd))
    pool=t.cat([new[:2048],pool[:2048]])
    for g in opt.param_groups:g['lr']*=.45
