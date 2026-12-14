from model import *
net=Net()
exec(open('train.py').read().split("print(t.cuda")[1].split('pool=audit')[0].split('flush=True)\n',1)[1])
net.restore(sys.argv[1])
idx=sys.argv[2]
step=float(sys.argv[3])

P=tensor(np.vstack([np.loadtxt(sys.argv[1]+'.dense')[:,:5],np.loadtxt('a5.dense')[:256,:5],np.loadtxt('a3.dense')[:256,:5]]))
cuts=np.loadtxt('a9.csv',delimiter=',')[:128,:5]
f=np.ones((256,5));f[:,0]=17;f[:,1]=8;f[:,4]=np.linspace(.025,.25,256)
P=t.cat([P,tensor(np.loadtxt('a16.local')[:,:5]),tensor(np.loadtxt('a15.dense')[:256,:5]),tensor(np.loadtxt('a13.dense')[:256,:5]),tensor(np.loadtxt('a13.csv',delimiter=',')[:128,:5]),tensor(cuts),tensor(f),tensor(np.loadtxt('a9.dense')[:256,:5])])
anchor=field(P)
terminal=t.cartesian_prod(tensor(range(20)),tensor(np.linspace(0,1,25)),tensor([0,.1,.25,.5,1,1.5,2]))
j,v,d=terminal.T
ones=t.ones_like(j)
tx,tz,ts,tw=field(t.stack([17*ones,j,ones*(1-X[17])/(X[18]-X[17]),v,d],1)).T[:4]
def objective():
    return (tw+net(tx,tz,ts)).max()
init=objective().detach()
opt=t.optim.Adam([{'params':net.f[:4].parameters(),'lr':.0018},{'params':net.f[4].parameters(),'lr':.00003}])
sched=t.optim.lr_scheduler.CosineAnnealingLR(opt,20000)
best=None
fixed_mult=t.zeros(len(P),device=device)
for it in range(20000):
    if it%200==0:
        mine=active(net,6)
        anchor=field(t.cat([P,mine]))
        mult=t.cat([fixed_mult,t.zeros(len(mine),device=device)])
    L=t.cat([anchor,field(batch(12288)),field(batch(24576)[:6144])])
    R=residual(net,L)
    violation=t.relu((R+.00125)*1e3)
    v=objective()
    loss=350*t.relu(v-init+step)*(1 if it<17200 else 0.02)+5*violation.max()**2+200*(violation**2).mean()+(mult*violation[:len(anchor)]).mean()
    if it%100==99:
        print(idx,it,float(v.detach()),R.max().item(),flush=True)
        mult=(mult+violation[:len(anchor)].detach()).clamp(max=100)
        fixed_mult=mult[:len(P)]
    if it%10==0 and R.max().item()<-.00114 and (not best or v.item()<best[0]):
        best=(v.item(),{k:v.detach().clone() for k,v in net.state_dict().items()})
    opt.zero_grad()
    loss.backward()
    t.nn.utils.clip_grad_norm_(net.parameters(),5)
    opt.step();sched.step()
if best:net.load_state_dict(best[1])
audit(idx)
