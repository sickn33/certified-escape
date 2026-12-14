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
assert t.cuda.is_available()
P=t.cat([P,tensor(np.loadtxt('a17.dense')[:256,:5]),tensor(np.loadtxt('a17.csv',delimiter=',')[:128,:5])])
def interfaces():
    # Keep one-sided derivatives distinct. Enumerate faces even where the samples look benign.
    p=t.cartesian_prod(tensor(range(18)),tensor(range(20)),tensor(range(4)),tensor(range(3)))
    i,j,side,k=p.T
    a=t.where(side<2,side,rand(len(i)))
    v=t.where(side>=2,side-2,rand(len(i)))
    d=t.where(k<1,rand(len(i)),t.where(k==1,t.ones_like(i),1+rand(len(i))))
    p=t.stack([i,j,a,v,d],1)
    for it in range(9):
        for coord in [2,3,4]:
            c=p[:,coord]
            shift=t.full_like(c,.25/2**it)
            if coord==2:shift[side<2]=0
            if coord==3:shift[side>=2]=0
            q=p[:,None,:].repeat(1,3,1)
            q[:,:,coord]=(c[:,None]+shift[:,None]*tensor([-1,0,1])).clamp(0,2 if coord==4 else 1)
            score=residual(net,field(q.flatten(0,1))).detach().reshape(-1,3)
            p=q[t.arange(len(p),device=device),score.argmax(1)]
    return p
anchor=field(P)
terminal=t.cartesian_prod(tensor(range(20)),tensor(np.linspace(0,1,25)),tensor([0,.1,.25,.4,.5,.55,.60,.625,.65,.675,.70,.725,.75,.80,.85,.9,1,1.08,1.25,1.5,1.75,2]))
j,v,d=terminal.T
ones=t.ones_like(j)
base=field(t.stack([17*ones,j,ones*(1-X[17])/(X[18]-X[17]),v,d],1))
@t.no_grad()
def trace_cuts():
    # Retain local maxima and the two sides of the hinge, including tail masses.
    z0=t.cartesian_prod(tensor(range(20)),tensor([.1,.5,.9]),tensor([0,.1,.4,.7,1.,1.25,1.6,1.9,2.]))
    def cost(p):
        j,v,d=p.T
        one=t.ones_like(j)
        L=field(t.stack([17*one,j,one*(1-X[17])/(X[18]-X[17]),v,d],1))
        return L[:,3]+net.f(L[:,:3]).flatten(),L
    for it in range(10):
        for k in (1,2):
            q=z0[:,None,:].repeat(1,3,1)
            q[:,:,k]=(q[:,:,k]+(.20/2**it)*tensor([-1,0,1])).clamp(0,k)
            val,_=cost(q.flatten(0,1))
            z0=q[t.arange(len(q),device=device),val.reshape(-1,3).argmax(1)]
    return t.cat([base,cost(z0)[1]])
trace_pts=trace_cuts()
def objective():
    return (trace_pts[:,3]+net.f(trace_pts[:,:3]).flatten()).max()
init=objective().detach()
opt=t.optim.Adam([{'params':net.f[:4].parameters(),'lr':.0035},{'params':net.f[4].parameters(),'lr':.00006}])
sched=t.optim.lr_scheduler.CosineAnnealingLR(opt,25600)
best=None
fixed_mult=t.zeros(len(P),device=device)
for it in range(25600):
    if it%160==0:
        trace_pts=trace_cuts()
        mine=t.cat([active(net,6),interfaces()])
        anchor=field(t.cat([P,mine]))
        mult=t.cat([fixed_mult,t.zeros(len(mine),device=device)])
    L=t.cat([anchor,field(batch(12288)),field(batch(36864)[:9216])])
    R=residual(net,L)
    violation=t.relu((R+.00125)*1e3)
    v=objective()
    loss=350*t.relu(v-init+step)*(1 if it<22000 else 0.02)+5*violation.max()**2+200*(violation**2).mean()+(mult*violation[:len(anchor)]).mean()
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
