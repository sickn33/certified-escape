from model import *
tag=sys.argv[1]
net=Net();net.restore(tag)
P=tensor(np.loadtxt(tag+'.seed',ndmin=2)).repeat(4096,1)
P[:,2:]+=(t.rand_like(P[:,2:])-.5)*.24
P[:,2:]=P[:,2:].clamp(0,1)
for it in range(25):
 for j in [2,3,4]:
    tests=[]
    for sign in [0,-1,1]:
        v=P.clone()
        v[:,j]=(v[:,j]+sign*(.04/2**it)).clamp(0,1);tests.append(v)
    tests=t.stack(tests,dim=1)
    r=residual(net,field(tests.flatten(0,1))).detach().reshape(-1,3)
    P=tests[t.arange(len(P),device=device),r.argmax(1)]
r=residual(net,field(P)).detach()
top=r.argsort(descending=True)[:256]
print('local',tag,r.max().item(),P[top[0]].tolist())
np.savetxt(tag+'.local',t.cat([P[top],r[top,None]],1).cpu().numpy())
