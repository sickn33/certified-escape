from model import *
net=Net();net.restore(sys.argv[1])
# Every cell including one-sided corners and both mass formulas at the seam.
sets=[]
for i in range(0,18,2):
  rows=t.cartesian_prod(*[tensor(a) for a in [range(i,i+2),range(20),np.linspace(0,1,25),np.linspace(0,1,25),[0,.01,.1,.25,.5,.75,.9,1,1.001,1.1,1.5,2]]])
  vals=[]
  for chunk in rows.split(32768):vals.append(residual(net,field(chunk)).detach())
  vals=t.cat(vals).reshape(40,-1)
  sets.append(rows.reshape(40,-1,5)[t.arange(40,device=device)[:,None],vals.topk(16,dim=1).indices].reshape(-1,5))
P=t.cat(sets)
for it in range(15):
 for j in [2,3,4]:
    tests=[]
    for sign in [0,-1,1]:
        v=P.clone()
        v[:,j]=(v[:,j]+sign*(.04/2**it)).clamp(0,2 if j==4 else 1);tests.append(v)
    tests=t.stack(tests,dim=1)
    r=residual(net,field(tests.flatten(0,1))).detach().reshape(-1,3)
    P=tests[t.arange(len(P),device=device),r.argmax(1)]
L=field(P);r=residual(net,L).detach()
ord=r.argsort(descending=True)
print(r.max().item(),(r>-.001).sum().item(),P[ord[0]].tolist(),flush=True)
np.savetxt(sys.argv[1]+'.dense',t.cat([P,L,r[:,None]],1)[ord].cpu().numpy())
