"""Optional work sharing for the largest MPFR sweeps. The serial traversal is the reference.

Run this script with an outer clearance archive and a worker count. It recompiles
the original tests, changes only the traversal of dual.cpp, then requires exact
integer agreement at each cell and mode. No training software is used.
"""
from pathlib import Path
import os,hashlib,subprocess,sys,time,json
if not __debug__:raise RuntimeError('Assertions required')
def sha(name):return hashlib.sha256(Path(name).read_bytes()).hexdigest()
DRIVER=r"""
#include <thread>
#include <atomic>
#include <utility>
static void require(bool test) { if (!test) abort(); }
struct Work {int index; Box box;};
struct Result {
  long long count=0,implied=0,forks=0;
  bool ok=false;
  vector<Box> pending;
};
int main(int argc,char**argv){
 if(argc!=6 || !mpfr_buildopt_tls_p())return 2;
 int i0=atoi(argv[1]),i1=atoi(argv[2]),workers=atoi(argv[4]),quota=atoi(argv[5]);
 if(workers<1 || workers>32 || i0<0 || i1>18 || i0>=i1 || quota<1 || quota>65536)return 2;
 readnet(argv[3]);
 if(zero)return 2;
 limit=-HI('/',1,1000);
 int n,m;double span,bl,bh,cl,ch;
 if(!(cin>>n>>m>>span>>bl>>bh>>cl>>ch)||n!=18||m!=20)return 2;
 vector<double>x(n+1),z(m+1),u((2*n+1)*(2*m+1)),h(u.size());
 for(auto p:{&x,&z,&u,&h})for(auto&v:*p)if(!(cin>>v)||!isfinite(v))return 2;
 using LL=long long;
 const int size=n*m*4;
 vector<LL> cnt(size),dc(size),forks(size),live(size);
 vector<Work> frontier;
 vector<Check> initial(n*m);
 for(int i=i0;i<i1;i++)for(int j=0;j<m;j++){
   const int key=i*m+j;
   Check& ck=initial[key];
   ck.base=make(u,i,j,2*m+1);ck.diff=make(h,i,j,2*m+1);
   for(int k=0;k<3;k++)for(int l=0;l<3;l++)ck.diff.p[k][l]=ck.diff.p[k][l]-ck.base.p[k][l];
   ck.x0=x[i];ck.z0=z[j];ck.dx=I(x[i+1])-x[i];ck.dz=I(z[j+1])-z[j];ck.span=span;ck.acc=I(bl,bh);ck.exh=I(cl,ch);
   for(int mode=0;mode<4;mode++){
     int id=key*4+mode;
     frontier.push_back({id,{-1,1,-1,1,0,1,0}});live[id]=1;
   }
 }
 require(frontier.size()==static_cast<size_t>(80*(i1-i0)));
 LL total=0,rounds=0;
 while(!frontier.empty()){
   rounds++;
   vector<Result> results(frontier.size());
   atomic<size_t> next{0};
   auto worker=[&](){
     while(true){
       size_t k=next.fetch_add(1);
       if(k>=frontier.size())break;
       const auto& job=frontier[k];
       auto& res=results[k];
       int key=job.index/4;
       Check ck=initial[key];
       dominated_boxes=0;
       res.pending.push_back(job.box);
       res.ok=ck.traverse(key/m,key%m,job.index%4,res.pending,quota,res.forks);
       res.count=ck.count;res.implied=dominated_boxes;
     }
   };
   vector<thread> threads;
   for(int j=0;j<workers;j++)threads.emplace_back(worker);
   for(auto& th:threads)th.join();
   vector<Work> todo;
   for(size_t k=0;k<frontier.size();k++){
       const auto& x=results[k];
       const int id=frontier[k].index;
       if(!x.ok)return 4;
       require(x.count>=1 && x.count<=quota && x.implied>=0 && x.implied<=x.count);
       require(x.count==quota || x.pending.empty());
       require(1+2*x.forks==x.count+static_cast<LL>(x.pending.size()));
       cnt[id]+=x.count;dc[id]+=x.implied;forks[id]+=x.forks;
       total+=x.count;
       require(live[id]>0);--live[id];
       for(const Box& box:x.pending){todo.push_back({id,box});++live[id];}
       require(1+2*forks[id]==cnt[id]+live[id]);
       require(cnt[id]<=30000000LL);
   }
   frontier.swap(todo);
   if(rounds%5==1 || frontier.empty())cout<<"WAVE "<<rounds<<" "<<total<<" "<<frontier.size()<<endl;
 }
 LL check=0;
 for(int k=i0*m*4;k<i1*m*4;k++){
   require(live[k]==0 && cnt[k]==2*forks[k]+1 && 2*dc[k]<=cnt[k]+1);
   if(k%4==0)require(cnt[k]+cnt[k+1]+cnt[k+2]+cnt[k+3]<=30000000LL);
   check+=cnt[k];
   cout<<"TREE "<<k/4<<" "<<k%4<<" "<<cnt[k]<<" "<<dc[k]<<"\n";
 }
 require(check==total);
 cout<<"CLOSED_TREES "<<i0<<" "<<i1<<" "<<total<<" "<<rounds<<endl;
 return 0;
}
"""
def generate():
    src=Path('dual.cpp').read_text()
    assert src.count('int main(int argc,char**argv){')==1
    src=src.split('int main(int argc,char**argv){')[0]
    assert src.startswith('#define CURVATURE') and 'thread_local Scratch' in Path('mp.h').read_text()
    def change(a,b):
        nonlocal src
        assert src.count(a)==1,a
        src=src.replace(a,b)
    change('long long dominated_boxes=0;','static thread_local long long dominated_boxes=0;')
    change('''bool verify(int i,int j,int mode){
   vector<Box> st={{-1,1,-1,1,0,1,0}};
   if(mode==2&&zero)st[0].d=1;
   while(!st.empty()){''','''bool traverse(int i,int j,int mode,vector<Box>& st,long long quota,long long& forks){
   while(!st.empty() && count<quota){''')
    change('st.push_back(besth);st.push_back(bestl);','st.push_back(besth);st.push_back(bestl);++forks;')
    assert src.count('st.pop_back()')==1 and src.count('st.push_back(')==2
    assert 'reuse=false;Box v=st.back();st.pop_back();I r=eval(v,mode);count++;' in src
    Path('waves.cpp').write_text(src+DRIVER)
def compile_here():
    generate()
    build=Path('build.sh').read_text()
    assert build.count('c++ -std=c++17')==1
    assert '-fno-fast-math' in build and '-ffp-contract=off' in build
    Path('threaded.sh').write_text(build.replace('c++ -std=c++17','c++ -pthread -std=c++17'))
    subprocess.run(['sh','threaded.sh','waves'],check=True)
    print('SHARED_DRIVER',sha(__file__),sha('waves.cpp'),flush=True)
def traverse(tag,workers,lo=0,hi=18,quota=2048):
    assert 0<=lo<hi<=18 and 1<=workers<=32 and 1<=quota<=65536
    argv=['./waves',str(lo),str(hi),tag+'.net',str(workers),str(quota)]
    records={}
    prev=0
    close=None
    with open('grid.in') as stream,subprocess.Popen(argv,stdin=stream,stdout=subprocess.PIPE,text=True) as proc:
        for line in proc.stdout:
            a=line.split()
            assert a and close is None
            if a[0]=='WAVE':
                assert not records and int(a[2])>prev and len(a)==4
                _,iteration,prev,remaining=map(int,['0']+a[1:])
                assert remaining>=0
                print(line.rstrip(),flush=True)
            elif a[0]=='TREE':
                k,m,c,d=map(int,a[1:])
                assert remaining==0 and 0<c and c%2==1 and 0<=2*d<=c+1
                assert (k,m) not in records
                records[k,m]=(c,d)
            elif a[0]=='CLOSED_TREES':
                close=list(map(int,a[1:]))
            else:raise AssertionError(a[:4])
        assert proc.wait()==0
    assert sorted(records)==[(k,m) for k in range(20*lo,20*hi) for m in range(4)]
    assert close==[lo,hi,sum(c for c,d in records.values()),iteration] and close[2]==prev
    return records
def compare(records,tag,lo=0,hi=18):
    expected={}
    for line in Path('results/'+tag+'.roots').read_text().splitlines():
        if not line.startswith('['):continue
        k,m,rc,total,msg=json.loads(line)
        if not 20*lo<=k<20*hi:continue
        assert rc==0 and (k,m) not in expected
        c=int(total.split()[3])
        assert total.split()==['TOTAL','0','18',str(c),'0']
        desc,implied=msg.splitlines()
        assert list(map(int,desc.split()))==[k//20,k%20,c,0]
        assert implied.split()[0]=='DOMINATED'
        expected[k,m]=(c,int(implied.split()[1]))
    assert len(records)==80*(hi-lo) and records==expected
    print('SHARED_COVERAGE',tag,len(records),sum(c for c,d in records.values()),sum(d for c,d in records.values()),flush=True)
def evaluate(tag,workers):
    compile_here()
    rec=traverse(tag,workers)
    compare(rec,tag)
    return [[i,j,sum(rec[20*i+j,m][0] for m in range(4)),0] for i in range(18) for j in range(20)]
if __name__=='__main__':
    import strict
    p=Path(sys.argv[1]).resolve();jobs=int(sys.argv[2])
    s=Path(str(p)+'.sha256').read_text().split()
    assert len(sys.argv)==3 and 1<=jobs<=32 and s==[sha(p),p.name]
    import tempfile
    with tempfile.TemporaryDirectory(prefix='shared-check-') as name:
        os.chdir(name)
        strict.go(p,s[0],jobs,True,shared=evaluate)

