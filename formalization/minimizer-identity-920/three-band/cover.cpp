// Independent cover. All arithmetic after loading the table is integral.
#include <algorithm>
#ifdef NDEBUG
#error "Assertions must be enabled"
#endif
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>

#include <cstdlib>
using namespace std;
using I = int64_t;
using Wide = __int128;
constexpr I Q=I(1)<<40, B=I(1)<<30;
constexpr int M=1024, A=216, N=40;
constexpr I reference_ceiling=(270943*B+9999999)/10000000;
constexpr I target=reference_ceiling+(B>>14);
constexpr I extra=B>>16;
I T2,angular,reserve_s;
int ilo,ihi,jlo,jhi;
struct Mode {I l,r,c,k;};
struct Node {I z,t,f,f2,m,single; Mode a[N];};
Node node[M+1];
I cost[M],co[N][A/2+1];
struct Edge {I val[A], low;};
unique_ptr<Edge> cache[M+1][M+1];
I pairs=0, meshes=0, cuts=0;
I mul(I x,I y){return I(Wide(x)*y/Q);}
Edge const& edge(int i,int j){
    if(i>j) swap(i,j);
    auto &ptr=cache[i][j];
    if(ptr) return *ptr;
    ++pairs;
    ptr=make_unique<Edge>();
    Edge &e=*ptr;
    auto &u=node[i]; auto &v=node[j];
    // Q-scale factors, then B-scale Fourier coefficients and cosines.
    I step=min(Q,I(Wide(u.z)*Q/v.z)), power=Q;
    I dp=(j-i)*(Q/M);
    I middle=(v.f2-u.f2)-mul(u.t+v.t,v.f-u.f)+mul(mul(u.t,v.t),dp);
    I base=(T2+mul(u.t,v.t)-2*middle-mul(u.m,v.m))/8;
    I dot[A/2+1]={},sumG=0;
    for(int k=0;k<N;k++){
        auto p=u.a[k], q=v.a[k];
        power=mul(power,step);
        I G=mul(power,p.l+dp+q.r)-mul(p.c,q.k);
        sumG+=G+6000;
        I b=G/(4*(k+1)*(k+1)*(Q/B));
        for(int a=0;a<=A/2;a++) dot[a]+=b*co[k][a];
    }
    assert(sumG>=0);
    // Per-edge interpolation loss for longitude triangles.
    I charge=I((Wide(sumG)*angular+Q-1)/Q);
    e.low=numeric_limits<I>::max();
    for(int a=0;a<=A/2;a++){
        I val=(base-charge)/(Q/B)+dot[a]/B-128;
        e.low=min(e.low,val);
        e.val[a]=val;
        if(a) e.val[A-a]=val;
    }
    return e;
}
I vertex(int i,int j,int k,bool inner,I need){
    const Edge &p=edge(i,j), &q=edge(i,k), &r=edge(j,k);
    I z=(node[i].single+node[j].single+node[k].single)/(Q/B)-2;
    I loose=z+p.low+q.low+r.low;
#ifndef PROBE_VERTICES
    if(loose>need){++cuts;return loose;}
#else
    (void)loose;
#endif
    ++meshes;
    I best=numeric_limits<I>::max();
    for(int a=0;a<=A/2;a++){
        I offset=p.val[a]+z;
        if(offset+q.low+r.low>=best) continue;
        I m=numeric_limits<I>::max()/2;
        int stop=A, start=A;
        if(inner && jlo<a && a<jhi){
            stop=A-jhi+1;
            start=A-jlo;
        }
        for(int b=0;b<stop;b++) m=min(m,q.val[b]+r.val[abs(a-b)]);
        for(int b=start;b<A;b++) m=min(m,q.val[b]+r.val[abs(a-b)]);
        best=min(best,offset+m);
        if(best<=need) return best; // only used to reject a box
    }
    return best;
}
struct Stats {
    I leaves=0,volume=0,worst=numeric_limits<I>::max();
    I at[11]={};
} stats[2];
I boxes=0, skipped=0;
void visit(int i,int j,int k,int w,int depth){
    // Order pertains to phase cells. Vertex corners keep their labels.
    if(i>j || j>k){++skipped;return;}
    ++boxes;
    bool inner=(ilo<=i && k+w<=ihi);
    I loss=reserve_s;
    for(int t:{i,j,k}) loss+=I(w)*w*(*max_element(cost+t,cost+t+w));
    I need=target+extra+loss;
    bool ok=true;
    I floor=numeric_limits<I>::max();
    for(int mask=0;mask<8;mask++){
        I z=vertex(i+((mask&1)?w:0),j+((mask&2)?w:0),k+((mask&4)?w:0),inner,need);
        floor=min(floor,z);
        if(z<=need){ok=false;break;}
    }
    if(ok){
        Stats &s=stats[inner];
        ++s.leaves;
        ++s.at[depth];
        s.worst=min(s.worst,floor-loss);
        // Number of nondecreasing triples of elementary phase-cell indices.
        if(i==k) s.volume+=I(w)*(w+1)*(w+2)/6;
        else if(i==j || j==k) s.volume+=I(w)*w*(w+1)/2;
        else s.volume+=I(w)*w*w;
        return;
    }
    if(w==1){
        cerr<<"UNRESOLVED "<<i<<" "<<j<<" "<<k<<" inner="<<inner
            <<" difference from target in units "<<floor-loss-target<<endl;
        exit(1);
    }
    int h=w/2;
    for(int x:{i,i+h}) for(int y:{j,j+h}) for(int z:{k,k+h})
        visit(x,y,z,h,depth+1);
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int m,a,n;
    cin>>m>>a>>n>>ilo>>ihi>>jlo>>jhi>>T2>>angular>>reserve_s;
    assert(cin && m==M && a==A && n==N);
    assert(0<ilo && ilo<ihi && ihi<M && 0<jlo && jlo<jhi && jhi<A/2);
    for(I &c:cost){cin>>c;assert(c>0 && c<B);}
    for(Node &u:node){
        cin>>u.z>>u.t>>u.f>>u.f2>>u.m>>u.single;
        assert(u.z>Q/28 && u.z<=Q+2);
        for(auto &p:u.a) cin>>p.l>>p.r>>p.c>>p.k;
    }
    for(auto &row:co) for(auto &v:row) cin>>v;
    assert(cin);
#ifdef PROBE_VERTICES
    // Diagnostic mode reads vertex indices and computes the full scan.
    int i,j,k,in;
    while(cin>>i>>j>>k>>in){
        assert(i>=0 && i<=M && j>=0 && j<=M && k>=0 && k<=M);
        cout<<vertex(i,j,k,in,-100*B)<<endl;
    }
    return 0;
#endif
    visit(0,0,0,M,0);
    I worst=min(stats[0].worst,stats[1].worst);
    for(int type:{0,1}){
        const Stats &s=stats[type];
        cout<<(type?"restricted":"full")<<" leaves="<<s.leaves
            <<" elementary triples="<<s.volume<<" lower="<<s.worst<<"/2^30"<<endl;
        cout<<"leaves by depth 0..10:";
        for(I v:s.at) cout<<" "<<v;
        cout<<endl;
    }
    assert(stats[0].volume+stats[1].volume==I(M)*(M+1)*(M+2)/6);
    assert(worst>target+extra);
    cout<<"visits="<<boxes<<" order prunes="<<skipped<<" edges="<<pairs
        <<" separate minima="<<cuts<<" angular scans="<<meshes<<endl;
    cout<<"ceil target="<<target<<"/2^30 lower="<<worst<<"/2^30 surplus>="
        <<worst-target<<"/2^30 unresolved=0"<<endl;
}
