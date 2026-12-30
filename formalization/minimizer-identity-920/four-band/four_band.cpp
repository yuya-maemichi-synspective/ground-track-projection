// Integer phase cover for the four-mode truncation.
#ifdef NDEBUG
#error "Assertions are required"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <unordered_map>
using namespace std;
using I=int64_t;
using Quad=array<int,4>;
constexpr int M=256, A=48;
constexpr I D=I(1)<<30;
constexpr I cutoff=(270943*D+9999999)/10000000 + D/4096 + D/512;
constexpr I inf=100*D;
struct Pair {I val[A],low;};
Pair edges[M+1][M+1];
I single[M+1], charge[M];
unordered_map<I,I> memo;
I visits=0, leaves=0, cell_count=0, ordered_skips=0, worst=inf;
I depths[9]={}, loose=0, scans=0;

void load(){
    int m,a;
    I d;
    cin>>m>>a>>d;
    assert(cin && m==M && a==A && d==D);
    for(I &x:charge){cin>>x;assert(x>=0 && x<D);}
    for(I &x:single){cin>>x;assert(x>=-D && x<=D);}
    for(int i=0;i<=M;++i) for(int j=i;j<=M;++j){
        Pair &p=edges[i][j];
        p.low=inf;
        for(int k=0;k<=A/2;++k){
            I x;
            cin>>x;
            assert(cin && x>=-D && x<=D);
            p.val[k]=x;
            if(k) p.val[A-k]=x;
            p.low=min(p.low,x);
        }
    }
}

// Exact least sum on the angular mesh. Rotate to longitude zero and reflect.
I mesh(Quad q){
    ++scans;
    auto [i,j,k,l]=q;
    const Pair &p=edges[i][j], &r=edges[i][k], &t=edges[i][l];
    const Pair &u=edges[j][k], &v=edges[j][l], &w=edges[k][l];
    I best=inf;
    for(int a=0;a<=A/2;++a){
        I fixed[A], low=inf;
        for(int c=0;c<A;++c){
            fixed[c]=t.val[c]+v.val[abs(a-c)];
            low=min(low,fixed[c]);
        }
        for(int b=0;b<A;++b){
            I base=p.val[a]+r.val[b]+u.val[abs(a-b)];
            if(base+low+w.low>=best) continue;
            I m=inf;
            for(int c=0;c<A;++c) m=min(m,fixed[c]+w.val[abs(b-c)]);
            best=min(best,base+m);
        }
    }
    return best+single[i]+single[j]+single[k]+single[l];
}

I vertex(Quad q,I need){
    sort(q.begin(),q.end());
    I key=0, bound=0;
    for(int j=0;j<4;++j){
        key=key*(M+1)+q[j];
        bound+=single[q[j]];
        for(int i=0;i<j;++i) bound+=edges[q[i]][q[j]].low;
    }
    if(bound>need){++loose;return bound;}
    auto [it,added]=memo.emplace(key,0);
    if(added) it->second=mesh(q);
    return it->second;
}

I multiplicity(Quad q,int width){
    I total=1;
    for(int i=0;i<4;){
        int j=i+1;
        while(j<4 && q[j]==q[i]) ++j;
        I comb=1;
        for(int n=1;n<=j-i;++n) comb=comb*(width+n-1)/n;
        total*=comb;
        i=j;
    }
    return total;
}

Quad corner(Quad q,int width,int mask){
    for(int j=0;j<4;++j) if(mask&(1<<j)) q[j]+=width;
    return q;
}

void visit(Quad q,int width,int depth){
    if(!is_sorted(q.begin(),q.end())){++ordered_skips;return;}
    ++visits;
    I loss=0;
    for(int i:q) loss+=I(width)*width*(*max_element(charge+i,charge+i+width));
    I level=inf;
    for(int mask=0;mask<16;++mask){
        I z=vertex(corner(q,width,mask),cutoff+loss);
        level=min(level,z-loss);
        if(level<=cutoff) break;
    }
    if(level>cutoff){
        ++leaves;
        ++depths[depth];
        cell_count+=multiplicity(q,width);
        worst=min(worst,level);
        return;
    }
    if(width==1){
        cerr<<"UNRESOLVED";
        for(int i:q) cerr<<" "<<i;
        cerr<<" trial level "<<level<<" cutoff "<<cutoff<<endl;
        exit(1);
    }
    for(int mask=0;mask<16;++mask)
        visit(corner(q,width/2,mask),width/2,depth+1);
}

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    load();
#ifdef TEST_VERTICES
    Quad q;
    while(cin>>q[0]>>q[1]>>q[2]>>q[3]){
        for(int x:q) assert(x>=0 && x<=M);
        cout<<vertex(q,inf)<<'\n';
    }
#else
    visit({0,0,0,0},M,0);
    assert(cell_count==I(M)*(M+1)*(M+2)*(M+3)/24);
    assert(worst>cutoff && worst<inf);
    cout<<"visits "<<visits<<" leaves "<<leaves<<" order prunes "<<ordered_skips<<'\n';
    cout<<"leaves by depth";
    for(I n:depths) cout<<" "<<n;
    cout<<"\nelementary ordered quadruples "<<cell_count<<" unresolved 0\n";
    cout<<"separate minima "<<loose<<" unique angular scans "<<scans<<'\n';
    cout<<"cutoff "<<cutoff<<"\nLOWER "<<worst<<'\n';
#endif
}
