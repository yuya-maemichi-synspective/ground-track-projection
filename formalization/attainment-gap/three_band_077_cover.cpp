// Directed interval evaluations at lattice vertices and interpolation over closed cells.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using std::array;
using std::vector;
using i64 = int64_t;
constexpr int J=2048,M=64,N=20;
constexpr i64 BS=1LL<<30, CS=1LL<<20;
constexpr double PI_UP=3.141592653589794;
struct I { double l,h; I(double a=0):l(a),h(a){} I(double a,double b):l(a),h(b){} };
static_assert(sizeof(I)==16 && std::numeric_limits<double>::is_iec559);
void require(bool test){ if(!test) throw std::runtime_error("certificate assertion"); }
double down(double x){return std::nextafter(x,-std::numeric_limits<double>::infinity());}
double up(double x){return std::nextafter(x,std::numeric_limits<double>::infinity());}
I operator+(I a,I b){return {down(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {down(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
    array<double,4> x{a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
    return {down(*std::min_element(x.begin(),x.end())),up(*std::max_element(x.begin(),x.end()))};
}
I operator/(I a,I b){require(b.l>0);return a*I(down(1/b.h),up(1/b.l));}
I square(I x){
    double a=x.l*x.l,b=x.h*x.h;
    return {x.l<=0 && x.h>=0?0:down(std::min(a,b)),up(std::max(a,b))};
}
I unit(I x){require(x.h>=0 && x.l<=1); return {std::max(0.,x.l),std::min(1.,x.h)};}
template<class T> void read(std::ifstream &s,T &a){s.read(reinterpret_cast<char*>(&a),sizeof(a));require(s.good());}

array<I,J+1> t,w,ep,em;
I mercator;
array<int32_t,2*M> cosine;
const I phase_step=I(PI_UP)/J;
struct Mode{
    I inv_gram;
    array<I,J+1> left,cap;
};
array<Mode,N> modes;
// Exact moments of the linear interpolants, enclosed at each grid cut.
array<I,J+1> t1,t2,h1,h2,th,absolute_mean;
array<i64,J+1> single;
i64 common_constant;
i64 lower_units(I x){
    require(x.l>-32 && x.h<32);
    return static_cast<i64>(std::floor(x.l*BS));
}

void prepare(){
    for(int n=1;n<=N;++n){
        auto &mode=modes[n-1];
        I step_error=(2*n*square(phase_step)+square(square(2*n*phase_step))/2880)/J;
        for(int i=1;i<=J;++i){
            I ratio=unit(ep[i-1]*em[i]);
            I a=1;
            for(int m=0;m<n;++m) a=unit(a*ratio);
            I a2=unit(square(a));
            I mass=(1+4*a+a2)/(6*J)+I(-step_error.h,step_error.h);
            mode.left[i]=unit(a2*mode.left[i-1]+mass);
        }
        mode.inv_gram=I(1)/mode.left[J];
        for(int i=0;i<=J;++i){
            I ratio=unit(ep[i]*em[J]),a=1;
            for(int m=0;m<n;++m) a=unit(a*ratio);
            mode.cap[i]=a*(mode.left[i]+double(J-i)/J);
        }
    }
    for(int i=1;i<=J;++i){
        I a=t[i-1],b=t[i],c=w[i-1]-.25*a,d=w[i]-.25*b;
        t1[i]=t1[i-1]+(a+b)/(2*J);
        t2[i]=t2[i-1]+(square(a)+a*b+square(b))/(3*J);
        h1[i]=h1[i-1]+(c+d)/(2*J);
        h2[i]=h2[i-1]+(square(c)+c*d+square(d))/(3*J);
        th[i]=th[i-1]+(2*a*c+a*d+b*c+2*b*d)/(6*J);
    }
    common_constant=lower_units(h2[J]-square(h1[J])-mercator-16*square(phase_step));
    for(int i=0;i<=J;++i){
        I ti=t[i];
        I mean=t1[J]-2*t1[i]+ti*(double(2*i-J)/J);
        absolute_mean[i]=mean;
        I var=t2[J]-2*ti*t1[J]+square(ti)-square(mean);
        I cov=th[J]-2*th[i]-ti*(h1[J]-2*h1[i])-h1[J]*mean;
        I term=var/16+cov/2;
        for(int n=1;n<=N;++n){
            auto &mode=modes[n-1];
            I diag=mode.left[i]+mode.left[J-i]-square(mode.cap[i])*mode.inv_gram;
            term=term+diag/(8*n*n);
        }
        single[i]=lower_units(term);
    }
}

constexpr array<int,4> grids{16,32,64,128};
struct Pair{
    i64 constant;
    array<i64,2*M> values;
    array<i64,4> losses,min_node;
    Pair(int i,int j){
        I ti=t[i],tj=t[j],sum=ti+tj,product=ti*tj;
        I whole=t2[J]-sum*t1[J]+product;
        I middle=t2[j]-t2[i]-sum*(t1[j]-t1[i])+product*(double(j-i)/J);
        I cov=whole-2*middle-absolute_mean[i]*absolute_mean[j];
        I error=0,curvature=0,ratio=unit(ep[i]*em[j]),power=1;
        array<i64,N> coeff{};
        for(int n=1;n<=N;++n){
            const auto &m=modes[n-1];
            power=unit(power*ratio);
            I gram=power*(m.left[i]+double(j-i)/J+m.left[J-j])-m.cap[i]*m.cap[j]*m.inv_gram;
            I b=gram/(4*n*n);
            i64 k=std::llround((b.l+b.h)*(.5*BS));
            require(std::abs(k)<BS);
            coeff[n-1]=k;
            I diff=b-I(double(k)/BS);
            error=error+std::max(-diff.l,diff.h)+I(double(std::abs(k))/BS)*(2./CS);
            curvature=curvature+I(std::max(-b.l,b.h))*(n*n);
        }
        constant=lower_units(cov/8-error);
        for(int a=0;a<2*M;++a){
            i64 sum_prod=0;
            for(int n=1;n<=N;++n) sum_prod+=coeff[n-1]*cosine[(a*n)%(2*M)];
            // Floor division, including negative dot products.
            values[a]=sum_prod/CS-(sum_prod%CS<0);
        }
        for(int g=0;g<4;++g){
            const int count=grids[g],stride=2*M/count;
            losses[g]=static_cast<i64>(std::ceil((BS*curvature*square(I(2*PI_UP)/count)/8).h));
            i64 minimum=values[0];
            for(int k=stride;k<2*M;k+=stride) minimum=std::min(minimum,values[k]);
            min_node[g]=minimum;
        }
    }
};

using Triple=array<int,3>;
struct Cover{
    std::unordered_map<int,Pair> pairs;
    std::unordered_map<i64,i64> cache;
    i64 leaves=0,skips=0,splits=0,vertices=0,angular=0,independent=0;
    i64 least=std::numeric_limits<i64>::max();
    I slab_loss;
    explicit Cover(int width):slab_loss(1200*square(I(width)/10000)/8){}
    const Pair& pair(int i,int j){
        return pairs.try_emplace(i*(J+1)+j,i,j).first->second;
    }
    i64 vertex(Triple index){
        std::sort(index.begin(),index.end());
        auto [i,j,k]=index;
        i64 key=(i64(i)*(J+1)+j)*(J+1)+k;
        auto old=cache.find(key);
        if(old!=cache.end()) return old->second;
        ++vertices;
        const Pair &a=pair(i,j),&b=pair(i,k),&c=pair(j,k);
        i64 base=common_constant+single[i]+single[j]+single[k]+a.constant+b.constant+c.constant;
        // First try the sum of three separate one-variable minima.
        i64 bound=base;
        for(const Pair *p:{&a,&b,&c}) bound+=p->min_node.back()-p->losses.back();
        if(bound>BS/80) ++independent;
        else{
            for(int g=0;g<4;++g){
                int grid=grids[g],stride=2*M/grid;
                i64 best=std::numeric_limits<i64>::max();
                for(int x=0;x<2*M;x+=stride){
                    for(int y=0;y<2*M;y+=stride){
                        int diff=(x-y+2*M)%(2*M);
                        best=std::min(best,a.values[x]+b.values[y]+c.values[diff]);
                    }
                }
                angular+=grid*grid;
                i64 loss=a.losses[g]+b.losses[g]+2*c.losses[g];
                bound=std::max(bound,base+best-loss);
                if(bound>BS/(g==0?64:g==1?160:512)) break;
            }
        }
        cache.emplace(key,bound);
        return bound;
    }
    void cover(Triple low,Triple high){
        if(low[0]>high[1] || low[1]>high[2] || low[0]>high[2]){++skips;return;}
        Triple width;
        for(int d=0;d<3;++d) width[d]=high[d]-low[d];
        int axis=std::max_element(width.begin(),width.end())-width.begin();
        if(width[axis]<=J/8){
            int sum_widths=0;
            for(int h:width) sum_widths+=h*h;
            I penalty=slab_loss+80*square(phase_step)*sum_widths/8;
            i64 loss=static_cast<i64>(std::ceil((BS*penalty).h));
            i64 minimum=std::numeric_limits<i64>::max();
            for(int mask=0;mask<8;++mask){
                Triple point;
                for(int d=0;d<3;++d) point[d]=(mask&(1<<d))?high[d]:low[d];
                minimum=std::min(minimum,vertex(point)-loss);
                if(minimum<=BS/1024) break;
            }
            if(minimum>BS/1024){++leaves;least=std::min(least,minimum);return;}
            if(width[axis]==1) throw std::runtime_error("unresolved phase box");
        }
        ++splits;
        int mid=(low[axis]+high[axis])/2;
        Triple end=high,start=low;
        end[axis]=mid;start[axis]=mid;
        cover(low,end);cover(start,high);
    }
};

int main(int argc,char**argv){
    try{
        require(argc==5);
        std::ifstream common(argv[1],std::ios::binary),data(argv[2],std::ios::binary);
        read(common,cosine);read(data,t);read(data,w);read(data,ep);read(data,em);read(data,mercator);
        prepare();
        Cover proof(std::atoi(argv[4]));
        proof.cover({0,0,0},{J,J,J});
        require(proof.leaves+proof.skips==proof.splits+1);
        std::printf("s=%s/10000 max_step=%s/10000 leaves=%lld skipped=%lld vertices=%lld independent=%lld angular_cells=%lld min_units=%lld/2^30 unresolved=0\n",
            argv[3],argv[4],(long long)proof.leaves,(long long)proof.skips,(long long)proof.vertices,
            (long long)proof.independent,(long long)proof.angular,(long long)proof.least);
        return 0;
    }catch(const std::exception&e){ std::fprintf(stderr,"%s\nFAIL\n",e.what());return 1;}
}
