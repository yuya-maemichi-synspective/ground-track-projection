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
constexpr int J=4096,M=512,N=24,R=4096,P=256;
constexpr i64 BS=1LL<<30, CS=1LL<<20;
constexpr double PI_UP=3.141592653589794, TARGET=1.0/131072;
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
array<i64,R+1> band;
array<int32_t,2*M> cosine;
// Integrated moments of the two native cap columns and their projections.
struct Mode {
    I gram,off,even_inv,odd_inv,gamma;
    array<I,J+1> left,diag,even,odd,north,south;
};
array<Mode,N> modes;
array<array<I,J+1>,3> zon1,zon2;
array<array<i64,P+1>,J+1> band_prefix;
I phase_step=I(PI_UP)/J;

void prepare(){
    for(int n=1;n<=N;n++){
        auto &m=modes[n-1];
        I d=phase_step;
        I x=2*n*d;
        I per_cell=(2*n*square(d)+square(square(x))/2880)/J;
        for(int i=1;i<=J;i++){
            I ratio=unit(ep[i-1]*em[i]);
            I a=1;
            for(int j=0;j<n;j++) a=unit(a*ratio);
            I a2=unit(square(a));
            I step=(1+4*a+a2)/(6*J)+I(-per_cell.h,per_cell.h);
            m.left[i]=unit(a2*m.left[i-1]+step);
        }
        m.gram=m.left[J];
        I edge=unit(em[J]*em[J]);
        I off=1;
        for(int j=0;j<n;j++) off=unit(off*edge);
        m.off=off;
        m.even_inv=I(1)/(2*(m.gram+off));
        m.odd_inv=I(1)/(2*(m.gram-off));
        m.gamma=(m.gram-off)/(8*n*n);
        for(int i=0;i<=J;i++){
            I l=m.left[i],r=m.left[J-i];
            I frac=double(i)/J;
            I rn=unit(ep[i]*em[J]),rs=unit(em[i]*em[J]);
            I an=1,as=1;
            for(int k=0;k<n;k++){an=unit(an*rn);as=unit(as*rs);}
            I cn=an*(l+(1-frac)),cs=as*(frac+r);
            m.even[i]=cn+cs; m.odd[i]=cn-cs;
            I pc=m.even[i]*m.even_inv,ps=m.odd[i]*m.odd_inv;
            m.north[i]=0-(pc+ps);m.south[i]=0-(pc-ps);
            m.diag[i]=l+r-square(m.even[i])*m.even_inv-square(m.odd[i])*m.odd_inv;
        }
    }
    for(int k=0;k<3;k++){
        double slope=(k-1)*.5;
        for(int i=1;i<=J;i++){
            I a=w[i-1]+slope*t[i-1],b=w[i]+slope*t[i];
            zon1[k][i]=zon1[k][i-1]+(a+b)/(2*J);
            zon2[k][i]=zon2[k][i-1]+(square(a)+a*b+square(b))/(3*J);
        }
    }
    for(int i=0;i<=J;i++){
        for(int k=0;k<P;k++){
            int l=k*(J/P),h=(k+1)*(J/P);
            double lower=std::min(unit(i>=l?ep[l]*em[i]:ep[i]*em[l]).l,
                                  unit(i>=h?ep[h]*em[i]:ep[i]*em[h]).l);
            int bin=std::clamp(int(lower*R),0,R);
            band_prefix[i][k+1]=band_prefix[i][k]+band[bin];
        }
    }
}

I zonal(int i,int j){
    array<int,4> edges{0,i,j,J};
    I sum=(t[i]+t[j])*.25;
    array<I,3> shift{sum,(t[j]-t[i])*.25,0-sum};
    I mean=0,second=0;
    for(int k=0;k<3;k++){
        int l=edges[k],r=edges[k+1];
        I mass=double(r-l)/J, c=shift[k];
        I first=zon1[k][r]-zon1[k][l];
        mean=mean+first+c*mass;
        second=second+zon2[k][r]-zon2[k][l]+2*c*first+square(c)*mass;
    }
    return second-square(mean)-16*square(phase_step)-mercator;
}

struct Defect {
    I offset,slope,imag,u2v2,uv2,inv1,inv2;
    I value(I x) const{
        I real=offset+slope*x;
        I sin2=1-square(x);
        I a2=u2v2+uv2*x;
        I den=square(1+I(0,up(std::sqrt(std::max(0.,a2.h)))))*inv1+inv2;
        return (square(real)+square(imag)*I(std::max(0.,sin2.l),std::max(0.,sin2.h)))/den;
    }
};
struct Vertex{
    i64 constant=0;
    array<i64,N> coeff{};
    double curv=0;
    array<Defect,2> defects;
    Vertex(int i,int j,I z){
        I base=z,err=0,second=0;
        I ratio=unit(ep[i]*em[j]),pow=1;
        for(int n=1;n<=N;n++){
            auto &m=modes[n-1]; pow=unit(pow*ratio);
            I inner=pow*(m.left[i]+double(j-i)/J+m.left[J-j])
                   -m.even[i]*m.even[j]*m.even_inv-m.odd[i]*m.odd[j]*m.odd_inv;
            I b=inner/(4*n*n);
            base=base+(m.diag[i]+m.diag[j])/(8*n*n);
            i64 k=std::llround((b.l+b.h)*(.5*BS));
            require(std::abs(k)<BS);
            coeff[n-1]=k;
            I dif=b-I(double(k)/BS);
            double e=std::max(-dif.l,dif.h);
            err=err+e+I(double(std::abs(k))/BS)*(2./CS);
            second=second+I(std::max(-b.l,b.h))*(n*n);
        }
        constant=static_cast<i64>(std::floor((base-err).l*BS));
        require(std::abs(constant)<4*BS);
        curv=second.h;
        for(int cap=0;cap<2;cap++){
            auto &a=cap?modes[0].south:modes[0].north;
            auto &b=cap?modes[1].south:modes[1].north;
            I u=a[i],v=a[j],l=square(u)-b[i],r=square(v)-b[j];
            defects[cap]={2*u*v,l+r,r-l,square(u)+square(v),2*u*v,
                          I(1)/modes[0].gamma,I(1)/modes[1].gamma};
        }
    }
    double angular(int cells,double band_lower) const{
        array<double,M+1> at;
        int stride=M/cells;
        for(int k=0;k<=M;k+=stride){
            i64 total=constant*CS;
            for(int n=1;n<=N;n++) total+=coeff[n-1]*cosine[(n*k)%(2*M)];
            at[k]=down(double(total)/double(BS*CS));
        }
        double loss=(I(curv)*square(I(PI_UP)/cells)/8).h;
        double best=std::numeric_limits<double>::infinity();
        for(int k=0;k<M;k+=stride){
            double plain=down(std::min(at[k],at[k+stride])-loss);
            // Cells already above the least lower bound cannot lower it.
            if(plain>=best) continue;
            I x{std::max(-1.,double(cosine[k+stride])/CS),
                std::min(1.,double(cosine[k]+2)/CS)};
            double gap=(I(plain)+defects[0].value(x)+defects[1].value(x)).l;
            best=std::min(best,std::max(band_lower,gap));
        }
        return best;
    }
};

struct Cover{
    double slab_loss;
    double least=1e10;
    i64 leaves=0,skips=0,splits=0,vertices=0,angles=0,band_only=0;
    std::unordered_map<int,double> cache;
    explicit Cover(int width):slab_loss((1100*square(I(width)/10000)/8).h){}
    double value(int i,int j){
        if(i>j)std::swap(i,j);
        int key=i*(J+1)+j;
        auto hit=cache.find(key); if(hit!=cache.end())return hit->second;
        ++vertices;
        I z=zonal(i,j);
        int split=(i+j)*P/(2*J);
        i64 b=band_prefix[i][split]+band_prefix[j][P]-band_prefix[j][split];
        double bound=(z+I(double(b))/(8.*P*BS)).l;
        if(bound>.003){++band_only;}else{
            Vertex v(i,j,z);
            for(int count:{32,128,512}){
                angles+=count;
                bound=std::max(bound,v.angular(count,bound));
                if(bound>(count==32?.002:.00065)) break;
            }
        }
        cache.emplace(key,bound);return bound;
    }
    void box(int bl,int bh,int cl,int ch){
        if(cl>bh || ch<J-bh){++skips;return;}
        int wb=bh-bl,wc=ch-cl;
        double allowance=(120*square(phase_step)*(wb*wb+wc*wc)/8+slab_loss).h;
        // A parent may span the full phase range. Bisect these first.
        if(std::max(wb,wc)<=J/16){
            double corner=std::min({value(bl,cl),value(bh,cl),value(bl,ch),value(bh,ch)});
            double lower=down(corner-allowance);
            if(lower>TARGET){++leaves;least=std::min(least,lower);return;}
            if(std::max(wb,wc)==1){
                std::fprintf(stderr,"unresolved b=%d,%d c=%d,%d corner=%.12g allowance=%.12g\n",
                             bl,bh,cl,ch,corner,allowance); throw std::runtime_error("unresolved");
            }
        }
        ++splits;
        if(wb>=wc){int mid=(bl+bh)/2; box(bl,mid,cl,ch);box(mid,bh,cl,ch);}
        else{int mid=(cl+ch)/2;box(bl,bh,cl,mid);box(bl,bh,mid,ch);}
    }
};
int main(int argc,char**argv){
    try{
        require(argc==5);std::ifstream common(argv[1],std::ios::binary),data(argv[2],std::ios::binary);
        read(common,band);read(common,cosine);read(data,t);read(data,w);read(data,ep);read(data,em);read(data,mercator);
        prepare(); Cover cover(std::atoi(argv[4]));cover.box(J/2,J,0,J);
        require(cover.leaves+cover.skips==cover.splits+1);
        i64 floor_units=static_cast<i64>(std::floor(cover.least*double(1LL<<34)));
        std::printf("s=%s/10000 max_step=%s/10000 leaves=%lld skipped=%lld vertices=%lld band_only=%lld angular_cells=%lld min_units=%lld/2^34 unresolved=0\n",
            argv[3],argv[4],(long long)cover.leaves,(long long)cover.skips,(long long)cover.vertices,
            (long long)cover.band_only,(long long)cover.angles,(long long)floor_units);
        return 0;
    }catch(const std::exception&e){std::fprintf(stderr,"%s\nFAIL\n",e.what());return 1;}
}
