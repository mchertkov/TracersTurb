// Finite-span projection for publicly recorded TURB-Lagr paths. No trajectory solver.
// Build as in run.py. Input series (time, tracer, xyz-u-integrated_u), C order.
// The position side uses x only. The velocity side reads x only at the weight
// crossing, using the measured u components, never finite differences of x.
#include <cmath>
#include <array>
#include <vector>
#include <algorithm>
#include <thread>
#include <cassert>
using std::vector;
using std::array;
static constexpr double PI=3.14159265358979323846,L=2*PI,DT=.00225;
static constexpr int NQ=8, MAXW=5;
struct Vec{
    double x,y,z;
    Vec operator+(Vec b)const{return {x+b.x,y+b.y,z+b.z};}
    Vec operator-(Vec b)const{return {x-b.x,y-b.y,z-b.z};}
    Vec operator*(double b)const{return {x*b,y*b,z*b};}
};
inline double dot(Vec a,Vec b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline double norm(Vec a){return dot(a,a);}
inline double lift(double a){return a-L*std::nearbyint(a/L);}
inline Vec near(Vec v){return {lift(v.x),lift(v.y),lift(v.z)};}
struct State { Vec x, u, y; };
static_assert(sizeof(State)==9*sizeof(double),"Input ABI");
struct Cell {int x,y,z;};
using Values=array<double,NQ>;
inline void add(Values& dest,const Values& v){for(int j=0;j<NQ;++j)dest[j]+=v[j];}
struct Event{
    int k, a,b,e,f, corner;
    double inv, normp,normphi,integ,wa,wb,wm;
};
// For half-width d in frames: windows [a,b] and [e,f], b=a+d,e=a+2d,f=a+3d.
// The derivative of the weight is evaluated at frame c. Each s=a is an origin.
static vector<Event> events(int c,int nt,int nd,const int*dlist,int start_div,int step){
    vector<Event> es;
    for(int k=0;k<nd;k++){
        int d=dlist[k],jump=d/start_div;
        const double inv=1./(d*DT);
        for(int a=std::max(0,((c-3*d+jump-1)/jump)*jump);a<=c&&a+3*d<nt;a+=jump){
            int b=a+d,e=a+2*d,f=a+3*d;
            int corner=(c-a)%d==0 ? (c-a)/d : -1;
            double wa=c>b?0.:(c==a||c==b)?.5:1.;
            double wb=c<e?0.:(c==e||c==f)?.5:1.;
            double wm=c==a||c==f?0.:1.;
            es.push_back({k,a,b,e,f,corner,inv,inv*inv*inv/48,inv*inv*inv/32,step/(24.*d),wa,wb,wm});
        }
    }
    return es;
}
// Contributions F_ij=(G_j-G_i)|r_j-r_i|^2 grouped by crossing c = i or j.
// Returns standard three-lag, rectangular, and central Phi, without G_c.
inline Vec position(const Event& q,Vec xa,Vec xb,Vec xe,Vec xf){
    double w=0,r=0,ph=0;
    switch(q.corner){
        case 0: w=-norm(xf-xa)+2*norm(xe-xa)-norm(xb-xa);
                r=-norm(xf-xa)+norm(xe-xa); ph=-norm(xe-xa); break;
        case 1: w=norm(xb-xa);r=norm(xf-xb)-norm(xe-xb);break;
        case 2: w=-2*norm(xe-xa);r=-norm(xe-xa)+norm(xe-xb);ph=norm(xe-xa);break;
        case 3: w=norm(xf-xa);r=norm(xf-xa)-norm(xf-xb);break;
    }
    return {w*q.normp,r*q.normp,ph*q.normphi};
}
// All Y are relative velocity primitives. This evaluates the two integrals
// over velocities at other times for a fixed crossing, exactly for a continuous
// primitive Y with Y'=v. No substitution of measured displacements anywhere.
inline Vec velocity(const Event&q,int c,Vec yc,Vec ya,Vec yb,Vec ye,Vec yf){
    const Vec da=yb-ya,db=yf-ye;
    double e=q.wa*dot(db,(yf+ye)*.5-yc);
    double m=q.wm*dot(c<q.b?yc-ya:da,c>q.e?yf-yc:db);
    double l=q.wb*dot(da,yc-(ya+yb)*.5);
    return Vec{e,m,l}*(q.inv*q.inv*q.integ);
}
struct Close{int j;Vec r;double q;};
extern "C" int project(int n,int nt,int nw,int nd,int nb,const int *dlist,const double*ells,
    const int*groups,const State*S,int start_div,int step,double cutoff,int nth,double*out,
    int correct,int mode){
    // mode 0 = both, 1 = positions only, 2 = velocities only.
    const double radius=cutoff*ells[nw-1],r2=radius*radius;
    if(n<2||nw>MAXW||radius>=L*.5||nw<1||nb<2||nth<1)return -1;
    for(int k=0;k<nd;++k)if(dlist[k]%(start_div*step)!=0||3*dlist[k]>=nt)return -2;
    const int m=std::min(160,int(L/radius));
    const int stride=nt+nb;
    vector<vector<Values>> buffers(nth,vector<Values>(nd*nw*stride));
    vector<std::thread> workers;
    for (int tid=0;tid<nth;++tid)workers.emplace_back([&,tid](){
        vector<int> head(m*m*m),next(n);
        vector<Cell> cells(n);
        vector<Vec> x(n);
        vector<Close> close;
        auto index=[&](int i,int j,int k){return ((i+m)%m*m+(j+m)%m)*m+(k+m)%m;};
        double scales[MAXW],iz[MAXW];
        for(int w=0;w<nw;++w){
            iz[w]=1/(ells[w]*ells[w]);
            scales[w]=L*L*L*std::pow(iz[w]/PI,1.5)*2./(double(n)*(n-1));
        }
        for(int c=tid*step;c<nt;c+=nth*step){
            auto es=events(c,nt,nd,dlist,start_div,step);
            if(es.empty())continue;
            auto X=S+c*n;
            std::fill(head.begin(),head.end(),-1);
            auto cell=[&](double a){return std::min(m-1,std::max(0,int((a+PI)*(m/L))));};
            for(int i=0;i<n;i++){
                Vec p=x[i]=near(X[i].x);
                auto h=cells[i]=Cell{cell(p.x),cell(p.y),cell(p.z)};
                int t=index(h.x,h.y,h.z);
                next[i]=head[t];head[t]=i;
            }
            // For each unordered pair include only cross-tetrad anchors.
            for(int i=0;i<n;i++){
                auto h=cells[i];close.clear();
                int lo=m==2?0:-1;
                for(int ix=lo;ix<=1;++ix)for(int iy=lo;iy<=1;++iy)for(int izz=lo;izz<=1;++izz){
                    int t=index(h.x+ix,h.y+iy,h.z+izz);
                    for(int j=head[t];j>i;j=next[j]){
                        Vec r=near(x[j]-x[i]); double q=norm(r);
                        if(q<=r2)close.push_back({j,r,q});
                    }
                }
                for(const auto& nn: close){
                    int j=nn.j;
                    int bi=i%nb, bj=j%nb;
                    // Nominal 64x64 equal-volume release columns, 20 leaders each.
                    double htw=correct? (81919./81920)*(groups[i]==groups[j]?20./19:1.):1.;
                    Vec v=mode==1?Vec{0,0,0}:X[j].u-X[i].u;
                    double rv=-2*dot(nn.r,v),vv=norm(v);
                    Vec yc=mode==1?Vec{0,0,0}:X[j].y-X[i].y;
                    int w0=0;
                    while(w0<nw-1 && nn.q*iz[w0]>cutoff*cutoff)++w0;
                    double g[MAXW],dg[MAXW];
                    for(int w=w0;w<nw;w++){
                        g[w]=htw*scales[w]*std::exp(-nn.q*iz[w]);
                        dg[w]=g[w]*rv*iz[w];
                    }
                    for(const auto&q:es){
                        auto ya=[&](int t){return S[n*t+j].y-S[n*t+i].y;};
                        auto xa=[&](int t){return S[n*t+j].x-S[n*t+i].x;};
                        Vec proj={0,0,0},pos={0,0,0};
                        if(mode!=1)proj=velocity(q,c,yc,ya(q.a),ya(q.b),ya(q.e),ya(q.f));
                        if(mode!=2&&q.corner>=0)pos=position(q,xa(q.a),xa(q.b),xa(q.e),xa(q.f));
                        if(mode==1&&q.corner<0)continue;
                        for(int w=w0;w<nw;w++){
                            double G=g[w],D=dg[w];
                            Values z={G*pos.x,G*pos.y,G*pos.z,D*proj.x,D*proj.y,D*proj.z,
                                      q.corner==0?.25*D*vv:0.,q.corner==0?G:0.};
                            auto dst=buffers[tid].data()+(q.k*nw+w)*stride;
                            add(dst[q.a],z);
                            add(dst[nt+bi],z);
                            if(bj!=bi)add(dst[nt+bj],z);
                        }
                    }
                }
            }
        }
    });
    for(auto& t:workers)t.join();
    for(int k=0;k<nd*nw*stride;k++)for(int j=0;j<NQ;j++){
        double total=0;for(int t=0;t<nth;t++)total+=buffers[t][k][j];
        out[k*NQ+j]=total;
    }
    return 0;
}
