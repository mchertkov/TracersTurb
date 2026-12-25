// Nonoverlapping frame bins. G is evaluated only in C, independently of the
// other two windows. The velocity method uses no measured displacement.
#include "project.cpp"
constexpr int MAXMAP=65;
struct Bin {double p,u;bool touched;};
extern "C" int map3(int n,int nt,int nb,const int*groups,const State*S,int b,int mhalf,
    int step,double ell,double cutoff,int nth,double*out,int correct,int mode) {
    int nm=2*mhalf+1,nc=(nt-1)/b-2*mhalf;
    const double R=cutoff*ell,r2=R*R;
    if(nc<1||n<2||nm>MAXMAP||R>=L/2||step<1||b%step!=0||nth<1)return -1;
    double iz=1./(ell*ell),inv=1./(b*DT),fac=L*L*L*std::pow(iz/PI,1.5)*2./(double(n)*(n-1))*.25;
    int m=std::min(128,int(L/R)),m3=m*m*m;
    int nbin=b/step+1,nmat=nm*nm;
    // A matrix per time origin and per incident delete-group.
    size_t block=(nc+nb)*nmat;
    vector<vector<double>> acc(nth,vector<double>(2*block));
    vector<std::thread> workers;
    for(int t=0;t<nth;t++) workers.emplace_back([&,t](){
        vector<int> head(m3*nbin),next(n*nbin);
        vector<Cell> cells(n*nbin);
        vector<Vec> rx(n*nbin),px(n*nm),ux(n*nm);
        vector<Bin> sums(n,{0.,0.,false});
        vector<int> hit;
        auto cell=[&](double x){return std::min(m-1,std::max(0,int((x+PI)*(m/L))));};
        auto index=[&](int i,int j,int k){return ((i+m)%m*m+(j+m)%m)*m+(k+m)%m;};
        for(int z=t;z<nc;z+=nth){
            int a=(z+mhalf)*b;
            std::fill(head.begin(),head.end(),-1);
            for(int l=0;l<nbin;l++){
                if(mode==1 && l>0 && l<nbin-1)continue;
                int c=a+l*step;
                for(int i=0;i<n;i++){
                    Vec x=rx[n*l+i]=near(S[c*n+i].x);
                    auto h=cells[n*l+i]=Cell{cell(x.x),cell(x.y),cell(x.z)};
                    int p=l*m3+index(h.x,h.y,h.z);
                    next[n*l+i]=head[p];head[p]=i;
                }
            }
            for(int l=0;l<nm;l++){
                int c=(z+l)*b;
                for(int i=0;i<n;i++){
                    auto before=S+c*n+i,after=before+b*n;
                    if(mode!=2)px[i*nm+l]=(after->x-before->x)*inv;
                    if(mode!=1)ux[i*nm+l]=(after->y-before->y)*inv;
                }
            }
            for(int i=0;i<n;i++){
                hit.clear();
                for(int l=0;l<nbin;l++){
                    if(mode==1 && l>0 && l<nbin-1)continue;
                    int c=a+l*step;
                    auto h=cells[l*n+i];Vec xi=rx[l*n+i];
                    int lo=m==2?0:-1;
                    for(int ix=lo;ix<=1;ix++)for(int iy=lo;iy<=1;iy++)for(int izz=lo;izz<=1;izz++){
                        int h0=l*m3+index(h.x+ix,h.y+iy,h.z+izz);
                        for(int j=head[h0];j>i;j=next[l*n+j]){
                            Vec r=near(rx[l*n+j]-xi);
                            double q=norm(r);if(q>r2)continue;
                            if(!sums[j].touched){sums[j].touched=true;hit.push_back(j);}
                            double G=std::exp(-q*iz);
                            if(mode!=2)sums[j].p+=G*(l==0?-inv:(l==nbin-1?inv:0.));
                            if(mode!=1){
                                Vec v=S[c*n+j].u-S[c*n+i].u;
                                sums[j].u+=(-2*iz*dot(r,v))*G*((l==0||l==nbin-1)?.5:1.)*step/b;
                            }
                        }
                    }
                }
                for(int j:hit){
                    int bi=i%nb,bj=j%nb;
                    double w=fac*(correct?(81919./81920)*(groups[i]==groups[j]?20./19:1.):1.);
                    for(int kind=(mode==2?1:0);kind<(mode==1?1:2);kind++){
                        double mult=w*(kind?sums[j].u:sums[j].p);
                        if(mult==0)continue;
                        Vec v[MAXMAP];const Vec* src=kind?ux.data():px.data();
                        for(int l=0;l<nm;l++)v[l]=src[j*nm+l]-src[i*nm+l];
                        auto dst=acc[t].data()+kind*block;
                        auto total=dst+z*nmat,r1=dst+(nc+bi)*nmat,r2p=dst+(nc+bj)*nmat;
                        for(int l=0;l<nm;l++)for(int k=0;k<=l;k++){
                            double value=mult*dot(v[l],v[k]);int j1=l*nm+k;
                            total[j1]+=value;r1[j1]+=value;
                            if(bi!=bj)r2p[j1]+=value;
                        }
                    }
                    sums[j]={0.,0.,false};
                }
            }
        }
    });
    for(auto&t:workers)t.join();
    for(size_t k=0;k<2*block;k++){
        double total=0;for(int t=0;t<nth;t++)total+=acc[t][k];
        out[k]=total;
    }
    return 0;
}
