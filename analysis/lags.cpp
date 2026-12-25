// F(s,t)= < [G_t-G_s] |r_t-r_s|^2 > for lags up to 9 bins.
// Uses positions only, all eligible unordered pairs including zero weights.
#include "project.cpp"
extern "C" int lags(const State*S,int n,int nt,int b,int nl,const int*groups,int nw,const double*ells,
    double cutoff,int nth,double*out){
    int nf=(nt-1)/b+1;
    double rad=ells[nw-1]*cutoff;
    if(nf<=nl||rad>=L/2||nw>MAXW)return -1;
    int m=std::min(96,int(L/rad)),m3=m*m*m;
    vector<vector<double>> acc(nth,vector<double>(nw*nf*(nl+1)));
    vector<std::thread> pool;
    for(int t=0;t<nth;t++) pool.emplace_back([&,t](){
        vector<int> head(m3),next(n);
        vector<Cell> cells(n);
        vector<Vec> xs(n);
        auto coord=[&](double a){return std::min(m-1,std::max(0,int((a+PI)*(m/L))));};
        auto index=[&](int i,int j,int k){return ((i+m)%m*m+(j+m)%m)*m+(k+m)%m;};
        double scales[MAXW],iz[MAXW];
        for(int w=0;w<nw;w++){
            iz[w]=1/(ells[w]*ells[w]);
            scales[w]=L*L*L*std::pow(iz[w]/PI,1.5)*2./(double(n)*(n-1));
        }
        for(int c=t;c<nf;c+=nth){
            std::fill(head.begin(),head.end(),-1);
            const auto*X=S+c*b*n;
            for(int i=0;i<n;i++){
                Vec x=xs[i]=near(X[i].x);
                Cell h=cells[i]={coord(x.x),coord(x.y),coord(x.z)};
                int k=index(h.x,h.y,h.z);
                next[i]=head[k];head[k]=i;
            }
            for(int i=0;i<n;i++){
                auto h=cells[i];int lo=m==2?0:-1;
                for(int ix=lo;ix<=1;ix++)for(int iy=lo;iy<=1;iy++)for(int izz=lo;izz<=1;izz++){
                    int h0=index(h.x+ix,h.y+iy,h.z+izz);
                    for(int j=head[h0];j>i;j=next[j]){
                        double q=norm(near(xs[j]-xs[i]));
                        if(q>rad*rad)continue;
                        double htw=(81919./81920)*(groups[i]==groups[j]?20./19:1.);
                        Vec rc=X[j].x-X[i].x;
                        double G[MAXW];int w0=0;
                        while(w0<nw-1&&q*iz[w0]>cutoff*cutoff)w0++;
                        for(int w=w0;w<nw;w++)G[w]=htw*scales[w]*std::exp(-q*iz[w]);
                        for(int a=std::max(0,c-nl);a<=std::min(nf-1,c+nl);a++){
                            if(a==c)continue;
                            auto A=S+a*b*n;
                            double v=norm(A[j].x-A[i].x-rc)*(a<c?1.:-1.);
                            for(int w=w0;w<nw;w++){
                                int p=(w*nf+std::min(a,c))*(nl+1)+std::abs(a-c);
                                acc[t][p]+=v*G[w];
                            }
                        }
                    }
                }
            }
        }
    });
    for(auto&j:pool)j.join();
    for(int k=0;k<nw*nf*(nl+1);k++){
        out[k]=0;for(int t=0;t<nth;t++)out[k]+=acc[t][k];
    }
    return 0;
}
