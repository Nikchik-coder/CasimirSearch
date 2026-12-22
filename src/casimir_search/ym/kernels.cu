// Compile as a serial FP64 reference with C++17 or as site kernels with NVRTC.
#ifdef __CUDACC__
#define D __device__ __forceinline__
#define K extern "C" __global__ void
#define EACH(n) int k=blockDim.x*blockIdx.x+threadIdx.x; if(k>=n)return;
#else
#include <cmath>
using namespace std;
#define D inline
#define K extern "C" void
#define EACH(n) for(int k=0;k<(n);++k)
#endif

struct C {double x,y;};
D C operator+(C a,C b){return {a.x+b.x,a.y+b.y};}
D C operator-(C a,C b){return {a.x-b.x,a.y-b.y};}
D C operator*(C a,C b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
D C operator*(C a,double b){return {a.x*b,a.y*b};}
D C bar(C a){return {a.x,-a.y};}
D double sq(C a){return a.x*a.x+a.y*a.y;}
struct M {C m[3][3];};
D M unit(){M a={};for(int i=0;i<3;i++)a.m[i][i].x=1;return a;}
D M adj(M a){
    M c;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)c.m[i][j]=bar(a.m[j][i]);
    return c;
}
D M operator*(M a,M b){
    M c={};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int l=0;l<3;l++)
        c.m[i][j]=c.m[i][j]+a.m[i][l]*b.m[l][j];
    return c;
}
D M add(M a,M b,double r=1){
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)a.m[i][j]=a.m[i][j]+b.m[i][j]*r;
    return a;
}
D double trace(M a){return (a.m[0][0].x+a.m[1][1].x+a.m[2][2].x)/3.;}
D M algebra(M a){
    M b=add(a,adj(a),-1);
    double t=0;
    for(int i=0;i<3;i++)t+=b.m[i][i].y/3.;
    for(int i=0;i<3;i++)b.m[i][i].y-=t;
    return add(M{},b,0.5);
}
// Periodic table indexed by site, then plus or minus direction.
D int shift(const int *nb,int s,int d){return nb[s*8+d];}
D M transport(const M* u,const int* nb,int &s,int d){
    int old=s;
    s=shift(nb,s,d);
    return d<4?u[4*old+d]:adj(u[4*s+d-4]);
}
D M path(const M* u,const int* nb,int s,int a,int b,int c){
    M x=transport(u,nb,s,a);
    x=x*transport(u,nb,s,b);
    return x*transport(u,nb,s,c);
}
D M staple(const M* u,const int* nb,int s,int m,int omit,const double* weight){
    M a={};
    for(int j=0;j<4;j++) if(j!=m && j!=omit){
        int p=4*m+j;
        a=add(a,path(u,nb,s,j,m,j+4),weight?weight[s*16+p]:1.);
        a=add(a,path(u,nb,s,j+4,m,j),weight?weight[shift(nb,s,j+4)*16+p]:1.);
    }
    return a;
}
// Philox4x32-10. Site and update index separate the counter streams.
struct Stream {
    unsigned site,step,seed,count=0,v[4];
    int pos=4;
    D double uniform(){
        if(pos==4){
            unsigned x=count++,y=site,z=step,w=0,a=seed,b=0;
            for(int i=0;i<10;i++){
                unsigned long long m=0xd2511f53ULL*x,n=0xcd9e8d57ULL*z;
                x=(n>>32)^y^a; y=unsigned(n); z=(m>>32)^w^b; w=unsigned(m);
                a+=0x9e3779b9u;b+=0xbb67ae85u;
            }
            v[0]=x;v[1]=y;v[2]=z;v[3]=w;pos=0;
        }
        double p=v[pos++],q=v[pos++]>>12;
        return (p*1048576.+q+0.5)*2.22044604925031308085e-16;
    }
};
D void subgroup(M &u,M a,int i,int j,double beta,Stream &rng){
    M v=u*adj(a);
    C r=bar(v.m[i][i])+v.m[j][j],s=bar(v.m[j][i])-v.m[i][j];
    double norm=sqrt(sq(r)+sq(s)),h=beta*norm/3.;
    if(norm>0){r=r*(1./norm);s=s*(1./norm);}else r={1,0};
    double x;
    if(h<1){
        do{x=2*rng.uniform()-1;}while(rng.uniform()>sqrt(1-x*x)*exp(h*(x-1)));
    }else{
        double y,t;
        do{
            double c=cos(6.283185307179586*rng.uniform());
            y=-log(rng.uniform());y-=c*c*log(rng.uniform());y/=h;t=rng.uniform();
        }while(t*t>1-0.5*y);
        x=1-y;
    }
    double z=2*rng.uniform()-1,phi=6.283185307179586*rng.uniform();
    double f=sqrt(1-x*x),g=f*sqrt(1-z*z);
    C p={x,z*f},q={g*cos(phi),g*sin(phi)};
    C b=p*r-q*bar(s),c=p*s+q*bar(r);
    for(int k=0;k<3;k++){
        C d=u.m[i][k],e=u.m[j][k];
        u.m[i][k]=b*d+c*e;
        u.m[j][k]=bar(b)*e-bar(c)*d;
    }
}
K sweep(int n,M* u,const int* nb,const int* sites,const int* fixed,
             const double* weights,int m,int half,int seed,int step,double beta){
    EACH(n){
        int x=sites[k+n*half];
        if(!fixed[4*x+m]){
            M a=staple(u,nb,x,m,-1,weights),v=u[4*x+m];
            Stream rng{unsigned(x),unsigned(step),unsigned(seed)};
            subgroup(v,a,0,1,beta,rng);
            subgroup(v,a,0,2,beta,rng);
            subgroup(v,a,1,2,beta,rng);
            u[4*x+m]=v;
        }
    }
}
// Algebra recurrence supports Luscher RK3 flow and purely spatial stout steps.
K evolve(int n,const M* u,M* out,M* z,const int* nb,const int* fixed,
              int omit,double c,double d){
    EACH(n){
        int x=k/4,m=k%4;
        M a=u[k];
        if(m!=omit && !fixed[k]){
            M f=algebra(staple(u,nb,x,m,omit,nullptr)*adj(a));
            M h=add(M{},f,c);
            if(d!=0)h=add(h,z[k],d);
            z[k]=h;
            M p=unit();
            for(int l=14;l>0;l--)p=add(unit(),h*p,1./l);
            a=p*a;
        }
        out[k]=a;
    }
}
D void plane(int k,int &a,int &b){
    a=k<3?0:k<5?1:2;
    b=k<3?k+1:k<5?k-1:3;
}
K squares(int n,const M* u,const int* nb,double* p,M* f,int full){
    EACH(n){
        int a,b,x=k/6;
        plane(k%6,a,b);
        M l=path(u,nb,x,a,b,a+4)*adj(u[4*x+b]);
        p[k]=trace(l);
        if(full){
            l=add(l,path(u,nb,x,b,a+4,b+4)*u[4*shift(nb,x,a+4)+a]);
            l=add(l,path(u,nb,x,a+4,b+4,a)*u[4*shift(nb,x,b+4)+b]);
            l=add(l,path(u,nb,x,b+4,a,b)*adj(u[4*x+a]));
            f[k]=add(M{},algebra(l),0.25);
        }
    }
}
// Return G_mr^a G_nr^a in order 00,11,22,33,01,02,03,12,13,23.
K tensor(int n,const M* f,double* h){
    EACH(n){
        double t[10]={};
        for(int p=0;p<6;p++){
            int i,j;plane(p,i,j); M a=f[6*k+p];
            double d=-6*trace(a*a);t[i]+=d;t[j]+=d;
            for(int r=0;r<4;r++)if(r!=i && r!=j){
                int y=r<i?r:i,x=r<j?r:j;
                int q=(y*(7-y))/2+(i+r-2*y-1),s=x*(7-x)/2+(j+r-2*x-1);
                t[4+p]+=(i<r && r<j?6:-6)*trace(f[6*k+q]*f[6*k+s]);
            }
        }
        for(int i=0;i<10;i++)h[10*k+i]=t[i];
    }
}
// Each loop is stored at its centre. R,T even in lattice units.
K loops(int n,const M* u,const int* nb,int time,int R,int T,double* w){
    EACH(n){
        int m=(time+1+k%3)%4,x=k/3;
        for(int l=0;l<R/2;l++)x=shift(nb,x,m+4);
        for(int l=0;l<T/2;l++)x=shift(nb,x,time+4);
        M a=unit();
        for(int j=0;j<4;j++){
            int d=(j%2?time:m)+(j>=2?4:0);
            for(int l=0;l<(j%2?T:R);l++)a=a*transport(u,nb,x,d);
        }
        w[k]=trace(a);
    }
}
// Fold charge reflection, both transverse axes and all hypercubic orientations.
// Six channels per shell: W, W Htt, W Hzz, W Hrr, W Hphi, unweighted Haa/4.
K profile(int n,const double* h,const double* w,const int* nb,int count,double* out){
    EACH(n){
        int bin=k%count,x=k/count;
        bool axial=bin>count/2;
        int offset=axial?bin-count/2:bin;
        double v[6]={};
        for(int t=0;t<4;t++)for(int j=0;j<3;j++){
            int z=(t+1+j)%4;
            double a=w[(t*n/count+x)*3+j];
            for(int r=0;r<4;r++)if(r!=t && r!=z){
                int b=6-r-t-z;
                for(int sign=0;sign<=4;sign+=4){
                    int y=x;
                    for(int l=0;l<offset;l++)y=shift(nb,y,sign+(axial?z:r));
                    v[0]+=a;v[1]+=a*h[y*10+t];v[2]+=a*h[y*10+z];
                    v[3]+=a*h[y*10+r];v[4]+=a*h[y*10+b];
                    v[5]+=h[y*10+t];
                }
            }
        }
        for(int i=0;i<6;i++)out[k*6+i]=v[i]/48.;
    }
}
// Mid-plane integral by translational invariance. Average W and H separately
// over transverse coordinates, then multiply within each (time,z) slice.
K section(int n,int L,const double* h,const double* w,double* out){
    EACH(n){
        int area=L*L,V=area*area,t=k/area/3,j=k/area%3,z=(t+1+j)%4;
        int stride[4]={L*area,area,L,1};
        int m=0;while(m==t||m==z)m++;
        int b=6-m-t-z;
        int base=(k%L)*stride[t]+(k/L%L)*stride[z];
        double a=0,tt=0,zz=0,rr=0;
        for(int p=0;p<area;p++){
            int y=base+(p/L)*stride[m]+(p%L)*stride[b];
            a+=w[(t*V+y)*3+j];tt+=h[10*y+t];zz+=h[10*y+z];rr+=h[10*y+m]+h[10*y+b];
        }
        a/=area;tt/=area;zz/=area;rr/=(2*area);
        out[k*6]=a;out[k*6+1]=a*tt;out[k*6+2]=a*zz;
        out[k*6+3]=out[k*6+4]=a*rr;
        out[k*6+5]=tt;
    }
}
