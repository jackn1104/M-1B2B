#include "watercorr.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace watercorr {
namespace {
constexpr double bohr_angstrom = 0.529177210903;
constexpr double pi = 3.14159265358979323846;
using Point = std::array<double,3>;
using Response = std::array<double,10>;
Point minus(const Point& a, const Point& b) {
    return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}
double dot(const Point& a, const Point& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
double length(const Point& a) { return std::sqrt(dot(a,a)); }
struct Cell { int i; double t; };
Cell cell(double x, double lo, double step, int n) {
    double v=(x-lo)/step;
    if(!std::isfinite(v) || v<0 || v>n-1)
        throw std::runtime_error("Water outside ATM response grid: angle 60-145 deg, mean OH 0.81-1.21 A, OH difference 0-0.40 A");
    int i=std::min(static_cast<int>(v),n-2);
    return {i,v-i};
}
}

double atm(const std::string& path, const std::vector<double>& xyz, int threads) {
    if(xyz.empty() || xyz.size()%9 || threads<1 || threads>1024)
        throw std::runtime_error("ATM requires OHH coordinates and 1-1024 threads");
    for(double x:xyz) if(!std::isfinite(x)) throw std::runtime_error("Nonfinite ATM coordinate");
    std::ifstream f(path);
    std::string magic;
    if(!(f>>magic) || magic!="M1B2B_ATM_V1") throw std::runtime_error("Cannot read ATM response grid: "+path);
    Response weights;
    for(double& w:weights) if(!(f>>w) || !std::isfinite(w) || w<=0)
        throw std::runtime_error("Invalid ATM quadrature");
    std::vector<Response> grid(18*9*11);
    for(auto& node:grid) for(double& x:node)
        if(!(f>>x) || !std::isfinite(x) || x<=0) throw std::runtime_error("Invalid or truncated ATM response grid");
    if(f>>magic) throw std::runtime_error("Extra ATM response data");
    const int n=static_cast<int>(xyz.size()/9);
    std::vector<Point> oxy(n);
    std::vector<Response> alpha(n,Response{});
    for(int i=0;i<n;++i) {
        const double* p=xyz.data()+9*i;
        oxy[i]={p[0],p[1],p[2]};
        Point a=minus({p[3],p[4],p[5]},oxy[i]), b=minus({p[6],p[7],p[8]},oxy[i]);
        double r1=length(a),r2=length(b);
        if(r1<0.5 || r2<0.5) throw std::runtime_error("Invalid compressed O-H bond for ATM");
        double angle=std::acos(std::clamp(dot(a,b)/(r1*r2),-1.,1.))*180/pi;
        auto u=cell(angle,60,5,18), v=cell((r1+r2)/2,.81,.05,9), w=cell(std::abs(r2-r1),0,.04,11);
        for(int a0=0;a0<2;++a0) for(int b0=0;b0<2;++b0) for(int c0=0;c0<2;++c0) {
            double factor=(a0?u.t:1-u.t)*(b0?v.t:1-v.t)*(c0?w.t:1-w.t);
            const auto& node=grid[((u.i+a0)*9+v.i+b0)*11+w.i+c0];
            for(int k=0;k<10;++k) alpha[i][k]+=factor*node[k];
        }
    }
    // Validate separations before parallel work; no damping or distance cutoff.
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j)
        if(length(minus(oxy[i],oxy[j]))<1e-8) throw std::runtime_error("Coincident oxygen sites in ATM");
    std::vector<double> sums(n,0.);
    threads=std::min(threads,n);
    #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
    for(int i=0;i<n-2;++i) {
        double sum=0., compensation=0.;
        for(int j=i+1;j<n-1;++j) {
            double a=length(minus(oxy[i],oxy[j]))/bohr_angstrom;
            Response product;
            for(int q=0;q<10;++q) product[q]=3/pi*weights[q]*alpha[i][q]*alpha[j][q];
            for(int k=j+1;k<n;++k) {
                double b=length(minus(oxy[i],oxy[k]))/bohr_angstrom;
                double c=length(minus(oxy[j],oxy[k]))/bohr_angstrom;
                double ci=std::clamp((a*a+b*b-c*c)/(2*a*b),-1.,1.);
                double cj=std::clamp((a*a+c*c-b*b)/(2*a*c),-1.,1.);
                double ck=std::clamp((b*b+c*c-a*a)/(2*b*c),-1.,1.);
                double c9=0.; for(int q=0;q<10;++q) c9+=product[q]*alpha[k][q];
                double abc=a*b*c;
                double term=c9*(1+3*ci*cj*ck)/(abc*abc*abc);
                double y=term-compensation,t=sum+y;
                compensation=(t-sum)-y; sum=t;
            }
        }
        sums[i]=sum;
    }
    double total=0.; for(double x:sums) total+=x;
    if(!std::isfinite(total)) throw std::runtime_error("Nonfinite ATM energy");
    return total;
}
}

extern "C" int watercorr_atm(const char* grid, const double* xyz, int atoms,
    int threads, double* result, char* error, int error_size) {
    try {
        if(!grid || !xyz || !result || atoms<=0 || atoms%3) throw std::runtime_error("Invalid ATM input");
        *result=watercorr::atm(grid,std::vector<double>(xyz,xyz+3*atoms),threads);
        return 0;
    } catch(const std::exception& e) {
        if(error && error_size>0) std::snprintf(error,error_size,"%s",e.what());
        return 1;
    }
}
