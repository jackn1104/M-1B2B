#include "watercorr.hpp"
#include "core.hpp"
#include <sstream>
#include <memory>
#include <mutex>
#include <map>

namespace watercorr {
static std::mutex cache_mutex;
static std::map<std::string,std::shared_ptr<const Model>> cache;
static std::shared_ptr<const Model> model(const std::string& path) {
    std::lock_guard<std::mutex> lock(cache_mutex);
    auto it=cache.find(path);
    if(it!=cache.end()) return it->second;
    auto m=std::make_shared<Model>(read_model(path));
    if(m->has_compact) throw std::runtime_error("Unexpected model correction format");
    cache[path]=m; return m;
}

double monomer_reference(const std::string& path) { return model(path)->eref; }

std::vector<double> read_xyz(const std::string& path) {
    std::ifstream f(path); if(!f) throw std::runtime_error("Cannot open XYZ: "+path);
    std::string line, extra; long long n=0;
    if(!std::getline(f,line)) throw std::runtime_error("Empty XYZ");
    std::istringstream count(line);
    if(!(count>>n) || (count>>extra) || n<=0 || n%3 || n>3000000)
        throw std::runtime_error("XYZ atom count must be a positive multiple of 3 (maximum 3000000)");
    if(!std::getline(f,line)) throw std::runtime_error("XYZ needs a comment line, even if blank");
    std::vector<double> xyz; xyz.reserve(3*n);
    for(long long i=0;i<n;++i) {
        if(!std::getline(f,line)) throw std::runtime_error("XYZ has fewer atoms than declared");
        std::istringstream row(line); std::string el; double x,y,z;
        if(!(row>>el>>x>>y>>z) || (row>>extra) || el!=(i%3==0?"O":"H"))
            throw std::runtime_error("XYZ must have exactly: element x y z, in consecutive O H H order");
        if(!std::isfinite(x)||!std::isfinite(y)||!std::isfinite(z)) throw std::runtime_error("Nonfinite XYZ coordinate");
        xyz.insert(xyz.end(),{x,y,z});
    }
    while(std::getline(f,line)) if(line.find_first_not_of(" \r\t")!=std::string::npos)
        throw std::runtime_error("Expected one XYZ frame, found extra content");
    return xyz;
}

std::vector<Result> evaluate(const std::vector<std::string>& paths,
                            const std::vector<double>& xyz, int threads) {
    if(paths.empty()||xyz.empty()||xyz.size()%9||threads<1||threads>1024)
        throw std::runtime_error("Need models, OHH coordinates, and a positive thread count");
    for(double x:xyz) if(!std::isfinite(x)) throw std::runtime_error("Nonfinite coordinate");
    std::vector<std::shared_ptr<const Model>> models;
    for(const auto& p:paths) models.push_back(model(p));
    const int n=xyz.size()/9, nm=models.size();
    std::vector<Water> waters(n); std::vector<Result> result(nm,{0.,0.});
    for(int i=0;i<n;++i) {
        const double* p=xyz.data()+9*i;
        auto& w=waters[i]; w.O={p[0],p[1],p[2]};w.H1={p[3],p[4],p[5]};w.H2={p[6],p[7],p[8]};
        w.X=add(w.O,add(sub(w.H1,w.O),sub(w.H2,w.O)));
        double r1=nrm(sub(w.H1,w.O)),r2=nrm(sub(w.H2,w.O));
        if(r1<1e-8||r2<1e-8) throw std::runtime_error("Zero O-H distance");
        double a=angle_deg(w.H1,w.O,w.H2); if(r1>r2)std::swap(r1,r2);
        for(int k=0;k<nm;++k) {
            const auto& m=*models[k];
            if(r1<m.max1.front()-1e-9||r1>m.max1.back()+1e-9||r2<m.max2.front()-1e-9||r2>m.max2.back()+1e-9||a<m.max3.front()-1e-7||a>m.max3.back()+1e-7)
                throw std::runtime_error("Water "+std::to_string(i+1)+" is outside the monomer grid domain");
            result[k].one_body+=mono_interp(m,r1,r2,a)-m.offset-m.eref;
        }
    }
    // Geometry is evaluated once per pair and shared across all selected models.
    // Per-thread workspace avoids allocations in the inner loop.
    threads=std::min(threads,std::max(1,n));
    #ifndef _OPENMP
    threads=1;
    #endif
    int bad=0;
    std::vector<std::vector<double>> sums(threads,std::vector<double>(nm,0.));
    int maxbasis=0;for(auto& m:models)maxbasis=std::max(maxbasis,m->nbas);
    #pragma omp parallel num_threads(threads) reduction(|:bad)
    {
        int tid=0;
        #ifdef _OPENMP
        tid=omp_get_thread_num();
        #endif
        std::vector<double> cb(maxbasis),bb(maxbasis); Pair p;
        #pragma omp for schedule(dynamic,8)
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j) {
            if(nrm(sub(waters[i].O,waters[j].O))>15.0)continue;
            if(nrm(sub(waters[i].O,waters[j].O))<1e-8){bad=1;continue;}
            pair_coords(waters[i],waters[j],1e30,p);
            for(int k=0;k<nm;++k) {
                const auto& m=*models[k];
                if(p.ro<m.bax1.front()-1e-9){bad=1;continue;}
                double e=two_body(m,p,cb.data(),bb.data());
                if(!std::isfinite(e)){bad=1;continue;}
                sums[tid][k]+=e;
            }
        }
    }
    if(bad)throw std::runtime_error("Pair below the minimum grid O-O distance, coincident oxygens, or nonfinite pair energy");
    for(int k=0;k<nm;++k)for(int t=0;t<threads;++t)result[k].two_body+=sums[t][k];
    return result;
}
}

extern "C" int watercorr_has_openmp() {
    #ifdef _OPENMP
    return 1;
    #else
    return 0;
    #endif
}

extern "C" int watercorr_evaluate(const char* const* models,int count,const double* xyz,
    int atoms,int threads,double* results,char* error,int error_size) {
    try {
        if(count<=0||atoms<=0)throw std::runtime_error("Empty input");
        std::vector<std::string> paths;for(int i=0;i<count;++i)paths.emplace_back(models[i]);
        auto r=watercorr::evaluate(paths,std::vector<double>(xyz,xyz+3*atoms),threads);
        for(int i=0;i<count;++i){results[2*i]=r[i].one_body;results[2*i+1]=r[i].two_body;}
        return 0;
    } catch(const std::exception& e) {if(error_size>0)std::snprintf(error,error_size,"%s",e.what());return 1;}
}
