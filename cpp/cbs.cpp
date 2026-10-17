#include "watercorr.hpp"
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>

namespace watercorr {
std::array<double,cc_q5_size> cbs_cc_q5(const std::string& directory,
    const std::vector<double>& xyz_q, const std::vector<double>& xyz_5, int threads) {
    if(xyz_q.empty() || xyz_q.size()%9 || xyz_q.size()!=xyz_5.size())
        throw std::runtime_error("Q and 5 geometries must contain the same positive number of OHH waters");
    const auto root=std::filesystem::path(directory);
    std::ifstream file(root/"cbs_cc_q5_refs.dat");
    std::string magic;
    if(!(file>>magic) || magic!="M1B2B_CC_Q5_REFS_V1")
        throw std::runtime_error("Missing or invalid canonical optimized CBS monomer references");
    std::array<double,4> ref;
    for(double& x:ref) if(!(file>>x) || !std::isfinite(x) || x>=0)
        throw std::runtime_error("Invalid canonical optimized correlation reference");
    if(file>>magic) throw std::runtime_error("Extra CBS monomer reference data");
    // Reference order: MP2 Q, MP2 5, CCSD(T) Q, CCSD(T) 5.
    const std::vector<std::string> paths={
        (root/"ccsd_t_avqz.bin").string(),
        (root/"mp2_avqz.bin").string(),
        (root/"mp2_av5z.bin").string()};
    const auto f=evaluate(paths,xyz_5,threads);
    const auto q=xyz_q==xyz_5?f[0]:evaluate({paths[0]},xyz_q,threads)[0];
    const double n=xyz_q.size()/9;
    const double nc=monomer_reference(paths[0]), nq=monomer_reference(paths[1]), nf=monomer_reference(paths[2]);
    // Preserve the paper's reconstruction from the unchanged CLI kcal/mol
    // output using its historical conversion constant. Do not change defaults.
    const double scale=hartree_to_kcal/atm_hartree_to_kcal;
    auto electronic=[&](Result r,double native_ref) {
        return (r.one_body*hartree_to_kcal+r.two_body*hartree_to_kcal)/atm_hartree_to_kcal+n*native_ref;
    };
    const double eq=electronic(q,nc);
    const double dq5=electronic(f[0],nc)-n*ref[2];
    const double dmq5=electronic(f[1],nq)-n*ref[0];
    const double dm55=electronic(f[2],nf)-n*ref[1];
    const double d5=dq5+dm55-dmq5;
    const double e5=d5+n*ref[3];
    auto limit=[](double a,double b) {return (125*b-64*a)/61;};
    const double ecbs=limit(eq,e5), mcbs=limit(ref[2],ref[3]);
    const double oneq=q.one_body*scale+n*(nc-ref[2]);
    const double one5=(f[0].one_body+f[2].one_body-f[1].one_body)*scale
                     +n*(nc-ref[2]+nf-ref[1]-nq+ref[0]);
    const double twoq=q.two_body*scale;
    const double two5=(f[0].two_body+f[2].two_body-f[1].two_body)*scale;
    std::array<double,cc_q5_size> result={limit(oneq,one5),limit(twoq,two5),ecbs-n*mcbs,
        eq,e5,ecbs,ref[2],ref[3],mcbs,dq5,dmq5,dm55,d5,nc,nq,nf};
    for(double x:result) if(!std::isfinite(x)) throw std::runtime_error("Nonfinite CCSD(T) Q/5 estimate");
    return result;
}
}

extern "C" int watercorr_cbs_cc_q5(const char* models, const double* xyz_q,
    const double* xyz_5, int atoms, int threads, double* result, char* error, int error_size) {
    try {
        if(!models || !xyz_q || !xyz_5 || !result || atoms<=0 || atoms%3)
            throw std::runtime_error("Invalid CCSD(T) Q/5 input");
        const auto r=watercorr::cbs_cc_q5(models,std::vector<double>(xyz_q,xyz_q+3*atoms),
                                        std::vector<double>(xyz_5,xyz_5+3*atoms),threads);
        for(int i=0;i<watercorr::cc_q5_size;++i) result[i]=r[i];
        return 0;
    }catch(const std::exception& e) {
        if(error && error_size>0) std::snprintf(error,error_size,"%s",e.what());
        return 1;
    }
}
