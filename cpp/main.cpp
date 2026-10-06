#include "watercorr.hpp"
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <cctype>

static const std::vector<std::string> bases={"aug-cc-pVDZ","aug-cc-pVTZ","aug-cc-pVQZ","aug-cc-pV5Z"};
static const std::vector<std::string> tags={"avdz","avtz","avqz","av5z"};
static std::string lower(std::string s){for(auto& c:s)c=std::tolower(static_cast<unsigned char>(c));return s;}
int main(int argc,char** argv) {
 try {
    std::string xyz,method,basis;
    std::filesystem::path root=std::filesystem::absolute(argv[0]).parent_path().parent_path()/"models";
    bool cbs=false,json=false;int threads=1;
    for(int i=1;i<argc;++i){std::string a=argv[i];
        if(a=="--help"||a=="-h"){
            std::cout<<"M-1B2B\nUsage: m-1b2b water.xyz [--method MP2|CCSD|\"(T)\"|\"CCSD(T)\"] [--basis aug-cc-pVTZ] [--cbs] [--threads N] [--json] [--models DIR]\nDefault: MP2 D/T/Q/5 and CCSD(T) D/T/Q. Correlation binding contributions only, kcal/mol.\n";return 0;}
        if(a=="--cbs")cbs=true;
        else if(a=="--json")json=true;
        else if(a=="--method"||a=="--basis"||a=="--threads"||a=="--models"){
            if(++i==argc)throw std::runtime_error("Missing value for "+a);
            if(a=="--method")method=lower(argv[i]);else if(a=="--basis")basis=lower(argv[i]);
            else if(a=="--models")root=argv[i];else {size_t used;threads=std::stoi(argv[i],&used);if(used!=std::string(argv[i]).size()||threads<1)throw std::runtime_error("Invalid thread count");}
        }else if(a[0]=='-')throw std::runtime_error("Unknown option: "+a);
        else if(xyz.empty())xyz=a;else throw std::runtime_error("Expected one XYZ file");
    }
    if(xyz.empty())throw std::runtime_error("Supply an XYZ file; use --help for examples");
    if(method=="t")method="(t)";if(method=="ccsd_t")method="ccsd(t)";
    if(!method.empty()&&method!="mp2"&&method!="ccsd"&&method!="(t)"&&method!="ccsd(t)")throw std::runtime_error("Unknown method");
    int bi=-1;
    if(!basis.empty()){for(int i=0;i<4;++i)if(basis==lower(bases[i])||basis==tags[i]||basis==std::vector<std::string>{"d","t","q","5"}[i])bi=i;if(bi<0)throw std::runtime_error("Unknown basis");}
    std::vector<std::string> methods=method.empty()?std::vector<std::string>{"mp2","ccsd(t)"}:std::vector<std::string>{method};
    std::vector<std::string> paths,labels,blabels,keys;
    std::vector<bool> show;
    auto add=[&](std::string m,int b,bool visible){
        std::string key=m+tags[b];auto it=std::find(keys.begin(),keys.end(),key);
        if(it!=keys.end()){show[it-keys.begin()]=show[it-keys.begin()]||visible;return;}
        keys.push_back(key);show.push_back(visible);
        std::string file=m=="ccsd(t)"?"ccsd_t":m=="(t)"?"t":m;
        paths.push_back((root/(file+"_"+tags[b]+".bin")).string());
        labels.push_back(m=="mp2"?"MP2":m=="ccsd"?"CCSD":m=="(t)"?"(T)":"CCSD(T)");blabels.push_back(bases[b]);
    };
    for(auto m:methods){int count=m=="mp2"?4:3;
        if(bi>=count)throw std::runtime_error("Requested method/basis combination is unavailable");
        for(int b=0;b<count;++b)if(bi<0||b==bi)add(m,b,true);
        if(cbs){if(m!="mp2"&&m!="ccsd(t)")throw std::runtime_error("CBS option supports MP2 Q/5 and CCSD(T) T/Q");add(m,m=="mp2"?2:1,false);add(m,m=="mp2"?3:2,false);}
    }
    auto energies=watercorr::evaluate(paths,watercorr::read_xyz(xyz),threads);
    bool first=true;
    if(json)std::cout<<"{\"units\":\"kcal/mol\",\"quantity\":\"correlation binding contribution, 1B+2B\",\"results\":[";
    else std::cout<<"Correlation binding contribution: Delta E_corr_M-1B2B [kcal/mol]\n"<<std::left<<std::setw(12)<<"Method"<<std::setw(24)<<"Basis"<<std::right<<std::setw(16)<<"1B"<<std::setw(16)<<"2B"<<std::setw(16)<<"1B+2B"<<"\n";
    auto emit=[&](const std::string& m,const std::string& b,double one,double two){
        one*=watercorr::hartree_to_kcal;two*=watercorr::hartree_to_kcal;
        if(json){if(!first)std::cout<<",";first=false;std::cout<<std::setprecision(15)<<"{\"method\":\""<<m<<"\",\"basis\":\""<<b<<"\",\"one_body\":"<<one<<",\"two_body\":"<<two<<",\"total\":"<<one+two<<"}";}
        else std::cout<<std::left<<std::setw(12)<<m<<std::setw(24)<<b<<std::right<<std::fixed<<std::setprecision(6)<<std::setw(16)<<one<<std::setw(16)<<two<<std::setw(16)<<one+two<<"\n";
    };
    for(size_t i=0;i<paths.size();++i)if(show[i])emit(labels[i],blabels[i],energies[i].one_body,energies[i].two_body);
    if(cbs)for(auto m:methods){int x=m=="mp2"?4:3,y=x+1;
        size_t i=std::find(keys.begin(),keys.end(),m+tags[x-2])-keys.begin(),j=std::find(keys.begin(),keys.end(),m+tags[y-2])-keys.begin();
        double a=x*x*x,b=y*y*y;
        emit(labels[i],m=="mp2"?"CBS(Q/5)":"CBS(T/Q)",(b*energies[j].one_body-a*energies[i].one_body)/(b-a),(b*energies[j].two_body-a*energies[i].two_body)/(b-a));}
    if(json)std::cout<<"]}\n";
    return 0;
 }catch(const std::exception& e){std::cerr<<"Error: "<<e.what()<<"\n";return 1;}
}
