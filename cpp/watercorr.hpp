#pragma once
#include <string>
#include <vector>
#include <array>

namespace watercorr {
struct Result { double one_body, two_body; }; // Hartree
// Coordinates: consecutive O H H waters, Angstrom. Isolated clusters only.
std::vector<Result> evaluate(const std::vector<std::string>& models,
                             const std::vector<double>& xyz, int threads=1);
std::vector<double> read_xyz(const std::string& path);
constexpr double hartree_to_kcal = 627.5095;
// Isotropic, undamped ATM; response grid supplies basis-specific alpha(iw).
// Return Hartree; all distinct triples, no distance cutoff.
double atm(const std::string& grid, const std::vector<double>& xyz, int threads=1);
constexpr double atm_hartree_to_kcal = 627.5094740631;
// Paper CCSD(T) Q/estimated-5 correlation only. All returned values are Hartree.
// First three: CBS 1B binding, 2B, total binding. Remaining entries are audited
// electronic energies/references and finite-basis binding inputs (names below).
constexpr int cc_q5_size = 16;
inline constexpr const char* cc_q5_fields[] = {
    "one_body", "two_body", "total",
    "cluster_Q_Eh", "cluster_5_estimated_Eh", "cluster_CBS_Eh",
    "monomer_Q_Eh", "monomer_5_Eh", "monomer_CBS_Eh",
    "cc_binding_Q_on_5_geometry_Eh", "mp2_binding_Q_on_5_geometry_Eh",
    "mp2_binding_5_on_5_geometry_Eh", "cc_binding_5_estimated_Eh",
    "native_cc_Q_reference_Eh", "native_mp2_Q_reference_Eh", "native_mp2_5_reference_Eh"
};
double monomer_reference(const std::string& model);
std::array<double,cc_q5_size> cbs_cc_q5(const std::string& models,
    const std::vector<double>& xyz_q, const std::vector<double>& xyz_5, int threads=1);
}

extern "C" int watercorr_evaluate(const char* const* models, int count,
    const double* xyz, int atoms, int threads, double* results,
    char* error, int error_size);
extern "C" int watercorr_atm(const char* grid, const double* xyz, int atoms,
    int threads, double* result, char* error, int error_size);
extern "C" int watercorr_cbs_cc_q5(const char* models, const double* xyz_q,
    const double* xyz_5, int atoms, int threads, double* result, char* error, int error_size);
