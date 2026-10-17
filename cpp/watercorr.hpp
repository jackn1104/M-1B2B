#pragma once
#include <string>
#include <vector>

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
}

extern "C" int watercorr_evaluate(const char* const* models, int count,
    const double* xyz, int atoms, int threads, double* results,
    char* error, int error_size);
extern "C" int watercorr_atm(const char* grid, const double* xyz, int atoms,
    int threads, double* result, char* error, int error_size);
