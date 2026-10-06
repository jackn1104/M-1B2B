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
}

extern "C" int watercorr_evaluate(const char* const* models, int count,
    const double* xyz, int atoms, int threads, double* results,
    char* error, int error_size);
