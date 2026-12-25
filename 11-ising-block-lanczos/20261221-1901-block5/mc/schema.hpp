#pragma once
#include <array>
#include <cstdint>

constexpr int paths=8192, levels=3, times=5, nelem=3, nctl=8, L=64;
constexpr int edge_blocks=8, center_blocks=16, signs=1024;
constexpr double theta=.010, a_transfer=.020, E_star=0.;
constexpr int obs=times*nelem, features=times*nctl;
using Trio=std::array<double,nelem>;
struct Datum{
    // normalized only in the paired reduction, with common C_0(00).
    std::array<double,obs> y{};
    std::array<double,features> z{};
};
struct Sample{
    int id=0;
    std::array<Datum,levels> grid;
    double metric=0, imaginary=0, denominator_abs=0;
};
