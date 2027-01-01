#pragma once
#include "BS_price.h"

namespace iv{
    enum class IVstatus {converged, price_outside_bound, hit_max_iteration_count};

    struct vol_solver_result{
        double vol = 0.0;
        int iterations = 0;
        IVstatus status = IVstatus::hit_max_iteration_count;
    };

    vol_solver_result vol_solver(double S0,  double K, double T, double r, double market_price, double sigma_start,  bs::OptionType option_type, int max_iterations = 50);
    double sigma_initial_guess(double price, double S0, double T);
}