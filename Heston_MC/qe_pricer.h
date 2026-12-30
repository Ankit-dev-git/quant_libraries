#pragma once

#include "modelparam_structs.h"
#include "payoff.h"
#include <cstdint>

namespace heston_mc{
    struct HestonMCPricerResult{
        double price,
            std_error;
    };  
// European call only for the below pricer. 
    HestonMCPricerResult heston_mc_pricer(const model_params::HestonParams& params, double K, int paths = 5000, int steps = 100, std::uint64_t seed = 1);

// For any other payoff, use the overload that takes a Payoff.
    HestonMCPricerResult heston_mc_pricer(const payoffs::Payoff&, const model_params::HestonParams& params, int paths = 5000, int steps = 100, std::uint64_t seed = 1);
}
