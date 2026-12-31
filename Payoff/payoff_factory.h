#pragma once
#include "payoff.h"
#include "barrier_payoff.h"
#include <optional>
#include <memory>
#include <string>

namespace payoffs
{
    struct PayoffParams{
        double K;
        std::optional<double> barrier {};
        std::optional<payoffs::Monitoring> date_pattern {}; // barrier only; discrete if not set
        std::optional<std::vector<double>> contractual_average_dates {}; // Asian only; Must be provided for Asian, else error thrown
    };
    // This factory will take the params and return an unique pointer to payoff object //CallPayoff, PutPayoff or BarrierPayoff
    // This also throws on an unknown name or a missing barrier level
    std::unique_ptr<Payoff> make_payoff(const std::string& name, const PayoffParams&);
}