#include "barrier_payoff.h"
#include "payoff.h"
#include <utility>
#include <stdexcept>
#include <cmath>
#include <algorithm>

payoffs::BarrierPayoff::BarrierPayoff(Direction direction, Type type, double barrier, std::unique_ptr<Payoff> inner, payoffs::Monitoring date_pattern):
    direction{direction}, type {type}, barrier {barrier}, inner_payoff {std::move(inner)}, date_pattern{date_pattern} {
        if (barrier<=0 || !std::isfinite(barrier))
            throw std::invalid_argument("Barrier level must be finite and positive!");
        if (inner_payoff == nullptr)
            throw std::invalid_argument ("inner must point to Payoff object");
    }

// Knock-out pays the inner payoff times the probability of no hit, knock-in the rest, so in + out equals the inner payoff on every path.
double payoffs::BarrierPayoff::evaluate (const payoffs::Path& path) const{    
    double no_hit_prob = no_hitting_probability(path);

    if (type == payoffs::Type::out)
        return inner_payoff->evaluate(path)*no_hit_prob;
    else
        return inner_payoff->evaluate(path)*(1-no_hit_prob);
}

// Probability that the path never touched the barrier, given its simulated points.
// 0 if any point is at or past the barrier; 1 if discrete and no point is.
// If continuous, the product over all steps of 1 - p, where
//   p = exp(-2 ln(B/S1) ln(B/S2) / I)
// is the Brownian bridge probability of touching B between two points, and I is the
// step variance. Exact in Black-Scholes, approximate in Heston.
double payoffs::BarrierPayoff::no_hitting_probability (const payoffs::Path& path) const{
    double cummulative_nohitting_probability{1.0};

    if (direction == payoffs::Direction::up){
        if (std::any_of(path.spots.begin(), path.spots.end(), [&](double val){return val>=barrier;}))
            return 0.0;
    }
    if (direction == payoffs::Direction::down){
        if (std::any_of(path.spots.begin(), path.spots.end(), [&](double val){return val<=barrier;}))
            return 0.0;
    }
    
    if (date_pattern == payoffs::Monitoring::discrete)
        return 1.0;

    if (path.step_variance.size() + 1 != path.spots.size())
        throw std::invalid_argument("BarrierPayoff: step_variance must have one entry fewer than spots");
    
    for (std::size_t i = 0; i<path.step_variance.size(); ++i){
        if (path.step_variance[i] <= 0.0) continue;   // no variance, so no crossing within the step
        double htting_prob_t = std::exp(-2*std::log(barrier/path.spots[i])*std::log(barrier/path.spots[i+1])/path.step_variance[i]);
        cummulative_nohitting_probability *= 1-htting_prob_t;
    }
    return cummulative_nohitting_probability;
}