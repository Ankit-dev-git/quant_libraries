#include "barrier_payoff.h"
#include "payoff.h"
#include <utility>
#include <stdexcept>
#include <cmath>
#include <algorithm>

payoffs::BarrierPayoff::BarrierPayoff(Direction direction, Type type, double barrier, std::unique_ptr<Payoff> inner):
    direction{direction}, type {type}, barrier {barrier}, inner_payoff {std::move(inner)} {
        if (barrier<=0 || !std::isfinite(barrier))
            throw std::invalid_argument("Barrier level must be finite and positive!");
        if (inner_payoff == nullptr)
            throw std::invalid_argument ("inner must point to Payoff object");
    }

double payoffs::BarrierPayoff::evaluate (const payoffs::Path& path) const{
    bool hit {false};

    if (direction == payoffs::Direction::up){
        if (std::any_of(path.spots.begin(), path.spots.end(), [&](double val){return val>=barrier;}))
            hit = true;
    }
    if (direction == payoffs::Direction::down){
        if (std::any_of(path.spots.begin(), path.spots.end(), [&](double val){return val<=barrier;}))
            hit = true;
    }
    
    if ((type == payoffs::Type::in && hit) || (type == payoffs::Type::out && !hit))
        return inner_payoff->evaluate(path);
    else 
        return 0;
}
