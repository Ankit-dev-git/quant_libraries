#include "payoff.h"
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <cassert>

payoffs::CallPayoff::CallPayoff(double K): K{K}{
    if (K<=0 || !std::isfinite(K))
        throw std::invalid_argument ("K must be finite and positive!");
}

payoffs::PutPayoff::PutPayoff(double K): K{K}{
    if (K<=0 || !std::isfinite(K))
        throw std::invalid_argument ("K must be finite and positive!");
}

double payoffs::CallPayoff::evaluate(const payoffs::Path& path) const {
    assert(!path.spots.empty());
    return std::max(path.spots.back() - K, 0.0);
}

double payoffs::PutPayoff::evaluate(const payoffs::Path& path) const {
    assert(!path.spots.empty());
    return std::max(K - path.spots.back(), 0.0);
}



