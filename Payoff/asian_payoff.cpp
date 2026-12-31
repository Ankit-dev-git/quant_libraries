#include "asian_payoff.h"
#include "payoff.h"
#include "payoff_factory.h"
#include <stdexcept>
#include <cmath>
#include <algorithm>

// constructor
payoffs::AsianPayoff::AsianPayoff(payoffs::AverageType mean_type, std::vector<double> contractual_average_dates, std::unique_ptr<payoffs::Payoff> inner_payoff): 
                                    mean_type{mean_type}, contractual_average_dates{contractual_average_dates}, inner{std::move(inner_payoff)}
    {
        if (contractual_average_dates.empty() || std::any_of(contractual_average_dates.begin(), contractual_average_dates.end(), [](const auto& x){return x <= 0;}))
            throw std::invalid_argument ("Atleast 1 data must be provided and dates must be non-negative!");
        if (inner == nullptr)
            throw std::invalid_argument ("inner must point to Payoff object");
}

// Asian evaluate function
double payoffs::AsianPayoff::evaluate(const payoffs::Path& path) const {
    if (path.dt <= 0 || !std::isfinite(*path.dt))
        throw std::invalid_argument ("dt cannot be empty or non-positive!");

    std::vector<std::size_t> date_indices {};

// contractual dates are in year. So dividing by step size will give the indices;
    for (const auto& date: contractual_average_dates){
        std::size_t date_index = static_cast<std::size_t>(std::lround(date/(*path.dt))); // rounding to the nearest possible date; the checks below reject dates off the grid".
        if (date_index >= path.spots.size())
            throw std::invalid_argument ("contractual dates provided is outside Maturity");
        else if (std::abs(date_index * (*path.dt) - date) > 1e-8)
            throw std::invalid_argument("averaging date is not on the simulation grid");    
        else
            date_indices.push_back(date_index);
    }

    double mean_price = 0;
    if (mean_type==payoffs::AverageType::am){
        for (const auto& ind: date_indices)
            mean_price+=path.spots[ind];
        mean_price/=date_indices.size();
    }

    else{
        double log_mean_price = 0.0;
        for (const auto& ind: date_indices)
            log_mean_price+=std::log(path.spots[ind]);
        log_mean_price /= date_indices.size();
        mean_price=std::exp(log_mean_price);
    }

    return inner->evaluate(payoffs::Path {.spots{mean_price}});
}
