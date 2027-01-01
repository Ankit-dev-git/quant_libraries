#include "vol_solver.h"
#include "normal.h"
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <numbers>

constexpr double vega_tolerance = 1e-5;

double iv::sigma_initial_guess(double price, double S0, double T){
    if ( T<=0 || !std::isfinite(T) || S0<=0 || !std::isfinite(S0) || price<0 || !std::isfinite(price) )
        throw std::invalid_argument("T and S0 must be finite and positive; price must be non-negative and finite");

    return std::sqrt(2*std::numbers::pi)*price/(S0*std::sqrt(T));
}

iv::vol_solver_result iv::vol_solver(double S0,  double K, double T, double r, double market_price, double sigma_start,  bs::OptionType option_type, int max_iterations){
    iv::vol_solver_result result;
    double discounted_K = K*std::exp(-r*T);

    if (option_type == bs::OptionType::call){
        if (market_price <= std::max(S0 - discounted_K, 0.0) || market_price >= S0){
            result.status = iv::IVstatus::price_outside_bound;
            return result;
        }
    }
    else{
        if (market_price <= std::max(discounted_K - S0, 0.0) || market_price >= discounted_K){
            result.status = iv::IVstatus::price_outside_bound;
            return result;
        }
    }

    double sigma_low = 1e-4, sigma_high = 5;
    double sigma_newton = 0, error = 0, vega = 0;
    double error_tolerance = 1e-10*S0;

    while (bs::option_price(option_type, S0, K, sigma_high, 0, T, r) < market_price)
        sigma_high *= 10;

    if (sigma_start < sigma_low || sigma_start > sigma_high)
        sigma_start = (sigma_low + sigma_high)/2;
    
    double sigma = sigma_start;

    for (int i = 0; i<max_iterations; ++i){
        error = bs::option_price(option_type, S0, K, sigma, 0, T, r) - market_price;
        
        if (std::abs(error) < error_tolerance){
            result.iterations = i+1;
            result.status = iv::IVstatus::converged;
            result.vol = sigma;
            return result;
        }
            
        if (error > 0)
            sigma_high = sigma;
        
        if (error < 0)
            sigma_low = sigma;

        vega = S0*normal::norm_pdf(bs::d1(S0, K, sigma, 0, T, r)) * std::sqrt(T);
        if (vega > vega_tolerance){
        // Newton candidate
            sigma_newton = sigma - error/vega;
        
            if (sigma_newton > sigma_low && sigma_newton < sigma_high)
                sigma = sigma_newton;
            else
                sigma = (sigma_low + sigma_high)/2;
        }
        else
            sigma = (sigma_low + sigma_high)/2;
        
    }
    result.iterations = max_iterations;
    result.vol = sigma;
    return result;
}