#include <gtest/gtest.h>
#include "normal.h"
#include <cmath>
#include <limits>
#include "BS_price.h"
#include "vol_solver.h"

#include <gtest/gtest.h>
#include <cmath>
#include "vol_solver.h"
#include "BS_price.h"

TEST(VolSolver, RoundTripOTMCall){
    double S0 = 100, K = 110, T = 1, r = 0.05, sigma = 0.25;
    double price = bs::option_price(bs::OptionType::call, S0, K, sigma, 0, T, r);
    iv::vol_solver_result result = iv::vol_solver(S0, K, T, r, price, iv::sigma_initial_guess(price, S0, T), bs::OptionType::call);
    EXPECT_EQ(result.status, iv::IVstatus::converged);
    EXPECT_NEAR(result.vol, sigma, 1e-6);
}

TEST(VolSolver, RoundTripOTMPut){
    double S0 = 100, K = 90, T = 1, r = 0.05, sigma = 0.25;
    double price = bs::option_price(bs::OptionType::put, S0, K, sigma, 0, T, r);
    iv::vol_solver_result result = iv::vol_solver(S0, K, T, r, price, iv::sigma_initial_guess(price, S0, T), bs::OptionType::put);
    EXPECT_EQ(result.status, iv::IVstatus::converged);
    EXPECT_NEAR(result.vol, sigma, 1e-6);
}

// Wing: ATM guess ~0.0009 where vega ~ 0, so the first steps must bisect.
TEST(VolSolver, WingCallUsesFallback){
    double S0 = 100, K = 130, T = 0.1, r = 0.05, sigma = 0.30;
    double price = bs::option_price(bs::OptionType::call, S0, K, sigma, 0, T, r);
    iv::vol_solver_result result = iv::vol_solver(S0, K, T, r, price, iv::sigma_initial_guess(price, S0, T), bs::OptionType::call);
    EXPECT_EQ(result.status, iv::IVstatus::converged);
    EXPECT_NEAR(result.vol, sigma, 1e-4);
}

TEST(VolSolver, PriceAboveUpperBound){
    double S0 = 100, K = 110, T = 1, r = 0.05;
    iv::vol_solver_result result = iv::vol_solver(S0, K, T, r, 101.0, 0.2, bs::OptionType::call);
    EXPECT_EQ(result.status, iv::IVstatus::price_outside_bound);
}