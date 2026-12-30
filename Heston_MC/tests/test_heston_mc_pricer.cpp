#include <gtest/gtest.h>
#include "qe_scheme.h"
#include "qe_pricer.h"
#include "modelparam_structs.h"
#include "normal.h"
#include "fourier_pricer.h"
#include "characteristic_func.h"
#include "grid_builder.h"
#include "BS_price.h"
#include "payoff.h"
#include "payoff_factory.h"
#include <stdexcept>
#include <limits>
#include <vector>
#include <numeric>
#include <cmath>

TEST(HestonMCPricer, FourierCrossCheck){
// Robust case as the parameters violate Feller condition - 2κv̄ ≈ 0.16 < γ² ≈ 0.33 
    model_params::HestonParams heston_params {.S_0 = 100, .T = 1, .r = 0.05, .kappa = 2, .gamma = 0.5751, .v_bar = 0.0398, .v0 = 0.0398, .rho = -0.7};
    int N = 4096;
    double K = 100.0;
    fourier::CharacteristicFuncResult result_heston = fourier::charac_func_Heston(heston_params);
    fourier::GridParams grid_param = fourier::build_grid(result_heston, K, fourier::default_L, N);
    fourier::DensityResult heston_density = fourier::RecoverDensity(result_heston.charac_func, grid_param.du, grid_param.x_min, N);
    double put_price = fourier::put_price_from_density(heston_density, K, heston_params.r, heston_params.T);
    double call_price = put_price + heston_params.S_0 - K*std::exp(-heston_params.r*heston_params.T);

    heston_mc::HestonMCPricerResult result {heston_mc::heston_mc_pricer(heston_params, K, 100000, 50)};

    EXPECT_GT(result.std_error, 0.0) << "Heston MC std error: " << result.std_error;
    EXPECT_NEAR(call_price, result.price, 3*result.std_error) << "Fourier price: " << call_price << ", Heston MC price: " << result.price;
}

TEST(HestonMCPricer, MartingaleCheckDiscountedS){
// Robust case as the parameters violate Feller condition - 2κv̄ ≈ 0.16 < γ² ≈ 0.33 
    model_params::HestonParams heston_params {.S_0 = 100, .T = 1, .r = 0.05, .kappa = 2, .gamma = 0.5751, .v_bar = 0.0398, .v0 = 0.0398, .rho = -0.7};

// At K = 0, price is E[e^xT] * e^-rt, which is discounted value of Terminal price expectation
    heston_mc::HestonMCPricerResult result = heston_mc::heston_mc_pricer(heston_params, 0.0, 100000);
    double discounted_expected_sT = result.price;
    EXPECT_GT(result.std_error, 0.0);
    EXPECT_NEAR(discounted_expected_sT, heston_params.S_0, 3*result.std_error);
}

TEST(HestonMCPricer, BSReduction){
// At gamma = 0.01, heston impact would come from rho*gamma + O(gamma^2), which is smaller compared to 3*S.E (0.14). 
// As v0=vbar and gamma is small, the kappa factors impact is zero and the model reduced to BS.
    model_params::HestonParams heston_params {.S_0 = 100, .T = 10, .r = 0.05, .kappa = 2, .gamma = 0.01, .v_bar = 0.0398, .v0 = 0.0398, .rho = -0.7};
    double K1 = 100;
    heston_mc::HestonMCPricerResult result1 = heston_mc::heston_mc_pricer(heston_params, K1, 100000);
// The 0 is for initial time t0 which is zero in our case; 
    double bs_price1 = bs::option_price(OptionType::call, heston_params.S_0, K1, std::sqrt(heston_params.v0), 0, heston_params.T, heston_params.r);
    EXPECT_GT(result1.std_error, 0.0);
    EXPECT_NEAR(result1.price, bs_price1, result1.std_error*3);
}

// With the same seed, both pricers draw the same random numbers, so a call priced
// through the payoff route must match the old K version exactly. Catches errors in
// the path simulation (variance not reset per path, log price stored as price),
// which the in-out parity test cannot see.
TEST(HestonMCPricerUsingPayoff, NewPricerEqualOldPricer){
    double K = 100.0;
    model_params::HestonParams heston_params {.S_0 = 100, .T = 1, .r = 0.05, .kappa = 2, .gamma = 0.5751, .v_bar = 0.0398, .v0 = 0.0398, .rho = -0.7};
    // Building the product
    auto payoff_ptr = payoffs::make_payoff("call", payoffs::PayoffParams{.K = K});

    // Simulating the model and then using the product built to price
    heston_mc::HestonMCPricerResult payoff_route_result = heston_mc::heston_mc_pricer(*payoff_ptr, heston_params);
    double payoff_route_price = payoff_route_result.price;

    // Pricing the call the vanilla way
    heston_mc::HestonMCPricerResult heston_direct_result = heston_mc::heston_mc_pricer(heston_params, K);
    double heston_direct_price = heston_direct_result.price;
    
    EXPECT_DOUBLE_EQ(payoff_route_price, heston_direct_price);
    EXPECT_DOUBLE_EQ(payoff_route_result.std_error, heston_direct_result.std_error);
}

// On every path exactly one of knock-in and knock-out pays the call, so in + out = call
// on the same paths. The tolerance only covers rounding from summing in a different order.
// Doesn't detect barrier hits missed between time steps, as both sides miss the same ones.
TEST(HestonMCPricerUsingPayoff, InPlusOutEqualCall){
    double K = 100.0;
    model_params::HestonParams heston_params {.S_0 = 100, .T = 1, .r = 0.05, .kappa = 2, .gamma = 0.5751, .v_bar = 0.0398, .v0 = 0.0398, .rho = -0.7};
    auto call_payoff_ptr = payoffs::make_payoff("call", payoffs::PayoffParams{.K = K});
    double call_price = heston_mc::heston_mc_pricer(*call_payoff_ptr, heston_params).price;
    auto up_and_out_call_payoff_ptr = payoffs::make_payoff("up_and_out_call", payoffs::PayoffParams{.K = K, .barrier = 110});
    double up_and_out_call_price = heston_mc::heston_mc_pricer(*up_and_out_call_payoff_ptr, heston_params).price;
    auto up_and_in_call_payoff_ptr = payoffs::make_payoff("up_and_in_call", payoffs::PayoffParams{.K = K, .barrier = 110});
    heston_mc::HestonMCPricerResult up_and_in_call_result = heston_mc::heston_mc_pricer(*up_and_in_call_payoff_ptr, heston_params);
    double up_and_in_call_price = up_and_in_call_result.price;
    
    // To confirm that the barrier are hit on some paths
    EXPECT_GT(up_and_in_call_price, 0.0);
    // To confirm that the barrier are not hit on some paths
    EXPECT_GT(up_and_out_call_price, 0.0);
    EXPECT_NEAR(call_price, up_and_in_call_price + up_and_out_call_price, 1e-10);
}

// With v0 = v_bar, rho = 0 and almost no vol of vol, variance stays at 0.04 and Heston
// reduces to Black-Scholes with 20% vol. The continuous up-and-out call must match the
// exact price 1.1050 within 3 standard errors (about 0.04). The discrete one must be
// clearly higher, because it misses hits between steps.
TEST(HestonMCPricerUsingPayoff, BarrierBlackScholesLimit){
// At gamma = 1e-4, heston impact would come from rho*gamma + O(gamma^2), which is smaller compared to 3*S.E (0.04). 
// As v0=vbar and gamma is small, the kappa factors impact is zero and the model reduced to BS.
    model_params::HestonParams heston_params {.S_0 = 100, .T = 1, .r = 0.0, .kappa = 2, .gamma = 1e-4, .v_bar = 0.04, .v0 = 0.0398, .rho = 0};
    double K = 100;

    auto up_and_out_call_payoff_cont = payoffs::make_payoff("up_and_out_call", payoffs::PayoffParams{.K = K, .barrier = 120, .date_pattern = payoffs::Monitoring::continuous});
    heston_mc::HestonMCPricerResult up_and_out_call_cont_result = heston_mc::heston_mc_pricer(*up_and_out_call_payoff_cont, heston_params, 50000, 50);
 
    auto up_and_out_call_payoff_disc = payoffs::make_payoff("up_and_out_call", payoffs::PayoffParams{.K = K, .barrier = 120});
    heston_mc::HestonMCPricerResult up_and_out_call_disc_result = heston_mc::heston_mc_pricer(*up_and_out_call_payoff_disc, heston_params, 50000, 50);

    EXPECT_NEAR(up_and_out_call_cont_result.price, 1.1050, 3*up_and_out_call_cont_result.std_error);
    EXPECT_GT(up_and_out_call_disc_result.price - up_and_out_call_cont_result.price, 0.2);
}