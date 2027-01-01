#include <gtest/gtest.h>
#include <unsupported/Eigen/NonLinearOptimization>
#include <unsupported/Eigen/NumericalDiff>
#include <cmath>
#include <vector>
#include "heston_calibration.h"
#include "vol_solver.h"
#include "fourier_pricer.h"
#include "characteristic_func.h"
#include "density_recovery.h"
#include "grid_builder.h"
#include "market_quotes.h"
#include "BS_price.h"
#include <iostream>

/*
 * Per option i: (K_i, T_i) -> market implied vol sigma_i^mkt.
 * I provide: the data, inputs() = 5 (kappa, v_bar, gamma, rho, v0),
 *   values() = m options, and operator() filling
 *   fvec(i) = model implied vol(theta; K_i, T_i) - sigma_i^mkt.
 * Eigen provides: the Jacobian (NumericalDiff) and the LM steps; minimize()
 *   overwrites theta with the calibrated params and returns the status.
 */

namespace{
    auto y = [](double x){
            return 2*std::exp(0.5*x);
        };

// Function to generate synthetic market quotes. Theta_star is the actual theta, which our model needs to calibrate to;

    [[maybe_unused]] std::vector<heston_calibration::OptionQuote> make_synthetic_quotes(double S0, double r, heston_calibration::ThetaParams theta_star){
        std::vector<heston_calibration::OptionQuote> option_quotes;
        constexpr int N = 1024;
        std::vector<double> T_vec {1, 2, 5, 10};
        for (const auto& T: T_vec){
            double F = S0*std::exp(r*T);
            std::vector<double> K_vec_call_OTM {F, 1.1*F, 1.2*F}, K_vec_put_OTM {0.8*F, 0.9*F};

            for (const auto& K: K_vec_call_OTM){
                fourier::HestonParams heston_params {.S_0 = S0, .T = T, .r = r, .kappa = theta_star.kappa, .gamma = theta_star.gamma, .v_bar = theta_star.v_bar, 
                    .v0 = theta_star.v0, .rho = theta_star.rho};
                fourier::CharacteristicFuncResult result_heston = fourier::charac_func_Heston(heston_params);
                fourier::GridParams grid_param = fourier::build_grid(result_heston, K, fourier::default_L, N);
                fourier::DensityResult heston_density = fourier::RecoverDensity(result_heston.charac_func, grid_param.du, grid_param.x_min, N);
                double put_price = fourier::put_price_from_density(heston_density, K, heston_params.r, heston_params.T);
                double price = put_price + S0 - K*std::exp(-r*T);
                iv::vol_solver_result implied_vol = iv::vol_solver(S0, K, T, r, price, iv::sigma_initial_guess(price, S0, T), bs::OptionType::call);
                if (implied_vol.status == iv::IVstatus::converged)
                    option_quotes.push_back({K, T, implied_vol.vol});
                else
                    ADD_FAILURE() << "Not converged at K = " << K << " and T = " << T << " with status: " << static_cast<int>(implied_vol.status);
            }

            for (const auto& K: K_vec_put_OTM){
                fourier::HestonParams heston_params {.S_0 = S0, .T = T, .r = r, .kappa = theta_star.kappa, .gamma = theta_star.gamma, .v_bar = theta_star.v_bar, 
                    .v0 = theta_star.v0, .rho = theta_star.rho};
                fourier::CharacteristicFuncResult result_heston = fourier::charac_func_Heston(heston_params);
                fourier::GridParams grid_param = fourier::build_grid(result_heston, K, fourier::default_L, N);
                fourier::DensityResult heston_density = fourier::RecoverDensity(result_heston.charac_func, grid_param.du, grid_param.x_min, N);
                double price = fourier::put_price_from_density(heston_density, K, heston_params.r, heston_params.T);
                iv::vol_solver_result implied_vol = iv::vol_solver(S0, K, T, r, price, iv::sigma_initial_guess(price, S0, T), bs::OptionType::put);
                if (implied_vol.status == iv::IVstatus::converged)
                    option_quotes.push_back({K, T, implied_vol.vol});
                else
                    ADD_FAILURE() << "Not converged at K = " << K << " and T = " << T << " with status: " << static_cast<int>(implied_vol.status);
            }
        }
        
    return option_quotes;
    }

    
    struct ExpModelFunctor{
    // In the heston option solver, x_vals are the different options strike and maturity (K, T). y_vals are the sigma_bs for each option. 
    // Each quote i is described by strike and maturity, and its target is the market implied vol
    // The residual is model imp vol - market imp vol; 
        std::vector<double> x_vals, y_vals;

        ExpModelFunctor(double N =10.0){
            double x_curr ;
            for (int i = 0; i<N; ++i){
                x_curr = 0 + i*2/N;
                x_vals.push_back(x_curr);
                y_vals.push_back(y(x_curr));
            }
        }
    
    // Eigen sees only the contract names: Scalar, InputType, ValueType,
    // JacobianType, Inputs/ValuesAtCompileTime, inputs(), values(), operator().
    // Data members (here x_vals/y_vals; in Heston, a vector<Quote>) are ours —
    // Eigen never touches them; operator() uses them to fill fvec = r(theta).

        using Scalar = double;
        using InputType = Eigen::VectorXd;
        using ValueType = Eigen::VectorXd;
        using JacobianType = Eigen::MatrixXd;
        static constexpr int InputsAtCompileTime = Eigen::Dynamic;
        static constexpr int ValuesAtCompileTime = Eigen::Dynamic;
        
        int inputs() const{
            return 2;
        }
        
        int values() const{
            return static_cast<int>(x_vals.size());
        }
    
    // fvec is the residual vector r. For Heston, operator() fills fvec(i) = model vol − market vol of option i at (K_i, T_i) for the current theta. 
    // Eigen minimises ½‖r‖² over theta, updating theta in place.
        int operator()(const InputType& params, ValueType& fvec) const {
            for (int i = 0; i<values(); ++i)
                fvec[i] = params[0]*std::exp(params[1]*x_vals[i]) - y_vals[i];
            return 0;
        }
    };
}

TEST(HestonCalibration, RecoverParameters){
    ExpModelFunctor functor{};
    Eigen::NumericalDiff<ExpModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<ExpModelFunctor>> lm{numerical_diff};
    Eigen::VectorXd params (2);
    params<< 1.0, 1.0;
    lm.minimize(params);
    EXPECT_NEAR(params[0], 2.0, 1e-6);
    EXPECT_NEAR(params[1], 0.5, 1e-6);
}

TEST(HestonCalibration, ResidualNearZero){
    ExpModelFunctor functor{};
    Eigen::NumericalDiff<ExpModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<ExpModelFunctor>> lm{numerical_diff};
    Eigen::VectorXd params(2);
    params << 1.0, 1.0;
    lm.minimize(params);
    EXPECT_LT(0.5 * lm.fnorm * lm.fnorm, 1e-10);   // fnorm = ||r||
}

TEST(HestonCalibration, ConvergedStatus){
    ExpModelFunctor functor{};
    Eigen::NumericalDiff<ExpModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<ExpModelFunctor>> lm{numerical_diff};
    Eigen::VectorXd params(2);
    params << 1.0, 1.0;
    auto status = lm.minimize(params);
    using namespace Eigen::LevenbergMarquardtSpace;
    bool converged = status == RelativeReductionTooSmall
                  || status == RelativeErrorTooSmall
                  || status == RelativeErrorAndReductionTooSmall;
    EXPECT_TRUE(converged) << "LM status = " << static_cast<int>(status);
}

TEST(HestonCalibration, CalibrateAtTrueParams){
    constexpr double S0 = 100, r = 0.05;
// The below is the original theta parameters, from which we create the market vol. Our parameters should calibrate to them post Newton Gauss LM optimization;
    heston_calibration::ThetaParams theta_star {.v0 = 0.03, .v_bar = 0.0398, .rho = -0.7, .kappa = 2, .gamma = 0.5751};
    auto quotes = make_synthetic_quotes(S0, r, theta_star);
// Below, we are passing theta_star (final theta) as the initial theta to check if plumnbing works
    auto result = heston_calibration::heston_param_calibration(S0, r, theta_star, quotes);
    // Since grids are market-sized (4 Dec), θ* is no longer the functor's exact minimum (different grids
    // from the generator), so LM moves slightly off θ*. Same tolerances as the recovery tests;
    // kappa and v_bar relative because the kappa–v_bar direction is the poorly identified one.
    EXPECT_NEAR(result.theta_params_final.v0,    theta_star.v0,    1e-3) << "eigen_code: " << result.eigen_code;
    EXPECT_NEAR(result.theta_params_final.v_bar, theta_star.v_bar, 1e-3);
    EXPECT_NEAR(result.theta_params_final.rho,   theta_star.rho,   1e-3);
    EXPECT_NEAR(result.theta_params_final.kappa / theta_star.kappa, 1.0, 0.10);
    EXPECT_NEAR(result.theta_params_final.v_bar / theta_star.v_bar, 1.0, 0.10);
    // Tolerances reflect a ~1e-5 vol pricing floor: quotes come from Heston-cumulant grids (generator),
    // the functor prices on grids sized from market vol (BS shape, x2 width). Not a resolution effect:
    // N = 2048 on both sides left it unchanged (4 Dec). ~0.001 vol points, ~100x below bid-ask.
    EXPECT_LT(result.rmse, 1e-5);
}

TEST(HestonCalibration, RecoverFromPerturbedStart){
    constexpr double S0 = 100, r = 0.05;
    heston_calibration::ThetaParams theta_star {.v0 = 0.03, .v_bar = 0.0398, .rho = -0.7, .kappa = 2, .gamma = 0.5751};
    auto quotes = make_synthetic_quotes(S0, r, theta_star);

    // Start ~20% away from the truth in every parameter (rho kept well inside (-1, 1)).
    heston_calibration::ThetaParams theta_start {.v0 = 0.036, .v_bar = 0.032, .rho = -0.56, .kappa = 2.4, .gamma = 0.46};
    auto result = heston_calibration::heston_param_calibration(S0, r, theta_start, quotes);

    // The fit itself: must converge (Eigen codes 1-3) and reproduce the surface.
    EXPECT_EQ(result.final_status, heston_calibration::CalibrationStatus::converged) << "eigen_code: " << result.eigen_code;
    // Since grids are market-sized (4 Dec), θ* is no longer the functor's exact minimum (different grids
    // from the generator), so LM moves slightly off θ*. Same tolerances as the recovery tests;
    // kappa and v_bar relative because the kappa–v_bar direction is the poorly identified one.
    EXPECT_LT(result.rmse, 1e-5);
    EXPECT_LT(result.max_error, 3*1e-5);

    EXPECT_NEAR(result.theta_params_final.v0,  theta_star.v0,  1e-3);   // short-end ATM level
    EXPECT_NEAR(result.theta_params_final.rho, theta_star.rho, 1e-3);   // skew
    EXPECT_NEAR(result.theta_params_final.gamma, theta_star.gamma, 1e-2); // curvature
    EXPECT_NEAR(result.theta_params_final.kappa / theta_star.kappa, 1.0, 0.10);  
    EXPECT_NEAR(result.theta_params_final.v_bar / theta_star.v_bar, 1.0, 0.10);

    // nfev is the number of evals required.
    std::cout << "eigen_code " << result.eigen_code << " nfev " << result.nfev << " rmse " << result.rmse << " max_err " << result.max_error
            << " | v0 " << result.theta_params_final.v0 << " v_bar " << result.theta_params_final.v_bar << " rho " << result.theta_params_final.rho
            << " kappa " << result.theta_params_final.kappa << " gamma " << result.theta_params_final.gamma << '\n';
}

TEST(HestonCalibration, RecoverFromFarStart){
    constexpr double S0 = 100, r = 0.05;
    heston_calibration::ThetaParams theta_star {.v0 = 0.03, .v_bar = 0.0398, .rho = -0.7, .kappa = 2, .gamma = 0.5751};
    auto quotes = make_synthetic_quotes(S0, r, theta_star);

    // Start from far from the original theta;
    heston_calibration::ThetaParams theta_start {.v0 = 0.09, .v_bar = 0.012, .rho = 0.0, .kappa = 0.6, .gamma = 1.15};
    auto result = heston_calibration::heston_param_calibration(S0, r, theta_start, quotes);

    // The fit itself: must converge (Eigen codes 1-3) and reproduce the surface.
    EXPECT_EQ(result.final_status, heston_calibration::CalibrationStatus::converged) << "eigen_code: " << result.eigen_code;
    // Since grids are market-sized (4 Dec), θ* is no longer the functor's exact minimum (different grids
    // from the generator), so LM moves slightly off θ*. Same tolerances as the recovery tests;
    // kappa and v_bar relative because the kappa–v_bar direction is the poorly identified one.
    EXPECT_LT(result.rmse, 1e-5);
    EXPECT_LT(result.max_error, 3*1e-5);

    EXPECT_NEAR(result.theta_params_final.v0,  theta_star.v0,  1e-3);   // short-end ATM level
    EXPECT_NEAR(result.theta_params_final.rho, theta_star.rho, 1e-3);   // skew
    EXPECT_NEAR(result.theta_params_final.gamma, theta_star.gamma, 1e-2); // curvature
    EXPECT_NEAR(result.theta_params_final.kappa / theta_star.kappa, 1.0, 0.10);  
    EXPECT_NEAR(result.theta_params_final.v_bar / theta_star.v_bar, 1.0, 0.10);

    // nfev is the number of evals required.
    std::cout << "eigen_code " << result.eigen_code << " nfev " << result.nfev << " rmse " << result.rmse << " max_err " << result.max_error
            << " | v0 " << result.theta_params_final.v0 << " v_bar " << result.theta_params_final.v_bar << " rho " << result.theta_params_final.rho
            << " kappa " << result.theta_params_final.kappa << " gamma " << result.theta_params_final.gamma << '\n';
}

TEST(HestonCalibration, InitialGuessNearTruth){
    constexpr double S0 = 100, r = 0.05;
    heston_calibration::ThetaParams theta_star {.v0 = 0.03, .v_bar = 0.0398, .rho = -0.7, .kappa = 2, .gamma = 0.5751};
    auto quotes = make_synthetic_quotes(S0, r, theta_star);

    // Heuristic start from market quotes only (no theta*): must be valid and in the right region, not exact.
    heston_calibration::ThetaParams theta_start = heston_calibration::initial_guess(S0, r, quotes);

    // All values finite and inside the Heston domain.
    ASSERT_TRUE(std::isfinite(theta_start.v0) && std::isfinite(theta_start.v_bar) && std::isfinite(theta_start.rho)
                && std::isfinite(theta_start.kappa) && std::isfinite(theta_start.gamma));
    EXPECT_GT(theta_start.v0, 0.0);
    EXPECT_GT(theta_start.v_bar, 0.0);

    // v0 from the T = 1 ATM vol: already mixed towards v_bar, so biased high (~ +19%).
    EXPECT_NEAR(theta_start.v0 / theta_star.v0, 1.0, 0.25);
    // v_bar from the T = 10 ATM vol: still carries a little v0 weight (~ -1%).
    EXPECT_NEAR(theta_start.v_bar / theta_star.v_bar, 1.0, 0.25);
    // kappa from bisection at T_mid using the biased v0/v_bar (~ 1.5 vs 2): inside the bracket, within 50%.
    EXPECT_GT(theta_start.kappa, 0.01);
    EXPECT_LT(theta_start.kappa, 20.0);
    // rho from the short-T skew formula: sign is reliable, magnitude is dampened at T = 1; clamp at -0.9.
    EXPECT_LT(theta_start.rho, 0.0);
    EXPECT_GE(theta_start.rho, -0.9);
    // gamma is the documented default (skew only pins rho*gamma).
    EXPECT_DOUBLE_EQ(theta_start.gamma, 0.5);
}

TEST(HestonCalibration, CalibrateFromInitialGuess){
    constexpr double S0 = 100, r = 0.05;
    heston_calibration::ThetaParams theta_star {.v0 = 0.03, .v_bar = 0.0398, .rho = -0.7, .kappa = 2, .gamma = 0.5751};
    auto quotes = make_synthetic_quotes(S0, r, theta_star);

    // Start from initial guess theta
    heston_calibration::ThetaParams theta_start = heston_calibration::initial_guess(S0, r, quotes);
    auto result = heston_calibration::heston_param_calibration(S0, r, theta_start, quotes);

    // The fit itself: must converge (Eigen codes 1-3) and reproduce the surface.
    EXPECT_EQ(result.final_status, heston_calibration::CalibrationStatus::converged) << "eigen_code: " << result.eigen_code;
    // Since grids are market-sized (4 Dec), θ* is no longer the functor's exact minimum (different grids
    // from the generator), so LM moves slightly off θ*. Same tolerances as the recovery tests;
    // kappa and v_bar relative because the kappa–v_bar direction is the poorly identified one.
    EXPECT_LT(result.rmse, 1e-5);
    EXPECT_LT(result.max_error, 3*1e-5);

    EXPECT_NEAR(result.theta_params_final.v0,  theta_star.v0,  1e-3);   // short-end ATM level
    EXPECT_NEAR(result.theta_params_final.rho, theta_star.rho, 1e-3);   // skew
    EXPECT_NEAR(result.theta_params_final.gamma, theta_star.gamma, 1e-2); // curvature
    EXPECT_NEAR(result.theta_params_final.kappa / theta_star.kappa, 1.0, 0.10);  
    EXPECT_NEAR(result.theta_params_final.v_bar / theta_star.v_bar, 1.0, 0.10);

    // nfev is the number of evals required.
    std::cout << "eigen_code " << result.eigen_code << " nfev " << result.nfev << " rmse " << result.rmse << " max_err " << result.max_error
            << " | v0 " << result.theta_params_final.v0 << " v_bar " << result.theta_params_final.v_bar << " rho " << result.theta_params_final.rho
            << " kappa " << result.theta_params_final.kappa << " gamma " << result.theta_params_final.gamma << '\n';
}

// One quote (T = 5, ATM-forward) is made wrong by +1 vol point; the other 19 agree on theta_star.
// Run A gives it weight 0.01: the fit ignores it, recovers theta_star, and misses it by the full point.
// Run B (control) gives it weight 1: the fit bends towards it, so max error and RMSE are LOWER than in
// run A, but kappa and gamma move away from theta_star (measured: kappa 2.16, gamma 0.60).
// Hence the test checks parameter recovery, not which run has the smaller error.
// It also checks that rmse and max_error are reported unweighted (max error ~0.01, not ~0.0001).
TEST(HestonCalibration, LowWeightIgnoresBadQuote){
    constexpr double S0 = 100, r = 0.05;
    heston_calibration::ThetaParams theta_star {.v0 = 0.03, .v_bar = 0.0398, .rho = -0.7, .kappa = 2, .gamma = 0.5751};

    auto quotes = make_synthetic_quotes(S0, r, theta_star);
    const auto bad_quote = quotes.size()/2;
    quotes[bad_quote].vol += 0.01;

    auto quotes_copy = quotes;
    quotes_copy[bad_quote].weight = 0.01;

    // Same start for both runs, so the weight is the only difference.
    heston_calibration::ThetaParams theta_start = heston_calibration::initial_guess(S0, r, quotes);

    auto result_runA = heston_calibration::heston_param_calibration(S0, r, theta_start, quotes_copy); // low weight
    auto result_runB = heston_calibration::heston_param_calibration(S0, r, theta_start, quotes);      // control: full weight

    auto print_result = [](const char* name, const heston_calibration::HestonCalResult& result){
        std::cout << name << ": eigen_code " << result.eigen_code << " nfev " << result.nfev
                  << " rmse " << result.rmse << " max_err " << result.max_error
                  << " | v0 " << result.theta_params_final.v0 << " v_bar " << result.theta_params_final.v_bar
                  << " rho " << result.theta_params_final.rho << " kappa " << result.theta_params_final.kappa
                  << " gamma " << result.theta_params_final.gamma << '\n';
    };
    print_result("runA", result_runA);
    print_result("runB", result_runB);

    EXPECT_EQ(result_runA.final_status, heston_calibration::CalibrationStatus::converged) << "eigen_code: " << result_runA.eigen_code;
    EXPECT_EQ(result_runB.final_status, heston_calibration::CalibrationStatus::converged) << "eigen_code: " << result_runB.eigen_code;

    // Run A stays on the true surface, so the bad quote still misses by the full point.
    // Errors are reported unweighted: rmse = sqrt(0.01^2 / 20) = 0.002236.
    EXPECT_NEAR(result_runA.max_error, 0.01, 1e-4);
    EXPECT_NEAR(result_runA.rmse, 0.002236, 2e-5);

    // Run A recovers theta_star; same tolerances as the recovery tests.
    EXPECT_NEAR(result_runA.theta_params_final.v0,  theta_star.v0,  1e-3);
    EXPECT_NEAR(result_runA.theta_params_final.rho, theta_star.rho, 1e-3);
    EXPECT_NEAR(result_runA.theta_params_final.gamma, theta_star.gamma, 1e-2);
    EXPECT_NEAR(result_runA.theta_params_final.kappa / theta_star.kappa, 1.0, 0.10);
    EXPECT_NEAR(result_runA.theta_params_final.v_bar / theta_star.v_bar, 1.0, 0.10);

    // At full weight the same quote pulls theta away, so the weight is what protects run A.
    EXPECT_GT(std::abs(result_runB.theta_params_final.kappa - theta_star.kappa),
              std::abs(result_runA.theta_params_final.kappa - theta_star.kappa));
    EXPECT_GT(std::abs(result_runB.theta_params_final.gamma - theta_star.gamma),
              std::abs(result_runA.theta_params_final.gamma - theta_star.gamma));
}

// kappa held fixed at its true value (2.0): the other four parameters must still be recovered.
// The start comes from initial_guess, whose kappa (~0.76) is far from 2, so getting back exactly 2
// proves the fixed value was used. With kappa free, LM lands at 1.9973 instead.
TEST(HestonCalibration, FixedKappaAtTruth){
    constexpr double S0 = 100, r = 0.05;
    heston_calibration::ThetaParams theta_star {.v0 = 0.03, .v_bar = 0.0398, .rho = -0.7, .kappa = 2, .gamma = 0.5751};
    auto quotes = make_synthetic_quotes(S0, r, theta_star);

    heston_calibration::ThetaParams theta_start = heston_calibration::initial_guess(S0, r, quotes);
    // Fixed at the true value, so theta_star is still reachable.
    auto result = heston_calibration::heston_param_calibration(S0, r, theta_start, quotes, 2.0);

    // Must converge (Eigen codes 1-3) and reproduce the surface down to the pricing floor (~5e-6 vol),
    // which comes from the quotes and the calibrator using different Fourier grids.
    EXPECT_EQ(result.final_status, heston_calibration::CalibrationStatus::converged) << "eigen_code: " << result.eigen_code;
    EXPECT_LT(result.rmse, 1e-5);
    EXPECT_LT(result.max_error, 3*1e-5);

    // Exact: the fixed value is returned as given, never passed through log/exp.
    EXPECT_DOUBLE_EQ(result.theta_params_final.kappa, 2.0);

    // The four free parameters, same tolerances as the recovery tests.
    EXPECT_NEAR(result.theta_params_final.v0,  theta_star.v0,  1e-3);           // short-end ATM level
    EXPECT_NEAR(result.theta_params_final.v_bar / theta_star.v_bar, 1.0, 0.10); // long-end ATM level
    EXPECT_NEAR(result.theta_params_final.rho, theta_star.rho, 1e-3);           // skew
    EXPECT_NEAR(result.theta_params_final.gamma, theta_star.gamma, 1e-2);       // curvature

    // Measured 23 Dec 2026 (Release): eigen_code 3, nfev 31, rmse 5.88e-6, max_err 1.31e-5
    // v0 0.03002, v_bar 0.03981, rho -0.6992, gamma 0.5760
    // RMSE is slightly above the free-kappa fit (5.37e-6): one parameter fewer to absorb the grid mismatch.
    std::cout << "eigen_code " << result.eigen_code << " nfev " << result.nfev << " rmse " << result.rmse << " max_err " << result.max_error
            << " | v0 " << result.theta_params_final.v0 << " v_bar " << result.theta_params_final.v_bar << " rho " << result.theta_params_final.rho
            << " kappa " << result.theta_params_final.kappa << " gamma " << result.theta_params_final.gamma << '\n';
}

// Wrong kappa: gamma rises and v_bar falls to compensate. The misfit is clear against the ~5e-6
// pricing floor (> 1e-4) but small in market terms (< 2e-3), so RMSE alone would not expose it in noisy quotes.
TEST(HestonCalibration, WrongFixedKappaAbsorbedByGammaAndVbar){
    constexpr double S0 = 100, r = 0.05;
    heston_calibration::ThetaParams theta_star {.v0 = 0.03, .v_bar = 0.0398, .rho = -0.7, .kappa = 2, .gamma = 0.5751};
    auto quotes = make_synthetic_quotes(S0, r, theta_star);

    // Start from initial guess theta
    heston_calibration::ThetaParams theta_start = heston_calibration::initial_guess(S0, r, quotes);
    // Kappa is fixed at 4.0 which will make other parameters adjust to minimize RMSE
    auto result = heston_calibration::heston_param_calibration(S0, r, theta_start, quotes, 4.0);

    // The fit itself: must converge (Eigen codes 1-3) and reproduce the surface.
    EXPECT_EQ(result.final_status, heston_calibration::CalibrationStatus::converged) << "eigen_code: " << result.eigen_code;

    EXPECT_LT(result.rmse, 2e-3);
    EXPECT_GT(result.rmse, 1e-4);

    EXPECT_GT(result.theta_params_final.gamma/theta_star.gamma, 1.0); // curvature
    EXPECT_DOUBLE_EQ(result.theta_params_final.kappa, 4.0);  
    EXPECT_LT(result.theta_params_final.v_bar / theta_star.v_bar, 1.0);

    // Measured 23 Dec 2026 (Release): eigen_code 1, nfev 31, rmse 9.43e-4, max_err 2.06e-3
    // v0 0.0311, v_bar 0.0386, rho -0.677, kappa 4 (fixed), gamma 1.02
    // With kappa held at twice its true value, gamma nearly doubles (0.575 -> 1.02) and v_bar falls (0.0398 -> 0.0386) to compensate, leaving a misfit of only ~9 bp of vol. 
    // That is ~175x the pricing floor (RMSE seen at kappa = 2 is 5.4e-6), but would be hard to see inside a typical bid-ask, so a small RMSE does not prove kappa is right.
    std::cout << "eigen_code " << result.eigen_code << " nfev " << result.nfev << " rmse " << result.rmse << " max_err " << result.max_error
            << " | v0 " << result.theta_params_final.v0 << " v_bar " << result.theta_params_final.v_bar << " rho " << result.theta_params_final.rho
            << " kappa " << result.theta_params_final.kappa << " gamma " << result.theta_params_final.gamma << '\n';
}

TEST(MarketQuotes, RecoversVolAndWeight){
    double bid_price = bs::option_price(bs::OptionType::call, 100.0, 105, 0.19, 0, 1, 0);
    double ask_price = bs::option_price(bs::OptionType::call, 100.0, 105, 0.21, 0, 1, 0);
    heston_calibration::MarketQuote market_quote {.T = 1.0, .K_scaled = 105,  .bid_scaled = bid_price, .ask_scaled = ask_price, .type = bs::OptionType::call};
    std::optional<heston_calibration::OptionQuote> option_quote = heston_calibration::creating_optionquote_from_market_quote(market_quote);

    ASSERT_TRUE(option_quote.has_value());
    EXPECT_NEAR((*option_quote).vol, 0.2, 1e-3); // Given bid has 0.19 and ask has 0.21 vol, option vol obtained through mid should be near 0.20
    EXPECT_NEAR((*option_quote).weight, 50, 0.5); // Given weight would be 1/(0.21-0.19) = 1/0.02 = 50.0
}