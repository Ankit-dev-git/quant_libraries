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
                iv::vol_solver_result implied_vol = iv::vol_solver(S0, K, T, r, price, iv::sigma_initial_guess(price, S0, T), OptionType::call);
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
                iv::vol_solver_result implied_vol = iv::vol_solver(S0, K, T, r, price, iv::sigma_initial_guess(price, S0, T), OptionType::put);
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