#include "heston_calibration.h"
#include "vol_solver.h"
#include "fourier_pricer.h"
#include "characteristic_func.h"
#include "density_recovery.h"
#include "grid_builder.h"
#include <unsupported/Eigen/NonLinearOptimization>
#include <unsupported/Eigen/NumericalDiff>
#include <cmath>
#include <cassert>

// Residual functor (data + constructor). Defined only in this .cpp, in an
// anonymous namespace, so Eigen stays a PRIVATE dependency and never
// appears in the public header.
namespace{
    
    Eigen::VectorXd theta_param_to_x(const heston_calibration::ThetaParams& theta_params){
    // Checking for bad inputs
        if (theta_params.v0 <= 0 || theta_params.v_bar <= 0 || theta_params.gamma <=0 or theta_params.kappa <= 0 || std::abs(theta_params.rho) >= 1)
            throw std::invalid_argument("v0, v_bar, gamma and kappa should be positive and rho between -1 and +1!");
        if (!std::isfinite(theta_params.v0) || !std::isfinite(theta_params.v_bar) || !std::isfinite(theta_params.gamma) || !std::isfinite(theta_params.kappa) || !std::isfinite(theta_params.rho))
            throw std::invalid_argument ("v0, v_bar, rho, kappa and gamma must be finite!");

        Eigen::VectorXd params(5);
    // ThetaParams field order: 0 = v0, 1 = v_bar, 2 = rho, 3 = kappa, 4 = gamma.
    // v0 = e^(x_v0); thus x_v0 = ln(v0)
        params(0) = std::log(theta_params.v0);
        params(1) = std::log(theta_params.v_bar);
    // rho = tanh(x_rho); x_rho = tanh inverse (rho)
        params(2) = std::atanh(theta_params.rho);
        params(3) = std::log(theta_params.kappa);
        params(4) = std::log(theta_params.gamma);
    
    // params will act as the initial x_values for each parameters. Due to transformation, the x_values can be any number in the R-space;
        return params;
    }

    heston_calibration::ThetaParams x_back_to_theta_params(const Eigen::VectorXd& params){
        heston_calibration::ThetaParams theta_params;
    // v0 = e^(x_v0);
        theta_params.v0 = std::exp(params(0));
        theta_params.v_bar = std::exp(params(1));
        theta_params.rho = std::tanh(params(2));
        theta_params.kappa = std::exp(params(3));
        theta_params.gamma = std::exp(params(4));
    
    // This will convert back the x-values to theta_params form so our input and output of model always stays in theta parameters form and transformation happens inside the code;
        return theta_params;
    }
    struct HestonModelFunctor{
        double S0, r;
        int N;
        std::vector<fourier::GridParams> grid_vector;
        std::vector<heston_calibration::OptionQuote> option_quotes;
        
    
    // Constructor
        HestonModelFunctor(double S0, double r, const std::vector<heston_calibration::OptionQuote>& option_quotes, int N = 1024) 
        : S0{S0}, r{r}, N{N}, option_quotes{option_quotes}{
            for (const auto& quote: option_quotes){
                
            // Instead of using theta_start to build a heston CF and then build grid, we use quote vol to build a BS CF and then pass that to the grid
            // This is done to prevent the quote grid from being too narrow which can happen in case initial vol is far from actual vol and this led to narrowing of grid
            // A narrow grid might lead to actual X values lying outside the density window.
            // Trade-off: robust to any start / trial θ, but adds a ~1e-5 vol floor vs the Heston-grid quotes.
                fourier::BlackScholes_params bs_params {.S_0 = S0, .r = r, .sigma = quote.vol*2, .T = quote.T};
                fourier::CharacteristicFuncResult result_bs = fourier::charac_func_BS(bs_params);
                fourier::GridParams grid_param = fourier::build_grid(result_bs, quote.K, fourier::default_L, N);
                grid_vector.push_back(grid_param);
            }
        }

        using Scalar = double;
        using InputType = Eigen::VectorXd;
        using ValueType = Eigen::VectorXd;
        using JacobianType = Eigen::MatrixXd;
        static constexpr int InputsAtCompileTime = Eigen::Dynamic;
        static constexpr int ValuesAtCompileTime = Eigen::Dynamic;

        int inputs() const{
            return 5;
        }
        
        int values() const{
            return static_cast<int>(option_quotes.size());
        }


        int operator()(const InputType& params, ValueType& fvec) const {
            heston_calibration::ThetaParams theta_params = x_back_to_theta_params(params);
            for (int i = 0; i<static_cast<int>(option_quotes.size()); ++i){
            // ThetaParams field order: 0 = v0, 1 = v_bar, 2 = rho, 3 = kappa, 4 = gamma. Params doesnt recognize by name, only by order. 
            // This order is set where theta_start is packed in heston_param_calibration
                fourier::HestonParams heston_params {.S_0 = S0, .T = option_quotes[i].T, .r = r, .kappa = theta_params.kappa, .gamma = theta_params.gamma, 
                    .v_bar = theta_params.v_bar, .v0 = theta_params.v0, .rho = theta_params.rho};
                double K = option_quotes[i].K;
                fourier::CharacteristicFuncResult result_heston = fourier::charac_func_Heston(heston_params);
                fourier::DensityResult heston_density = fourier::RecoverDensity(result_heston.charac_func, grid_vector[i].du, grid_vector[i].x_min, N);
                double put_price = fourier::put_price_from_density(heston_density, K, heston_params.r, heston_params.T);
                double F = S0*std::exp(r*heston_params.T);
                double price;
                iv::vol_solver_result implied_vol;
                if (K >= F){
                    price = put_price + S0 - K*std::exp(-r*heston_params.T);
                    if (price < 0 || !std::isfinite(price))
                        return -1;
                    implied_vol = iv::vol_solver(S0, K, heston_params.T, r, price, iv::sigma_initial_guess(price, S0, heston_params.T), OptionType::call);
                }
                else{
                    if (put_price < 0 || !std::isfinite(put_price))
                        return -1;
                    implied_vol = iv::vol_solver(S0, K, heston_params.T, r, put_price, iv::sigma_initial_guess(put_price, S0, heston_params.T), OptionType::put);
                }

                if (implied_vol.status != iv::IVstatus::converged)
                    return -1;

                fvec[i] =  implied_vol.vol - option_quotes[i].vol;
            }
            return 0;
        }
    };

    
}


heston_calibration::HestonCalResult heston_calibration::heston_param_calibration(double S0, double r, heston_calibration::ThetaParams theta_params_start, 
                            const std::vector<heston_calibration::OptionQuote>& vol_quotes){
    if (vol_quotes.empty())
        throw std::invalid_argument("Vol quotations cannot be empty");
    Eigen::VectorXd params (5);
    params = theta_param_to_x(theta_params_start);
    assert(std::abs(x_back_to_theta_params(params).v0 - theta_params_start.v0) < 1e-12);
    assert(std::abs(x_back_to_theta_params(params).v_bar - theta_params_start.v_bar) < 1e-12);
    assert(std::abs(x_back_to_theta_params(params).rho - theta_params_start.rho) < 1e-12);
    assert(std::abs(x_back_to_theta_params(params).gamma - theta_params_start.gamma) < 1e-12);
    assert(std::abs(x_back_to_theta_params(params).kappa - theta_params_start.kappa) < 1e-12);

    HestonModelFunctor functor (S0, r, vol_quotes);
    Eigen::NumericalDiff<HestonModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<HestonModelFunctor>> lm{numerical_diff};
    

// Converting all theta params into their x form
    

    auto status = lm.minimize(params);

    int eigen_code = static_cast<int>(status);
    heston_calibration::HestonCalResult calibrated_result;
    calibrated_result.theta_params_final = x_back_to_theta_params(params);

    calibrated_result.eigen_code = eigen_code;
    calibrated_result.nfev = lm.nfev;
    calibrated_result.rmse = lm.fnorm/std::sqrt(vol_quotes.size());
    calibrated_result.max_error = lm.fvec.cwiseAbs().maxCoeff();

    if (eigen_code == 1 || eigen_code == 2 || eigen_code == 3)
        calibrated_result.final_status = CalibrationStatus::converged;
    if (eigen_code == 5)
        calibrated_result.final_status = CalibrationStatus::max_evaluations;
    return calibrated_result;
}