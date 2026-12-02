#include "heston_calibration.h"
#include "vol_solver.h"
#include "fourier_pricer.h"
#include "characteristic_func.h"
#include "density_recovery.h"
#include "grid_builder.h"
#include <unsupported/Eigen/NonLinearOptimization>
#include <unsupported/Eigen/NumericalDiff>
#include <cmath>

// Residual functor (data + constructor). Defined only in this .cpp, in an
// anonymous namespace, so Eigen stays a PRIVATE dependency and never
// appears in the public header.
namespace{
    struct HestonModelFunctor{
        double S0, r;
        int N;
        std::vector<fourier::GridParams> grid_vector;
        heston_calibration::ThetaParams theta_start;
        std::vector<heston_calibration::OptionQuote> option_quotes;
        
    
    // Constructor
        HestonModelFunctor(double S0, double r, heston_calibration::ThetaParams theta_start, const std::vector<heston_calibration::OptionQuote>& option_quotes, int N = 1024) 
        : S0{S0}, r{r}, N{N}, theta_start{theta_start}, option_quotes{option_quotes}{
            for (const auto& quote: option_quotes){
                fourier::HestonParams heston_params {.S_0 = S0, .T = quote.T, .r = r, .kappa = theta_start.kappa, .gamma = theta_start.gamma, .v_bar = theta_start.v_bar, 
                    .v0 = theta_start.v0, .rho = theta_start.rho};
                fourier::CharacteristicFuncResult result_heston = fourier::charac_func_Heston(heston_params);
                fourier::GridParams grid_param = fourier::build_grid(result_heston, quote.K, fourier::default_L, N);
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
            for (int i = 0; i<static_cast<int>(option_quotes.size()); ++i){
            // ThetaParams field order: 0 = v0, 1 = v_bar, 2 = rho, 3 = kappa, 4 = gamma. Params doesnt recognize by name, only by order. 
            // This order is set where theta_start is packed in heston_param_calibration
                fourier::HestonParams heston_params {.S_0 = S0, .T = option_quotes[i].T, .r = r, .kappa = params(3), .gamma = params(4), .v_bar = params(1), 
                    .v0 = params(0), .rho = params(2)};
                double K = option_quotes[i].K;
                fourier::CharacteristicFuncResult result_heston = fourier::charac_func_Heston(heston_params);
                fourier::DensityResult heston_density = fourier::RecoverDensity(result_heston.charac_func, grid_vector[i].du, grid_vector[i].x_min, N);
                double put_price = fourier::put_price_from_density(heston_density, K, heston_params.r, heston_params.T);
                double F = S0*std::exp(r*heston_params.T);
                double price;
                iv::vol_solver_result implied_vol;
                if (K >= F){
                    price = put_price + S0 - K*std::exp(-r*heston_params.T);
                    implied_vol = iv::vol_solver(S0, K, heston_params.T, r, price, iv::sigma_initial_guess(price, S0, heston_params.T), OptionType::call);
                }
                else{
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
    HestonModelFunctor functor (S0, r, theta_params_start, vol_quotes);
    Eigen::NumericalDiff<HestonModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<HestonModelFunctor>> lm{numerical_diff};
    Eigen::VectorXd params (5);
    params<< theta_params_start.v0, theta_params_start.v_bar, theta_params_start.rho, theta_params_start.kappa, theta_params_start.gamma;
    auto status = lm.minimize(params);
    int eigen_code = static_cast<int>(status);
    heston_calibration::HestonCalResult calibrated_result;
    calibrated_result.theta_params_final.v0 = params(0);
    calibrated_result.theta_params_final.v_bar = params(1); 
    calibrated_result.theta_params_final.rho = params(2); 
    calibrated_result.theta_params_final.kappa = params(3); 
    calibrated_result.theta_params_final.gamma = params(4);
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