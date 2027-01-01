#include "heston_calibration.h"
#include "market_quotes.h"
#include "grid_builder.h"
#include "density_recovery.h"
#include "fourier_pricer.h"
#include "vol_solver.h"
#include "BS_price.h"
#include <iostream>


int main(int argc, char* argv[]){
    if (argc < 2){
        std::cerr << "Usage: run_exotics_comparion <path to quotes csv>\n";
        return 1;
    }
    const std::string file_path = argv[1];

// Calibrating the heston parameters based on the market data saved in the filepath provided.
    auto option_quotes = heston_calibration::load_option_quotes(file_path);
    heston_calibration::ThetaParams theta_initial_guess = heston_calibration::initial_guess(100.0, 0.0, option_quotes);
    heston_calibration::HestonCalResult result = heston_calibration::heston_param_calibration(100.0, 0.0, theta_initial_guess, option_quotes);

// Calculating Fourier heston price for 1-year call
    double K = 100.0;
    fourier::HestonParams heston_params{.S_0 = 100.0, .T = 1.0, .r = 0.0, .kappa = result.theta_params_final.kappa, .gamma = result.theta_params_final.gamma, .v_bar = result.theta_params_final.v_bar,
                            .v0 = result.theta_params_final.v0, .rho = result.theta_params_final.rho};
    fourier::CharacteristicFuncResult result_heston = fourier::charac_func_Heston(heston_params);
    fourier::GridParams grid_param = fourier::build_grid(result_heston, K, fourier::default_L);
    fourier::DensityResult heston_density = fourier::RecoverDensity(result_heston.charac_func, grid_param.du, grid_param.x_min);
    double price = fourier::put_price_from_density(heston_density, K, heston_params.r, heston_params.T) + 100.0 - K; // calculating call from put-call parity

// Calling vol solver on the price calculated from fourier method. This price would not have MC error
    iv::vol_solver_result vol = iv::vol_solver(100.0, K, 1.0, 0.0, price, iv::sigma_initial_guess(price, 100.0, 1.0), OptionType::call);

// Now passing that vol as BS parameter

return 0;
}

    