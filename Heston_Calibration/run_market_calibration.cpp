#include "heston_calibration.h"
#include "market_quotes.h"
#include <iostream>


int main(int argc, char* argv[]){
    if (argc < 2){
        std::cerr << "Usage: run_market_calibration <path to quotes csv>\n";
        return 1;
    }
    const std::string file_path = argv[1];
    auto quotes = heston_calibration::load_option_quotes(file_path);
    auto guess = heston_calibration::initial_guess(100.0, 0.0, quotes);

    heston_calibration::HestonCalResult calibrated_result_from_model_guess = heston_calibration::heston_param_calibration(100.0, 0.0, guess, quotes);

    // Using multi-start to check if the above above is optimal
    heston_calibration::ThetaParams theta_start_alternate1 = heston_calibration::ThetaParams{.v0 = 0.03, .v_bar = 0.03, .rho = -0.3, .kappa = 0.7, .gamma = 1.0};
    heston_calibration::HestonCalResult calibrated_result_alternate1 = heston_calibration::heston_param_calibration(100.0, 0.0, theta_start_alternate1, quotes);

    heston_calibration::ThetaParams theta_start_alternate2 = heston_calibration::ThetaParams{.v0 = 0.015, .v_bar = 0.06, .rho = -0.8, .kappa = 6.0, .gamma = 0.4};
    heston_calibration::HestonCalResult calibrated_result_alternate2 = heston_calibration::heston_param_calibration(100.0, 0.0, theta_start_alternate2, quotes);
    
    // Printing the theta and errors. Error are multiplied by 100 to showcase as %.
    auto print_theta = [](const char* name, const heston_calibration::ThetaParams& theta){
    std::cout << name << ": v0 " << theta.v0 << " v_bar " << theta.v_bar << " rho " << theta.rho
              << " kappa " << theta.kappa << " gamma " << theta.gamma << '\n';
    };

    print_theta("Fitted with Model guess theta", calibrated_result_from_model_guess.theta_params_final);
    std::cout << "Result with model initial guess: eigen_code " << calibrated_result_from_model_guess.eigen_code << " nfev " << calibrated_result_from_model_guess.nfev
            << " | rmse " << 100*calibrated_result_from_model_guess.rmse << " vol pts, max_err " << 100*calibrated_result_from_model_guess.max_error << " vol pts\n";

    print_theta("start with Alternate Theta1 ", theta_start_alternate1);
    print_theta("fitted with Alternate Theta1", calibrated_result_alternate1.theta_params_final);
    std::cout << "Result with alternate start1: eigen_code " << calibrated_result_alternate1.eigen_code << " nfev " << calibrated_result_alternate1.nfev
            << " | rmse " << 100*calibrated_result_alternate1.rmse << " vol pts, max_err " << 100*calibrated_result_alternate1.max_error << " vol pts\n";

    print_theta("start with Alternate Theta2", theta_start_alternate2);
    print_theta("fitted with Alternate Theta2", calibrated_result_alternate2.theta_params_final);
    std::cout << "Result with alternate start2: eigen_code " << calibrated_result_alternate2.eigen_code << " nfev " << calibrated_result_alternate2.nfev
            << " | rmse " << 100*calibrated_result_alternate2.rmse << " vol pts, max_err " << 100*calibrated_result_alternate2.max_error << " vol pts\n";



    std::cout << "T  K  market_vol  error (vol pts, model - market)\n";
    for (std::size_t i = 0; i < quotes.size(); ++i)
        std::cout << quotes[i].T << "  " << quotes[i].K << "  "<< 100*quotes[i].vol << "  " << 100*calibrated_result_from_model_guess.errors[i] << '\n';

    return 0;
}