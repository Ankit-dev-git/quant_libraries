#include "heston_calibration.h"
#include "market_quotes.h"
#include <iostream>


int main(int argc, char* argv[]){
    if (argc < 2){
        std::cerr << "Usage: run_market_calibration <path to quotes csv>\n";
        return 1;
    }
    const std::string file_path = argv[1];
    std::vector<heston_calibration::OptionQuote> option_quotes;
    std::vector<heston_calibration::MarketQuote> market_quotes = heston_calibration::create_market_quote_from_csv(file_path);
    int counter = 0;

    for (const auto& market_quote: market_quotes){
        auto option_quote_optional = heston_calibration::creating_optionquote_from_market_quote(market_quote);
        if (option_quote_optional.has_value())
            option_quotes.push_back(*option_quote_optional);
        else   
            counter++;
    }

    std::cout << option_quotes.size() << " quotes used, " << counter << " skipped\n";
    if (counter > 5){
        std::cerr << "More than 5 market quotes did not converge to a vol. Please investigate!\n";
        return 1;
    }
    
    heston_calibration::ThetaParams theta_initial_guess = heston_calibration::initial_guess(100.0, 0.0, option_quotes);
    heston_calibration::HestonCalResult result = heston_calibration::heston_param_calibration(100.0, 0.0, theta_initial_guess, option_quotes);

    // Using multi-start to check if the above above is optimal
    heston_calibration::ThetaParams theta_start_alternate1 = heston_calibration::ThetaParams{.v0 = 0.03, .v_bar = 0.03, .rho = -0.3, .kappa = 0.7, .gamma = 1.0};
    heston_calibration::HestonCalResult result_alternate1 = heston_calibration::heston_param_calibration(100.0, 0.0, theta_start_alternate1, option_quotes);

    heston_calibration::ThetaParams theta_start_alternate2 = heston_calibration::ThetaParams{.v0 = 0.015, .v_bar = 0.06, .rho = -0.8, .kappa = 6.0, .gamma = 0.4};
    heston_calibration::HestonCalResult result_alternate2 = heston_calibration::heston_param_calibration(100.0, 0.0, theta_start_alternate2, option_quotes);
    
    // Printing the theta and errors. Error are multiplied by 100 to showcase as %.
    auto print_theta = [](const char* name, const heston_calibration::ThetaParams& theta){
    std::cout << name << ": v0 " << theta.v0 << " v_bar " << theta.v_bar << " rho " << theta.rho
              << " kappa " << theta.kappa << " gamma " << theta.gamma << '\n';
    };

    print_theta("Model guess start ", theta_initial_guess);
    print_theta("Fitted with Model guess theta", result.theta_params_final);
    std::cout << "Result with model initial guess: eigen_code " << result.eigen_code << " nfev " << result.nfev
            << " | rmse " << 100*result.rmse << " vol pts, max_err " << 100*result.max_error << " vol pts\n";

    print_theta("start with Alternate Theta1 ", theta_start_alternate1);
    print_theta("fitted with Alternate Theta1", result_alternate1.theta_params_final);
    std::cout << "Result with alternate start1: eigen_code " << result_alternate1.eigen_code << " nfev " << result_alternate1.nfev
            << " | rmse " << 100*result_alternate1.rmse << " vol pts, max_err " << 100*result_alternate1.max_error << " vol pts\n";

    print_theta("start with Alternate Theta2", theta_start_alternate2);
    print_theta("fitted with Alternate Theta2", result_alternate2.theta_params_final);
    std::cout << "Result with alternate start2: eigen_code " << result_alternate2.eigen_code << " nfev " << result_alternate2.nfev
            << " | rmse " << 100*result_alternate2.rmse << " vol pts, max_err " << 100*result_alternate2.max_error << " vol pts\n";



    /*std::cout << "T  K  market_vol  error (vol pts, model - market)\n";
    for (std::size_t i = 0; i < option_quotes.size(); ++i)
        std::cout << option_quotes[i].T << "  " << option_quotes[i].K << "  "<< 100*option_quotes[i].vol << "  " << 100*result.errors[i] << '\n';*/

    return 0;
}