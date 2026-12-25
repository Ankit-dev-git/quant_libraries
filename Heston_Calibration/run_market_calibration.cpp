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
    
    // Printing the theta and errors
    auto print_theta = [](const char* name, const heston_calibration::ThetaParams& theta){
    std::cout << name << ": v0 " << theta.v0 << " v_bar " << theta.v_bar << " rho " << theta.rho
              << " kappa " << theta.kappa << " gamma " << theta.gamma << '\n';
    };

    print_theta("start ", theta_initial_guess);
    print_theta("fitted", result.theta_params_final);

    std::cout << "eigen_code " << result.eigen_code << " nfev " << result.nfev
            << " | rmse " << 100*result.rmse << " vol pts, max_err " << 100*result.max_error << " vol pts\n";

    return 0;
}