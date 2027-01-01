#include "market_quotes.h"
#include "vol_solver.h"
#include <optional>
#include <algorithm>
#include <sstream>
#include <fstream>
#include <iostream>

namespace heston_calibration{
    std::optional<OptionQuote> creating_optionquote_from_market_quote(const MarketQuote& market_quote){
        // The market quote contains a single row from the csv file. This function should convert that into an option quote struct object
        OptionQuote option_quote;
        option_quote.K = market_quote.K_scaled;
        option_quote.T = market_quote.T;
        
        double price_mid = (market_quote.ask_scaled + market_quote.bid_scaled)/2;
        iv::vol_solver_result mid_vol_obj = iv::vol_solver(100.0, option_quote.K, option_quote.T, 0.0, price_mid, iv::sigma_initial_guess(price_mid, 100.0, option_quote.T), 
                                                            market_quote.type);
        iv::vol_solver_result bid_vol_obj = iv::vol_solver(100.0, option_quote.K, option_quote.T, 0.0, market_quote.bid_scaled, iv::sigma_initial_guess(market_quote.bid_scaled, 100.0, option_quote.T), 
                                                            market_quote.type);
        iv::vol_solver_result ask_vol_obj = iv::vol_solver(100.0, option_quote.K, option_quote.T, 0.0, market_quote.ask_scaled, iv::sigma_initial_guess(market_quote.ask_scaled, 100.0, option_quote.T), 
                                                            market_quote.type);

        if (mid_vol_obj.status != iv::IVstatus::converged || bid_vol_obj.status != iv::IVstatus::converged || ask_vol_obj.status != iv::IVstatus::converged)
            return std::nullopt;
        
        option_quote.weight = 1/(std::max(ask_vol_obj.vol - bid_vol_obj.vol, 0.001));
        option_quote.vol = mid_vol_obj.vol;

        return option_quote;
    }
    
    std::vector<MarketQuote> create_market_quote_from_csv(const std::string& file_path){
        std::ifstream file(file_path);
        if (!file.is_open())
            throw std::runtime_error("unable to open file");

        std::vector<MarketQuote> market_quotes;

        std::string line;
        std::vector<std::string> row;
        std::getline(file, line); // skipping the header
        // Each line contains 1 row
        while (std::getline(file, line)){
            std::stringstream ss(line);
            std::string value;
            row.clear();

            while(std::getline(ss, value, ','))
                row.push_back(value);
            
            if (row.size() != 5)
                continue; // In case row is not proper or has a missing value, do not try to convert it into market quote.
            
            market_quotes.emplace_back(std::stod(row[0]), std::stod(row[1]), std::stod(row[2]), std::stod(row[3]), std::stoi(row[4]) == 1 ? bs::OptionType::call : bs::OptionType::put);
        }
        
        return market_quotes;
    }

    std::vector<OptionQuote> load_option_quotes(const std::string& file_path){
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

        if (option_quotes.empty() || counter > 5)
            throw std::runtime_error("load_option_quotes: " + std::to_string(counter) + " quotes failed to convert, " + std::to_string(option_quotes.size()) + " usable");
        return option_quotes;
    }
}