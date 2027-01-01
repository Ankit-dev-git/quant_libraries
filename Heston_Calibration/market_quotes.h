#pragma once
#include "heston_calibration.h"
#include "BS_price.h"
#include <optional>
#include <vector>
#include <string>


namespace heston_calibration{
    struct MarketQuote{
        double T,
            K_scaled,
            bid_scaled,
            ask_scaled;
        bs::OptionType type;
    };

    std::optional<OptionQuote> creating_optionquote_from_market_quote(const MarketQuote& market_quote);
    std::vector<MarketQuote> create_market_quote_from_csv(const std::string& file_path);
    std::vector<OptionQuote> load_option_quotes(const std::string& file_path);
}