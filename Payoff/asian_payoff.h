#pragma once
#include "payoff.h"
#include <memory>

namespace payoffs{
    enum class AverageType {am, gm};
    
    class AsianPayoff final: public Payoff{
        AverageType mean_type;
        std::vector<double> contractual_average_dates;
        std::unique_ptr<Payoff> inner;

        public:
            AsianPayoff(AverageType mean_type, std::vector<double> contractual_average_dates, std::unique_ptr<Payoff>);        
            virtual double evaluate (const Path&) const override;
    };

}