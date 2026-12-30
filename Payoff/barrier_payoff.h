#pragma once
#include "payoff.h"
#include <memory>

namespace payoffs{
    enum class Direction{up, down}; 
    enum class Type {in, out};
    enum class Monitoring {continuous, discrete};

    class BarrierPayoff final: public Payoff{
        private:
            Direction direction;
            Type type;
            double barrier; // Barrier Level
            std::unique_ptr<Payoff> inner_payoff;
            Monitoring date_pattern;
            double no_hitting_probability (const payoffs::Path& path) const;
        public:
            BarrierPayoff(Direction direction, Type type, double barrier,std::unique_ptr<Payoff> inner, Monitoring date_pattern = Monitoring::discrete);
            virtual double evaluate(const Path&) const override;
    };
}