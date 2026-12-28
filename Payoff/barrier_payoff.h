#pragma once
#include "payoff.h"
#include <memory>

namespace payoffs{
    enum class Direction{up, down}; 
    enum class Type {in, out};

    class BarrierPayoff final: public Payoff{
        private:
            Direction direction;
            Type type;
            double barrier; // Barrier Level
            std::unique_ptr<Payoff> inner_payoff;
        public:
            BarrierPayoff(Direction direction, Type type, double barrier, std::unique_ptr<Payoff> inner);
        
        public:
            virtual double evaluate(const Path&) const override;
    };
}