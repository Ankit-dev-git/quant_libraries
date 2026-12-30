#pragma once
#include "payoff.h"
#include <memory>

namespace payoffs{
    enum class Direction{up, down}; 
    enum class Type {in, out};
    // continuous: the barrier counts at all times (Brownian bridge between steps).
    // discrete: only at the simulation steps, so the time grid must match the contract dates.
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
            BarrierPayoff(Direction direction, Type type, double barrier,std::unique_ptr<Payoff> inner, Monitoring date_pattern);
            virtual double evaluate(const Path&) const override;
    };
}