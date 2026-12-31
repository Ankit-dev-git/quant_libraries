#pragma once
#include <vector>
#include <optional>

namespace payoffs{
    struct Path {
    //  For N steps, we will have N+1 spots and N step variances. Spots will also include S0; step_variance[i] covers the step from spot[i] to spot[i+1]
        std::vector<double> spots {}, step_variance {};
        std::optional<double> dt {};
    };

    class Payoff{
        public:
            virtual double evaluate(const Path&) const = 0;
            virtual ~Payoff() = default;
    };

    class CallPayoff final: public Payoff{
        private:
            double K;
        public:
            explicit CallPayoff(double K);
            virtual double evaluate(const Path&) const override;
    };

    class PutPayoff final: public Payoff{
        private:
            double K;
        public:
            explicit PutPayoff(double K);
            virtual double evaluate(const Path&) const override;
    };
}