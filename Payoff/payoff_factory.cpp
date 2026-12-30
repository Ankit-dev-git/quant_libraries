#include "payoff_factory.h"
#include "payoff.h"
#include "barrier_payoff.h"
#include <memory>
#include <string>
#include <unordered_map>
#include <functional>
#include <stdexcept>
#include <cmath>
#include <utility>

namespace{
    std::unique_ptr<payoffs::Payoff> make_barrier (payoffs::Direction direction, payoffs::Type type, const payoffs::PayoffParams& payoff_params, std::unique_ptr<payoffs::Payoff> inner){
        if (!payoff_params.barrier.has_value())
            throw std::invalid_argument ("For barrier, please provide a barrier level!");
        return std::make_unique<payoffs::BarrierPayoff> (direction, type, *payoff_params.barrier, std::move(inner), payoff_params.date_pattern.value_or(payoffs::Monitoring::discrete));
    }
}

namespace payoffs {

    using Registry = std::unordered_map<std::string, 
                                        std::function<
                                            std::unique_ptr<payoffs::Payoff>
                                            (const payoffs::PayoffParams&)>
                                        >;
    const Registry& registry() {
        static const Registry map = {
            {"call", [](const PayoffParams& p) { return std::make_unique<CallPayoff>(p.K); }},
            {"put", [](const PayoffParams& p)  {return std::make_unique<PutPayoff>(p.K); }},
            {"up_and_out_call", [] (const PayoffParams& p) {return make_barrier (Direction::up, Type::out, p, std::make_unique<CallPayoff> (p.K)); }},
            {"up_and_in_call",    [] (const PayoffParams& p) {return make_barrier (Direction::up,   Type::in,  p, std::make_unique<CallPayoff> (p.K)); }},
            {"down_and_out_call", [] (const PayoffParams& p) {return make_barrier (Direction::down, Type::out, p, std::make_unique<CallPayoff> (p.K)); }},
            {"down_and_in_call",  [] (const PayoffParams& p) {return make_barrier (Direction::down, Type::in,  p, std::make_unique<CallPayoff> (p.K)); }},
            {"up_and_out_put",    [] (const PayoffParams& p) {return make_barrier (Direction::up,   Type::out, p, std::make_unique<PutPayoff> (p.K)); }},
            {"up_and_in_put",     [] (const PayoffParams& p) {return make_barrier (Direction::up,   Type::in,  p, std::make_unique<PutPayoff> (p.K)); }},
            {"down_and_out_put",  [] (const PayoffParams& p) {return make_barrier (Direction::down, Type::out, p, std::make_unique<PutPayoff> (p.K)); }},
            {"down_and_in_put",   [] (const PayoffParams& p) {return make_barrier (Direction::down, Type::in,  p, std::make_unique<PutPayoff> (p.K)); }}
        };
        return map;
    }

    std::unique_ptr<payoffs::Payoff> make_payoff(const std::string& name, const payoffs::PayoffParams& payoff_params){
        const auto& reg = registry();
        auto it = reg.find(name);
        if (it == reg.end())
            throw std::invalid_argument(
                    "Please provide a valid name. Choose among: "
                    "'call', 'put', "
                    "'up_and_out_call', 'up_and_in_call', "
                    "'down_and_out_call', 'down_and_in_call', "
                    "'up_and_out_put', 'up_and_in_put', "
                    "'down_and_out_put', 'down_and_in_put'.");
        else
            return it->second(payoff_params);
    }       
}