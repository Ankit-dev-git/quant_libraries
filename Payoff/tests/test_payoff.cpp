#include <gtest/gtest.h>
#include "payoff.h"
#include "barrier_payoff.h"
#include "payoff_factory.h"
#include <vector>
#include <utility>
#include <memory>

TEST(Payoff, NoHit){
    std::vector<double> spots {100, 115, 110};
    payoffs::Path path;
    path.spots = spots;
    
    payoffs::BarrierPayoff barrier_up_in (payoffs::Direction::up, payoffs::Type::in, 120.0, std::make_unique<payoffs::CallPayoff> (100));
    EXPECT_DOUBLE_EQ(barrier_up_in.evaluate(path), 0.0);

    payoffs::BarrierPayoff barrier_up_out (payoffs::Direction::up, payoffs::Type::out, 120.0, std::make_unique<payoffs::CallPayoff> (100));
    EXPECT_DOUBLE_EQ(barrier_up_out.evaluate(path), 10.0);
}

TEST(Payoff, HitComesBack){
    std::vector<double> spots {100, 125, 110};
    payoffs::Path path;
    path.spots = spots;
    
    payoffs::BarrierPayoff barrier_up_in (payoffs::Direction::up, payoffs::Type::in, 120.0, std::make_unique<payoffs::CallPayoff> (100));
    EXPECT_DOUBLE_EQ(barrier_up_in.evaluate(path), 10.0);

    payoffs::BarrierPayoff barrier_up_out (payoffs::Direction::up, payoffs::Type::out, 120.0, std::make_unique<payoffs::CallPayoff> (100));
    EXPECT_DOUBLE_EQ(barrier_up_out.evaluate(path), 0.0);
}

TEST(Payoff, TouchesExactly){
    std::vector<double> spots {100, 120, 110};
    payoffs::Path path;
    path.spots = spots;
    
    payoffs::BarrierPayoff barrier_up_in (payoffs::Direction::up, payoffs::Type::in, 120.0, std::make_unique<payoffs::CallPayoff> (100));
    EXPECT_DOUBLE_EQ(barrier_up_in.evaluate(path), 10.0);

    payoffs::BarrierPayoff barrier_up_out (payoffs::Direction::up, payoffs::Type::out, 120.0, std::make_unique<payoffs::CallPayoff> (100));
    EXPECT_DOUBLE_EQ(barrier_up_out.evaluate(path), 0.0);
}

TEST(Payoff, DownBarrier){
    std::vector<double> spots {100, 85, 95};
    payoffs::Path path;
    path.spots = spots;
    
    payoffs::BarrierPayoff barrier_down_in (payoffs::Direction::down, payoffs::Type::in, 90.0, std::make_unique<payoffs::PutPayoff> (100));
    EXPECT_DOUBLE_EQ(barrier_down_in.evaluate(path), 5.0);

    payoffs::BarrierPayoff barrier_down_out (payoffs::Direction::down, payoffs::Type::out, 90.0, std::make_unique<payoffs::PutPayoff> (100));
    EXPECT_DOUBLE_EQ(barrier_down_out.evaluate(path), 0.0);
}

TEST(Payoff, UpAndOutCallUsingFactory){
    std::vector<double> spots1 {100, 115, 110}, spots2 {100, 125, 110};
    payoffs::Path path1 {.spots = spots1, .step_variance = {}}, path2 {.spots = spots2, .step_variance = {}};
    auto barrier_ptr = payoffs::make_payoff("up_and_out_call", payoffs::PayoffParams{.K {100.0}, .barrier {120.0}});
    EXPECT_DOUBLE_EQ(barrier_ptr->evaluate(path1), 10);
    EXPECT_DOUBLE_EQ(barrier_ptr->evaluate(path2), 0);
}

TEST(Payoff, CallingBarrierPayoffWithoutLevel){
    std::vector<double> spots1 {100, 115, 110};
    payoffs::Path path1 {.spots = spots1, .step_variance = {}};
    EXPECT_THROW(payoffs::make_payoff("up_and_out_call", payoffs::PayoffParams{.K {100.0}}), std::invalid_argument);
}

TEST(Payoff, UnknownName){
    std::vector<double> spots1 {100, 115, 110};
    payoffs::Path path1 {.spots = spots1, .step_variance = {}};
    EXPECT_THROW(payoffs::make_payoff("up_out_call", payoffs::PayoffParams{.K {100.0}, .barrier {120.0}}), std::invalid_argument);
}