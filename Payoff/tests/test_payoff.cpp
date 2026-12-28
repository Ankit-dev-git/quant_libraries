#include <gtest/gtest.h>
#include "payoff.h"
#include "barrier_payoff.h"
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