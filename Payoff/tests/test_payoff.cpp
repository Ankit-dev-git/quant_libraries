#include <gtest/gtest.h>
#include "payoff.h"
#include "barrier_payoff.h"
#include "payoff_factory.h"
#include <vector>
#include <utility>
#include <memory>

TEST(Payoff, BarrierNoHit){
    std::vector<double> spots {100, 115, 110};
    payoffs::Path path;
    path.spots = spots;
    
    payoffs::BarrierPayoff barrier_up_in (payoffs::Direction::up, payoffs::Type::in, 120.0, std::make_unique<payoffs::CallPayoff> (100), payoffs::Monitoring::discrete);
    EXPECT_DOUBLE_EQ(barrier_up_in.evaluate(path), 0.0);

    payoffs::BarrierPayoff barrier_up_out (payoffs::Direction::up, payoffs::Type::out, 120.0, std::make_unique<payoffs::CallPayoff> (100), payoffs::Monitoring::discrete);
    EXPECT_DOUBLE_EQ(barrier_up_out.evaluate(path), 10.0);
}

TEST(Payoff, BarrierHitComesBack){
    std::vector<double> spots {100, 125, 110};
    payoffs::Path path;
    path.spots = spots;
    
    payoffs::BarrierPayoff barrier_up_in (payoffs::Direction::up, payoffs::Type::in, 120.0, std::make_unique<payoffs::CallPayoff> (100), payoffs::Monitoring::discrete);
    EXPECT_DOUBLE_EQ(barrier_up_in.evaluate(path), 10.0);

    payoffs::BarrierPayoff barrier_up_out (payoffs::Direction::up, payoffs::Type::out, 120.0, std::make_unique<payoffs::CallPayoff> (100), payoffs::Monitoring::discrete);
    EXPECT_DOUBLE_EQ(barrier_up_out.evaluate(path), 0.0);
}

TEST(Payoff, BarrierTouchesExactly){
    std::vector<double> spots {100, 120, 110};
    payoffs::Path path;
    path.spots = spots;
    
    payoffs::BarrierPayoff barrier_up_in (payoffs::Direction::up, payoffs::Type::in, 120.0, std::make_unique<payoffs::CallPayoff> (100), payoffs::Monitoring::discrete);
    EXPECT_DOUBLE_EQ(barrier_up_in.evaluate(path), 10.0);

    payoffs::BarrierPayoff barrier_up_out (payoffs::Direction::up, payoffs::Type::out, 120.0, std::make_unique<payoffs::CallPayoff> (100), payoffs::Monitoring::discrete);
    EXPECT_DOUBLE_EQ(barrier_up_out.evaluate(path), 0.0);
}

TEST(Payoff, DownBarrier){
    std::vector<double> spots {100, 85, 95};
    payoffs::Path path;
    path.spots = spots;
    
    payoffs::BarrierPayoff barrier_down_in (payoffs::Direction::down, payoffs::Type::in, 90.0, std::make_unique<payoffs::PutPayoff> (100), payoffs::Monitoring::discrete);
    EXPECT_DOUBLE_EQ(barrier_down_in.evaluate(path), 5.0);

    payoffs::BarrierPayoff barrier_down_out (payoffs::Direction::down, payoffs::Type::out, 90.0, std::make_unique<payoffs::PutPayoff> (100), payoffs::Monitoring::discrete);
    EXPECT_DOUBLE_EQ(barrier_down_out.evaluate(path), 0.0);
}

TEST(Payoff, BarrierUpAndOutCallUsingFactory){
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

TEST(Payoff, BarrierUnknownName){
    std::vector<double> spots1 {100, 115, 110};
    payoffs::Path path1 {.spots = spots1, .step_variance = {}};
    EXPECT_THROW(payoffs::make_payoff("up_out_call", payoffs::PayoffParams{.K {100.0}, .barrier {120.0}}), std::invalid_argument);
}

// Checks the bridge formula against values computed independently in Python.
// No point touches 120, so the step-only check would pay out = 16 and in = 0.
TEST(Payoff, BarrierBridgeOnONePath){
    std::vector<double> spots {118, 117, 116};
    payoffs::Path path;
    path.spots = spots;
    path.step_variance = {0.0008, 0.0008};
    
    auto barrier_up_in = payoffs::make_payoff("up_and_in_call", payoffs::PayoffParams{.K {100.0}, .barrier {120.0}, .date_pattern{payoffs::Monitoring::continuous}});
    EXPECT_NEAR(barrier_up_in->evaluate(path), 6.747924, 1e-6);

    auto barrier_up_out = payoffs::make_payoff("up_and_out_call", payoffs::PayoffParams{.K {100.0}, .barrier {120.0}, .date_pattern{payoffs::Monitoring::continuous}});
    EXPECT_NEAR(barrier_up_out->evaluate(path), 9.252076, 1e-6);
}

// A continuous barrier needs the variance of every step. Without it, evaluate must throw rather than quietly return the discrete price.
TEST(Payoff, BarrierContinousNeedsStepVariance){
    std::vector<double> spots {118, 117, 116};
    payoffs::Path path;
    path.spots = spots;
    
    auto barrier_up_in = payoffs::make_payoff("up_and_in_call", payoffs::PayoffParams{.K {100.0}, .barrier {120.0}, .date_pattern{payoffs::Monitoring::continuous}});
    EXPECT_THROW(barrier_up_in->evaluate(path), std::invalid_argument);
}

TEST(Payoff, AsianComparisonWithHandmadePaths){
    payoffs::Path path; 
    path.spots = {100, 110, 90, 130};
    path.dt = 0.1;
    
    auto asian_am = payoffs::make_payoff("arithmetic_asian_call", payoffs::PayoffParams {.K = 100, .contractual_average_dates = std::vector<double> {0.1, 0.2, 0.3}});
    double asian_am_price = asian_am->evaluate(path);

    auto asian_gm = payoffs::make_payoff("geometric_asian_call", payoffs::PayoffParams {.K = 100, .contractual_average_dates = std::vector<double> {0.1, 0.2, 0.3}});
    double asian_gm_price = asian_gm->evaluate(path);

    EXPECT_DOUBLE_EQ(asian_am_price, 10);
    EXPECT_NEAR(asian_gm_price, 8.774271, 1e-6);
}

TEST(Payoff, AsianBadInputsThrow){
    payoffs::Path path_with_dt, path_wo_dt;
    path_with_dt.spots = {100, 110, 90, 130};
    path_with_dt.dt = 0.25;

    path_wo_dt.spots = {100, 110, 90, 130};
    
    auto asian_am = payoffs::make_payoff("arithmetic_asian_call", payoffs::PayoffParams {.K = 100, .contractual_average_dates = std::vector<double> {0.1, 0.2, 0.3}});
    EXPECT_THROW(asian_am->evaluate(path_with_dt), std::invalid_argument);
    EXPECT_THROW(asian_am->evaluate(path_wo_dt), std::invalid_argument);

    // This will throw as the contractual dates is checked in the constructor for asian
    EXPECT_THROW(payoffs::make_payoff("geometric_asian_call", payoffs::PayoffParams {.K = 100}), std::invalid_argument);
}
