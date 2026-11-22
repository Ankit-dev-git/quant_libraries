#include <gtest/gtest.h>
#include <unsupported/Eigen/NonLinearOptimization>
#include <unsupported/Eigen/NumericalDiff>
#include <cmath>
#include <vector>


/*
 * Per option i: (K_i, T_i) -> market implied vol sigma_i^mkt.
 * I provide: the data, inputs() = 5 (kappa, v_bar, gamma, rho, v0),
 *   values() = m options, and operator() filling
 *   fvec(i) = model implied vol(theta; K_i, T_i) - sigma_i^mkt.
 * Eigen provides: the Jacobian (NumericalDiff) and the LM steps; minimize()
 *   overwrites theta with the calibrated params and returns the status.
 */

namespace{
    auto y = [](double x){
            return 2*std::exp(0.5*x);
        };
    
    struct ExpModelFunctor{
    // In the heston option solver, x_vals are the different options strike and maturity (K, T). y_vals are the sigma_bs for each option. 
    // Each quote i is described by strike and maturity, and its target is the market implied vol
    // The residual is model imp vol - market imp vol; 
        std::vector<double> x_vals, y_vals;

        ExpModelFunctor(double N =10.0){
            double x_curr ;
            for (int i = 0; i<N; ++i){
                x_curr = 0 + i*2/N;
                x_vals.push_back(x_curr);
                y_vals.push_back(y(x_curr));
            }
        }
        using Scalar = double;
        using InputType = Eigen::VectorXd;
        using ValueType = Eigen::VectorXd;
        using JacobianType = Eigen::MatrixXd;
        static constexpr int InputsAtCompileTime = Eigen::Dynamic;
        static constexpr int ValuesAtCompileTime = Eigen::Dynamic;
        
        int inputs() const{
            return 2;
        }
        
        int values() const{
            return static_cast<int>(x_vals.size());
        }
    // f_vec is the residual vector of r_i's.
        int operator()(const InputType& params, ValueType& fvec) const {
            for (int i = 0; i<values(); ++i)
                fvec[i] = params[0]*std::exp(params[1]*x_vals[i]) - y_vals[i];
            return 0;
        }
    };
}

TEST(HestonCalibration, RecoverParameters){
    ExpModelFunctor functor{};
    Eigen::NumericalDiff<ExpModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<ExpModelFunctor>> lm{numerical_diff};
    Eigen::VectorXd params (2);
    params<< 1.0, 1.0;
    lm.minimize(params);
    EXPECT_NEAR(params[0], 2.0, 1e-6);
    EXPECT_NEAR(params[1], 0.5, 1e-6);
}

TEST(HestonCalibration, ResidualNearZero){
    ExpModelFunctor functor{};
    Eigen::NumericalDiff<ExpModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<ExpModelFunctor>> lm{numerical_diff};
    Eigen::VectorXd params(2);
    params << 1.0, 1.0;
    lm.minimize(params);
    EXPECT_LT(0.5 * lm.fnorm * lm.fnorm, 1e-10);   // fnorm = ||r||
}

TEST(HestonCalibration, ConvergedStatus){
    ExpModelFunctor functor{};
    Eigen::NumericalDiff<ExpModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<ExpModelFunctor>> lm{numerical_diff};
    Eigen::VectorXd params(2);
    params << 1.0, 1.0;
    auto status = lm.minimize(params);
    using namespace Eigen::LevenbergMarquardtSpace;
    bool converged = status == RelativeReductionTooSmall
                  || status == RelativeErrorTooSmall
                  || status == RelativeErrorAndReductionTooSmall;
    EXPECT_TRUE(converged) << "LM status = " << static_cast<int>(status);
}