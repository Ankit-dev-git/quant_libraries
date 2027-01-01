#include "heston_calibration.h"
#include "vol_solver.h"
#include "fourier_pricer.h"
#include "characteristic_func.h"
#include "density_recovery.h"
#include "grid_builder.h"
#include <unsupported/Eigen/NonLinearOptimization>
#include <unsupported/Eigen/NumericalDiff>
#include <cmath>
#include <cassert>
#include <vector>
#include <map>
#include <algorithm>

// Residual functor (data + constructor). Defined only in this .cpp, in an
// anonymous namespace, so Eigen stays a PRIVATE dependency and never
// appears in the public header.
namespace{
    
    Eigen::VectorXd theta_param_to_x(const heston_calibration::ThetaParams& theta_params, std::optional<double> fixed_kappa){
    // Checking for bad inputs
        if (theta_params.v0 <= 0 || theta_params.v_bar <= 0 || theta_params.gamma <=0 or theta_params.kappa <= 0 || std::abs(theta_params.rho) >= 1)
            throw std::invalid_argument("v0, v_bar, gamma and kappa should be positive and rho between -1 and +1!");
        if (!std::isfinite(theta_params.v0) || !std::isfinite(theta_params.v_bar) || !std::isfinite(theta_params.gamma) || !std::isfinite(theta_params.kappa) || !std::isfinite(theta_params.rho))
            throw std::invalid_argument ("v0, v_bar, rho, kappa and gamma must be finite!");

        Eigen::VectorXd params(fixed_kappa.has_value() ? 4 : 5);

        int index = 0;
    // ThetaParams field order: 0 = v0, 1 = v_bar, 2 = rho, 3 = kappa, 4 = gamma.
    // v0 = e^(x_v0); thus x_v0 = ln(v0)
        params(index++) = std::log(theta_params.v0);
        params(index++) = std::log(theta_params.v_bar);
    // rho = tanh(x_rho); x_rho = tanh inverse (rho)
        params(index++) = std::atanh(theta_params.rho);
        
        if (!fixed_kappa.has_value())
            params(index++) = std::log(theta_params.kappa);
        params(index) = std::log(theta_params.gamma);
    
    // params will act as the initial x_values for each parameters. Due to transformation, the x_values can be any number in the R-space;
        return params;
    }

    heston_calibration::ThetaParams x_back_to_theta_params(const Eigen::VectorXd& params, std::optional<double> fixed_kappa){
        heston_calibration::ThetaParams theta_params;
    // v0 = e^(x_v0);
        int index = 0;
        theta_params.v0 = std::exp(params(index++));
        theta_params.v_bar = std::exp(params(index++));

        theta_params.rho = std::tanh(params(index++));
        theta_params.kappa = fixed_kappa.has_value() ? *fixed_kappa : std::exp(params(index++));
        theta_params.gamma = std::exp(params(index));
    
    // This will convert back the x-values to theta_params form so our input and output of model always stays in theta parameters form and transformation happens inside the code;
        return theta_params;
    }
    struct HestonModelFunctor{
        double S0, r;
        std::optional<double> fixed_kappa;
        int N;
        std::vector<fourier::GridParams> grid_vector;
        std::vector<heston_calibration::OptionQuote> option_quotes;
        
        // A trial theta can give a quote no valid implied vol. Charge a 100-vol-point error so LM
        // rejects the step and tries a shorter one; returning -1 would make Eigen abort the whole fit.
        static constexpr double failed_quote_error = 1.0;
    
    // Constructor
        HestonModelFunctor(double S0, double r, const std::vector<heston_calibration::OptionQuote>& option_quotes, std::optional<double> fixed_kappa, int N = 1024) 
        : S0{S0}, r{r}, fixed_kappa{fixed_kappa}, N{N}, option_quotes{option_quotes}{
            for (const auto& quote: option_quotes){
                
            // Instead of using theta_start to build a heston CF and then build grid, we use quote vol to build a BS CF and then pass that to the grid
            // This is done to prevent the quote grid from being too narrow which can happen in case initial vol is far from actual vol and this led to narrowing of grid
            // A narrow grid might lead to actual X values lying outside the density window.
            // Trade-off: robust to any start / trial θ, but adds a ~1e-5 vol floor vs the Heston-grid quotes.
                fourier::BlackScholes_params bs_params {.S_0 = S0, .r = r, .sigma = quote.vol*2, .T = quote.T};
                fourier::CharacteristicFuncResult result_bs = fourier::charac_func_BS(bs_params);
                fourier::GridParams grid_param = fourier::build_grid(result_bs, quote.K, fourier::default_L, N);
                grid_vector.push_back(grid_param);
            }
        }

        using Scalar = double;
        using InputType = Eigen::VectorXd;
        using ValueType = Eigen::VectorXd;
        using JacobianType = Eigen::MatrixXd;
        static constexpr int InputsAtCompileTime = Eigen::Dynamic;
        static constexpr int ValuesAtCompileTime = Eigen::Dynamic;

        int inputs() const{
            return (fixed_kappa.has_value() ? 4:5) ;
        }
        
        int values() const{
            return static_cast<int>(option_quotes.size());
        }


        int operator()(const InputType& params, ValueType& fvec) const {
            heston_calibration::ThetaParams theta_params = x_back_to_theta_params(params, fixed_kappa);
            for (int i = 0; i<static_cast<int>(option_quotes.size()); ++i){
            // ThetaParams field order: 0 = v0, 1 = v_bar, 2 = rho, 3 = kappa, 4 = gamma. Params doesnt recognize by name, only by order. 
            // This order is set where theta_start is packed in heston_param_calibration
                fourier::HestonParams heston_params {.S_0 = S0, .T = option_quotes[i].T, .r = r, .kappa = theta_params.kappa, .gamma = theta_params.gamma, 
                    .v_bar = theta_params.v_bar, .v0 = theta_params.v0, .rho = theta_params.rho};
                double K = option_quotes[i].K;
                fourier::CharacteristicFuncResult result_heston = fourier::charac_func_Heston(heston_params);
                fourier::DensityResult heston_density = fourier::RecoverDensity(result_heston.charac_func, grid_vector[i].du, grid_vector[i].x_min, N);
                double put_price = fourier::put_price_from_density(heston_density, K, heston_params.r, heston_params.T);
                double F = S0*std::exp(r*heston_params.T);
                double price;
                iv::vol_solver_result implied_vol;
                if (K >= F){
                    price = put_price + S0 - K*std::exp(-r*heston_params.T);
                    if (price < 0 || !std::isfinite(price)){
                        fvec[i] = option_quotes[i].weight * failed_quote_error;
                        continue;
                    }
                    implied_vol = iv::vol_solver(S0, K, heston_params.T, r, price, iv::sigma_initial_guess(price, S0, heston_params.T), bs::OptionType::call);
                }
                else{
                    if (put_price < 0 || !std::isfinite(put_price)){
                        fvec[i] = option_quotes[i].weight * failed_quote_error;
                        continue;
                    }
                    implied_vol = iv::vol_solver(S0, K, heston_params.T, r, put_price, iv::sigma_initial_guess(put_price, S0, heston_params.T), bs::OptionType::put);
                }

                if (implied_vol.status != iv::IVstatus::converged){
                    fvec[i] = option_quotes[i].weight * failed_quote_error;
                    continue;
                }
                    

                fvec[i] =  option_quotes[i].weight*(implied_vol.vol - option_quotes[i].vol);
            }
            return 0;
        }
    };

    
}

heston_calibration::ThetaParams heston_calibration::initial_guess(double S0, double r, const std::vector<heston_calibration::OptionQuote>& quotes){
    if (std::empty(quotes))
        throw std::invalid_argument("Quotes cannot be empty");
    std::map<double, std::vector<heston_calibration::OptionQuote>> quotes_by_T;
    for (const auto& quote:quotes)
        quotes_by_T[quote.T].push_back(quote);
    if (quotes_by_T.size()<3)
        throw std::invalid_argument("Quotes should have atleast 3 unique T for estimating the initial guess!");

    if (quotes_by_T.begin()->second.size()<3)
        throw std::invalid_argument("Quotes should have atleast 3 unique K for shortest maturiy T for estimating the initial guess!");

    std::map<double, heston_calibration::OptionQuote> ATMquote_nearest_K_perT;
    for (const auto& [T, quotes_T] : quotes_by_T){
        double F = S0*std::exp(r*T);
        auto min_k = std::min_element(quotes_T.begin(), quotes_T.end(), 
        [F](const heston_calibration::OptionQuote& a, const heston_calibration::OptionQuote& b){
            return std::abs(std::log(a.K/F)) < std::abs(std::log(b.K/F));
        });
        ATMquote_nearest_K_perT[T] =  (*min_k);
    }

    heston_calibration::ThetaParams theta_guess;

    theta_guess.v0 = ATMquote_nearest_K_perT.begin()->second.vol*ATMquote_nearest_K_perT.begin()->second.vol;
    theta_guess.v_bar = ATMquote_nearest_K_perT.rbegin()->second.vol * ATMquote_nearest_K_perT.rbegin()->second.vol;

    heston_calibration::OptionQuote T_mid = (*std::next(ATMquote_nearest_K_perT.begin(), ATMquote_nearest_K_perT.size()/2)).second;
    const double target = T_mid.vol * T_mid.vol;

    // kappa: solve mixing formula v_bar + (v0 - v_bar)(1 - e^{-kT})/(kT) = sigma_ATM(T_mid)^2 by bisection.
    // Root exists only if target lies strictly between v0 and v_bar; otherwise documented fallback kappa = 1.5.
    theta_guess.kappa = 1.5;
    if ((target - theta_guess.v0) * (target - theta_guess.v_bar) < 0) {
        auto g_kappa = [T_mid, theta_guess, target](double kappa) {
            return theta_guess.v_bar
                 + (theta_guess.v0 - theta_guess.v_bar) * (1.0 - std::exp(-kappa * T_mid.T)) / (kappa * T_mid.T)
                 - target;
        };

        double kappa_lo = 0.01, kappa_hi = 20.0;
        double g_lo = g_kappa(kappa_lo);
        if (g_lo * g_kappa(kappa_hi) < 0) {          // root inside the bracket
            for (int i = 0; i < 60; i++) {
                double kappa_mid = 0.5 * (kappa_lo + kappa_hi);
                double g_mid = g_kappa(kappa_mid);
                if (g_lo * g_mid <= 0) {
                    kappa_hi = kappa_mid;
                } else {
                    kappa_lo = kappa_mid;
                    g_lo = g_mid;
                }
            }
            theta_guess.kappa = 0.5 * (kappa_lo + kappa_hi);
        }
    }

    // rho from the short-maturity skew: d sigma / dk ~ rho*gamma/(4 sigma), k = ln(K/F) (short-T approximation).
    const auto& [T_min, quotes_min] = *quotes_by_T.begin();
    const double F_min = S0 * std::exp(r * T_min);
    std::vector<std::pair<double, double>> smile_min;   // (k, vol), sorted by k
    for (const auto& quote : quotes_min)
        smile_min.emplace_back(std::log(quote.K / F_min), quote.vol);
    std::sort(smile_min.begin(), smile_min.end());

    auto atm_it = std::min_element(smile_min.begin(), smile_min.end(),
        [](const auto& a, const auto& b) { return std::abs(a.first) < std::abs(b.first); });
    std::size_t atm_idx = static_cast<std::size_t>(std::distance(smile_min.begin(), atm_it));
    std::size_t lo_idx = (atm_idx == 0) ? 0 : atm_idx - 1;                          // one-sided at the edges
    std::size_t hi_idx = (atm_idx == smile_min.size() - 1) ? atm_idx : atm_idx + 1;
    const double slope = (smile_min[hi_idx].second - smile_min[lo_idx].second)
                       / (smile_min[hi_idx].first - smile_min[lo_idx].first);

    theta_guess.gamma = 0.5;   // documented default: slope only pins rho*gamma
    theta_guess.rho = std::clamp(4.0 * std::sqrt(theta_guess.v0) * slope / theta_guess.gamma, -0.9, 0.9);

    return theta_guess;
}


heston_calibration::HestonCalResult heston_calibration::heston_param_calibration(double S0, double r, heston_calibration::ThetaParams theta_params_start, 
                            const std::vector<heston_calibration::OptionQuote>& vol_quotes, std::optional<double> fixed_kappa){
    if (vol_quotes.empty())
        throw std::invalid_argument("Vol quotations cannot be empty");
    if (std::any_of(vol_quotes.begin(), vol_quotes.end(), [](const heston_calibration::OptionQuote& q ){
        return (q.weight<=0 || !std::isfinite(q.weight));}))
            throw std::invalid_argument("Vol wieghts should be finite and positive!");
    if (fixed_kappa.has_value() && (!std::isfinite(*fixed_kappa) || fixed_kappa<=0))
        throw std::invalid_argument("fixed kappa must be finite and positive if it has value");

    Eigen::VectorXd params (fixed_kappa.has_value() ? 4:5);
    params = theta_param_to_x(theta_params_start, fixed_kappa);
    assert(std::abs(x_back_to_theta_params(params, fixed_kappa).v0 - theta_params_start.v0) < 1e-12);
    assert(std::abs(x_back_to_theta_params(params, fixed_kappa).v_bar - theta_params_start.v_bar) < 1e-12);
    assert(std::abs(x_back_to_theta_params(params, fixed_kappa).rho - theta_params_start.rho) < 1e-12);
    assert(std::abs(x_back_to_theta_params(params, fixed_kappa).gamma - theta_params_start.gamma) < 1e-12);
    assert(fixed_kappa.has_value() ? std::abs(x_back_to_theta_params(params, fixed_kappa).kappa - *fixed_kappa) < 1e-12
    : std::abs(x_back_to_theta_params(params, fixed_kappa).kappa - theta_params_start.kappa) < 1e-12);

    HestonModelFunctor functor (S0, r, vol_quotes, fixed_kappa);
    Eigen::NumericalDiff<HestonModelFunctor> numerical_diff{functor};
    Eigen::LevenbergMarquardt<Eigen::NumericalDiff<HestonModelFunctor>> lm{numerical_diff};
    

// Converting all theta params into their x form
    

    auto status = lm.minimize(params);

    int eigen_code = static_cast<int>(status);
    heston_calibration::HestonCalResult calibrated_result;
    calibrated_result.theta_params_final = x_back_to_theta_params(params, fixed_kappa);

    calibrated_result.eigen_code = eigen_code;
    calibrated_result.nfev = lm.nfev;

    double sum_sqr_error {0.0}, max_error{0.0};
    for (int i = 0; i< static_cast<int>(vol_quotes.size()); ++i){
        double unweighted_error = lm.fvec[i]/vol_quotes[i].weight;
        calibrated_result.errors.push_back(unweighted_error);
        sum_sqr_error += unweighted_error*unweighted_error;
        if (std::abs(unweighted_error) > max_error)
            max_error = std::abs(unweighted_error);
        
    }

    calibrated_result.rmse = std::sqrt(sum_sqr_error)/std::sqrt(vol_quotes.size());
    calibrated_result.max_error = max_error;

    if (eigen_code == 1 || eigen_code == 2 || eigen_code == 3)
        calibrated_result.final_status = CalibrationStatus::converged;
    if (eigen_code == 5)
        calibrated_result.final_status = CalibrationStatus::max_evaluations;
    return calibrated_result;
}