#pragma once
#include <vector>
#include <optional>

namespace heston_calibration{
    enum class CalibrationStatus{converged, max_evaluations, failed};
    struct ThetaParams{
        double v0,
            v_bar,
            rho,
            kappa,
            gamma;
    };

    struct OptionQuote{
        double K,
            T,
            vol,
            weight = 1.0;
    };

    struct HestonCalResult{
        ThetaParams theta_params_final {0, 0, 0, 0, 0};
        double max_error {0}, rmse {0};
        CalibrationStatus final_status {CalibrationStatus::failed};
        int nfev {0}, eigen_code {-1}; // Eigen code of -1 states  the eigen module did not run.
        std::vector<double> errors;
    };

    [[nodiscard]] ThetaParams initial_guess(double S0, double r, const std::vector<OptionQuote>& quotes);
    
    HestonCalResult heston_param_calibration(double S0, double r, ThetaParams theta_params_initial, const std::vector<OptionQuote>& vol_quotes, std::optional<double> fixed_kappa = std::nullopt);
}