#include <iostream>
#include <iomanip>
#include <cmath>
#include <random>
#include <vector>
#include <cassert>
#include "kalman_filter.h"

// Double-precision floating-point Kalman Filter Reference implementation
class DoubleKalmanFilterRef {
public:
    double x[STATE_DIM][1];       // State vector [position, velocity]^T
    double P[STATE_DIM][STATE_DIM]; // Covariance matrix

    DoubleKalmanFilterRef() {
        // Initialize state to 0
        x[0][0] = 0.0;
        x[1][0] = 0.0;
        // Initialize covariance to Identity
        P[0][0] = 1.0; P[0][1] = 0.0;
        P[1][0] = 0.0; P[1][1] = 1.0;
    }

    void step(double z) {
        const double dt = 0.1;
        
        // F = [[1, dt], [0, 1]]
        const double F[2][2] = {
            {1.0, dt},
            {0.0, 1.0}
        };
        

        // Q = [[0.005, 0.0001], [0.0001, 0.005]]
        const double Q[2][2] = {
            {0.005, 0.0001},
            {0.0001, 0.005}
        };
        
        // R = [[0.05]]
        const double R = 0.05;

        // ----------------------------------------------------
        // PREDICT STEP
        // ----------------------------------------------------
        // x_pred = F * x
        double x_pred[2][1];
        x_pred[0][0] = F[0][0]*x[0][0] + F[0][1]*x[1][0];
        x_pred[1][0] = F[1][0]*x[0][0] + F[1][1]*x[1][0];

        // P_pred = F * P * F^T + Q
        double FP[2][2];
        FP[0][0] = F[0][0]*P[0][0] + F[0][1]*P[1][0];
        FP[0][1] = F[0][0]*P[0][1] + F[0][1]*P[1][1];
        FP[1][0] = F[1][0]*P[0][0] + F[1][1]*P[1][0];
        FP[1][1] = F[1][0]*P[0][1] + F[1][1]*P[1][1];

        double FPF_T[2][2];
        FPF_T[0][0] = FP[0][0]*F[0][0] + FP[0][1]*F[0][1];
        FPF_T[0][1] = FP[0][0]*F[1][0] + FP[0][1]*F[1][1];
        FPF_T[1][0] = FP[1][0]*F[0][0] + FP[1][1]*F[0][1];
        FPF_T[1][1] = FP[1][0]*F[1][0] + FP[1][1]*F[1][1];

        double P_pred[2][2];
        P_pred[0][0] = FPF_T[0][0] + Q[0][0];
        P_pred[0][1] = FPF_T[0][1] + Q[0][1];
        P_pred[1][0] = FPF_T[1][0] + Q[1][0];
        P_pred[1][1] = FPF_T[1][1] + Q[1][1];

        // ----------------------------------------------------
        // UPDATE STEP
        // ----------------------------------------------------
        // y = z - H * x_pred
        double y = z - x_pred[0][0];

        // S = H * P_pred * H^T + R = P_pred[0][0] + R
        double S = P_pred[0][0] + R;

        // K = P_pred * H^T * S^-1
        double K[2][1];
        K[0][0] = P_pred[0][0] / S;
        K[1][0] = P_pred[1][0] / S;

        // x = x_pred + K * y
        x[0][0] = x_pred[0][0] + K[0][0] * y;
        x[1][0] = x_pred[1][0] + K[1][0] * y;

        // P = (I - K * H) * P_pred
        // I - K * H is [[1 - K[0], 0], [-K[1], 1]]
        double I_minus_KH[2][2];
        I_minus_KH[0][0] = 1.0 - K[0][0];
        I_minus_KH[0][1] = 0.0;
        I_minus_KH[1][0] = -K[1][0];
        I_minus_KH[1][1] = 1.0;

        P[0][0] = I_minus_KH[0][0]*P_pred[0][0] + I_minus_KH[0][1]*P_pred[1][0];
        P[0][1] = I_minus_KH[0][0]*P_pred[0][1] + I_minus_KH[0][1]*P_pred[1][1];
        P[1][0] = I_minus_KH[1][0]*P_pred[0][0] + I_minus_KH[1][1]*P_pred[1][0];
        P[1][1] = I_minus_KH[1][0]*P_pred[0][1] + I_minus_KH[1][1]*P_pred[1][1];
    }
};

int main() {
    std::cout << "==========================================================" << std::endl;
    std::cout << "               2D KALMAN FILTER TESTBENCH                 " << std::endl;
    std::cout << "==========================================================" << std::endl;

    const int num_steps = 100;
    const double dt = 0.1;
    const double acc = 0.2; // Constant acceleration model

    // True trajectory tracking
    double pos_true = 0.0;
    double vel_true = 0.0;

    // Measurement noise configuration
    const double R_var = 0.05;
    std::default_random_engine generator(12345); // Fixed seed for reproducibility
    std::normal_distribution<double> noise_dist(0.0, std::sqrt(R_var));

    // Reference filters
    DoubleKalmanFilterRef double_kf;
    
    // Storage for statistics
    std::vector<double> ref_pos_log;
    std::vector<double> ref_vel_log;
    std::vector<double> hls_pos_log;
    std::vector<double> hls_vel_log;

    // Table Header
    std::cout << std::fixed << std::setprecision(5);
    std::cout << std::setw(5)  << "Step" 
              << std::setw(12) << "True Pos" 
              << std::setw(12) << "Meas Z" 
              << std::setw(15) << "Double Pos" 
              << std::setw(15) << "Fixed Pos" 
              << std::setw(15) << "Double Vel" 
              << std::setw(15) << "Fixed Vel" 
              << "\n";
    std::cout << std::string(89, '-') << "\n";

    for (int k = 0; k < num_steps; ++k) {
        // 1. Physics update (Constant acceleration trajectory)
        pos_true += vel_true * dt + 0.5 * acc * dt * dt;
        vel_true += acc * dt;

        // 2. Generate noisy measurement
        double z = pos_true + noise_dist(generator);

        // 3. Step double reference filter
        double_kf.step(z);

        // 4. Step fixed-point HLS filter
        data_t z_fx = (data_t)z;
        data_t state_fx[2];
        kalman_filter_top(z_fx, state_fx);

        // Retrieve results
        double pos_ref = double_kf.x[0][0];
        double vel_ref = double_kf.x[1][0];
        double pos_hls = state_fx[0].to_double();
        double vel_hls = state_fx[1].to_double();

        ref_pos_log.push_back(pos_ref);
        ref_vel_log.push_back(vel_ref);
        hls_pos_log.push_back(pos_hls);
        hls_vel_log.push_back(vel_hls);

        // Print first 15 steps for detailed inspection
        if (k < 15) {
            std::cout << std::setw(5)  << k 
                      << std::setw(12) << pos_true 
                      << std::setw(12) << z 
                      << std::setw(15) << pos_ref 
                      << std::setw(15) << pos_hls 
                      << std::setw(15) << vel_ref 
                      << std::setw(15) << vel_hls 
                      << "\n";
        }
    }
    std::cout << "...\n";
    std::cout << std::string(89, '-') << "\n";

    // 5. Calculate metrics (MSE & Signal Variance)
    double mse_pos = 0.0;
    double mse_vel = 0.0;
    
    double mean_pos_ref = 0.0;
    double mean_vel_ref = 0.0;

    for (int k = 0; k < num_steps; ++k) {
        double diff_pos = ref_pos_log[k] - hls_pos_log[k];
        double diff_vel = ref_vel_log[k] - hls_vel_log[k];
        mse_pos += diff_pos * diff_pos;
        mse_vel += diff_vel * diff_vel;

        mean_pos_ref += ref_pos_log[k];
        mean_vel_ref += ref_vel_log[k];
    }
    mse_pos /= num_steps;
    mse_vel /= num_steps;
    mean_pos_ref /= num_steps;
    mean_vel_ref /= num_steps;

    double var_pos_ref = 0.0;
    double var_vel_ref = 0.0;
    for (int k = 0; k < num_steps; ++k) {
        double dev_pos = ref_pos_log[k] - mean_pos_ref;
        double dev_vel = ref_vel_log[k] - mean_vel_ref;
        var_pos_ref += dev_pos * dev_pos;
        var_vel_ref += dev_vel * dev_vel;
    }
    var_pos_ref /= num_steps;
    var_vel_ref /= num_steps;

    // Percentage of error relative to the signal variance
    double pct_err_pos = (mse_pos / var_pos_ref) * 100.0;
    double pct_err_vel = (mse_vel / var_vel_ref) * 100.0;

    // Reset stream formatting to scientific and high precision for exact comparison
    std::cout << std::scientific << std::setprecision(8);
    std::cout << "Mean Squared Error (MSE) - Position: " << mse_pos << std::endl;
    std::cout << "Mean Squared Error (MSE) - Velocity: " << mse_vel << std::endl;
    std::cout << "Reference Signal Variance - Position: " << var_pos_ref << std::endl;
    std::cout << "Reference Signal Variance - Velocity: " << var_vel_ref << std::endl;
    
    // Calculate and print Max Absolute Error
    double max_err_pos = 0.0;
    double max_err_vel = 0.0;
    for (int k = 0; k < num_steps; ++k) {
        double diff_pos = std::abs(ref_pos_log[k] - hls_pos_log[k]);
        double diff_vel = std::abs(ref_vel_log[k] - hls_vel_log[k]);
        if (diff_pos > max_err_pos) max_err_pos = diff_pos;
        if (diff_vel > max_err_vel) max_err_vel = diff_vel;
    }
    std::cout << "Max Absolute Deviation - Position:  " << max_err_pos << std::endl;
    std::cout << "Max Absolute Deviation - Velocity:  " << max_err_vel << std::endl;

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "Fixed-Point Relative Error (%) - Position: " << pct_err_pos << "%" << std::endl;
    std::cout << "Fixed-Point Relative Error (%) - Velocity: " << pct_err_vel << "%" << std::endl;

    // Assert that quantization deviation remains below 1%
    const double pct_threshold = 1.0;
    assert(pct_err_pos < pct_threshold && "Position quantization error exceeds 1%!");
    assert(pct_err_vel < pct_threshold && "Velocity quantization error exceeds 1%!");

    std::cout << "----------------------------------------------------------" << std::endl;
    std::cout << "SUCCESS: All fixed-point quantization errors are within < 1%." << std::endl;
    std::cout << "==========================================================" << std::endl;

    return 0;
}
