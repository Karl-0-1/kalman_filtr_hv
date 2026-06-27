#include "kalman_filter.h"

void kalman_filter_top(const data_t z, data_t state[2]) {
    // Pipeline the main filtering function to process a new input every clock cycle (II=1)
    #pragma HLS pipeline II=1

    // State Vector x (2x1) and Covariance Matrix P (2x2)
    // Marked as static to persist their values across function invocations on hardware.
    static data_t x[STATE_DIM][1] = {
        {0.0},
        {0.0}
    };
    static data_t P[STATE_DIM][STATE_DIM] = {
        {1.0, 0.0},
        {0.0, 1.0}
    };

    // Partition the persistent state variables completely into registers
    // to enable simultaneous reads/writes within the single-cycle pipeline.
    #pragma HLS array_partition variable=x complete dim=0
    #pragma HLS array_partition variable=P complete dim=0
    #pragma HLS array_partition variable=state complete dim=1

    // Filter Parameters (Constant values)
    const data_t dt = 0.1;
    
    // State transition matrix F (2x2)
    const data_t F[STATE_DIM][STATE_DIM] = {
        {1.0, dt},
        {0.0, 1.0}
    };
    
    // Measurement matrix H (1x2)
    const data_t H[MEAS_DIM][STATE_DIM] = {
        {1.0, 0.0}
    };
    
    // Process noise covariance Q (2x2)
    const data_t Q[STATE_DIM][STATE_DIM] = {
        {0.005, 0.0001},
        {0.0001, 0.005}
    };
    
    // Measurement noise covariance R (1x1)
    const data_t R[MEAS_DIM][MEAS_DIM] = {
        {0.05}
    };
    
    // Identity matrix I (2x2)
    const data_t I[STATE_DIM][STATE_DIM] = {
        {1.0, 0.0},
        {0.0, 1.0}
    };

    // Partition all parameter matrices to allow parallel access without port conflicts
    #pragma HLS array_partition variable=F complete dim=0
    #pragma HLS array_partition variable=H complete dim=0
    #pragma HLS array_partition variable=Q complete dim=0
    #pragma HLS array_partition variable=R complete dim=0
    #pragma HLS array_partition variable=I complete dim=0

    // Temporary variables for the Prediction Step
    data_t x_pred[STATE_DIM][1];
    data_t F_T[STATE_DIM][STATE_DIM];
    data_t FP[STATE_DIM][STATE_DIM];
    data_t FPF_T[STATE_DIM][STATE_DIM];
    data_t P_pred[STATE_DIM][STATE_DIM];

    #pragma HLS array_partition variable=x_pred complete dim=0
    #pragma HLS array_partition variable=F_T complete dim=0
    #pragma HLS array_partition variable=FP complete dim=0
    #pragma HLS array_partition variable=FPF_T complete dim=0
    #pragma HLS array_partition variable=P_pred complete dim=0

    // ----------------------------------------------------
    // PREDICT STEP:
    // x_pred = F * x
    // P_pred = F * P * F^T + Q
    // ----------------------------------------------------
    mat_mul<STATE_DIM, STATE_DIM, 1>(F, x, x_pred);
    mat_transpose<STATE_DIM, STATE_DIM>(F, F_T);
    mat_mul<STATE_DIM, STATE_DIM, STATE_DIM>(F, P, FP);
    mat_mul<STATE_DIM, STATE_DIM, STATE_DIM>(FP, F_T, FPF_T);
    mat_add<STATE_DIM, STATE_DIM>(FPF_T, Q, P_pred);

    // Temporary variables for the Update Step
    data_t z_mat[MEAS_DIM][1] = {{z}};
    data_t Hx[MEAS_DIM][1];
    data_t y[MEAS_DIM][1];
    data_t H_T[STATE_DIM][MEAS_DIM];
    data_t HP[MEAS_DIM][STATE_DIM];
    data_t HPH_T[MEAS_DIM][MEAS_DIM];
    data_t S[MEAS_DIM][MEAS_DIM];
    data_t S_inv[MEAS_DIM][MEAS_DIM];
    data_t PH_T[STATE_DIM][MEAS_DIM];
    data_t K[STATE_DIM][MEAS_DIM];
    data_t Ky[STATE_DIM][1];
    data_t KH[STATE_DIM][STATE_DIM];
    data_t I_minus_KH[STATE_DIM][STATE_DIM];

    #pragma HLS array_partition variable=z_mat complete dim=0
    #pragma HLS array_partition variable=Hx complete dim=0
    #pragma HLS array_partition variable=y complete dim=0
    #pragma HLS array_partition variable=H_T complete dim=0
    #pragma HLS array_partition variable=HP complete dim=0
    #pragma HLS array_partition variable=HPH_T complete dim=0
    #pragma HLS array_partition variable=S complete dim=0
    #pragma HLS array_partition variable=S_inv complete dim=0
    #pragma HLS array_partition variable=PH_T complete dim=0
    #pragma HLS array_partition variable=K complete dim=0
    #pragma HLS array_partition variable=Ky complete dim=0
    #pragma HLS array_partition variable=KH complete dim=0
    #pragma HLS array_partition variable=I_minus_KH complete dim=0

    // ----------------------------------------------------
    // UPDATE STEP:
    // y = z - H * x_pred
    // S = H * P_pred * H^T + R
    // K = P_pred * H^T * S^-1
    // x = x_pred + K * y
    // P = (I - K * H) * P_pred
    // ----------------------------------------------------
    mat_mul<MEAS_DIM, STATE_DIM, 1>(H, x_pred, Hx);
    mat_sub<MEAS_DIM, 1>(z_mat, Hx, y);

    mat_transpose<MEAS_DIM, STATE_DIM>(H, H_T);
    mat_mul<MEAS_DIM, STATE_DIM, STATE_DIM>(H, P_pred, HP);
    mat_mul<MEAS_DIM, STATE_DIM, MEAS_DIM>(HP, H_T, HPH_T);
    mat_add<MEAS_DIM, MEAS_DIM>(HPH_T, R, S);

    // Analytical Division (reciprocal division for scalar/1x1 matrix S)
    mat_inverse_1x1(S, S_inv);

    mat_mul<STATE_DIM, STATE_DIM, MEAS_DIM>(P_pred, H_T, PH_T);
    mat_mul<STATE_DIM, MEAS_DIM, MEAS_DIM>(PH_T, S_inv, K);

    mat_mul<STATE_DIM, MEAS_DIM, 1>(K, y, Ky);
    mat_add<STATE_DIM, 1>(x_pred, Ky, x);

    mat_mul<STATE_DIM, MEAS_DIM, STATE_DIM>(K, H, KH);
    mat_sub<STATE_DIM, STATE_DIM>(I, KH, I_minus_KH);
    mat_mul<STATE_DIM, STATE_DIM, STATE_DIM>(I_minus_KH, P_pred, P);

    // Output current estimated state (position, velocity) to top-level port
    state[0] = x[0][0];
    state[1] = x[1][0];
}
