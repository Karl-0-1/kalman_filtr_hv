#ifndef KALMAN_FILTER_H
#define KALMAN_FILTER_H

// If compiling inside Vitis HLS (which defines __SYNTHESIS__), we include
// the vendor's actual ap_fixed.h. Otherwise, we use our local mock version.
#if defined(__SYNTHESIS__) || defined(HLS_SYNTHESIS) || defined(__HLS_SYNTHESIS__)
#include <ap_fixed.h>
#else
#include "ap_fixed_mock.h"
#endif

// Matrix Dimensions
#define STATE_DIM 2
#define MEAS_DIM 1

// Custom Type Definition
typedef ap_fixed<32, 16> data_t;

// Top-Level Function Signature
void kalman_filter_top(const data_t z, data_t state[2]);

// Silence unused label warnings in standard compilers (labels are required for HLS pragma targets)
#if !defined(__SYNTHESIS__) && (defined(__GNUC__) || defined(__clang__))
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-label"
#endif

// Inline Matrix Multiplication Helper: C = A * B
// A is M x N, B is N x P, C is M x P
template<int M, int N, int P>
inline void mat_mul(const data_t A[M][N], const data_t B[N][P], data_t C[M][P]) {
#pragma HLS inline
    mat_mul_i: for (int i = 0; i < M; i++) {
        #pragma HLS unroll
        mat_mul_j: for (int j = 0; j < P; j++) {
            #pragma HLS unroll
            data_t sum = 0;
            mat_mul_k: for (int k = 0; k < N; k++) {
                #pragma HLS unroll
                sum += A[i][k] * B[k][j];
            }
            C[i][j] = sum;
        }
    }
}

// Inline Matrix Addition Helper: C = A + B
template<int M, int N>
inline void mat_add(const data_t A[M][N], const data_t B[M][N], data_t C[M][N]) {
#pragma HLS inline
    mat_add_i: for (int i = 0; i < M; i++) {
        #pragma HLS unroll
        mat_add_j: for (int j = 0; j < N; j++) {
            #pragma HLS unroll
            C[i][j] = A[i][j] + B[i][j];
        }
    }
}

// Inline Matrix Subtraction Helper: C = A - B
template<int M, int N>
inline void mat_sub(const data_t A[M][N], const data_t B[M][N], data_t C[M][N]) {
#pragma HLS inline
    mat_sub_i: for (int i = 0; i < M; i++) {
        #pragma HLS unroll
        mat_sub_j: for (int j = 0; j < N; j++) {
            #pragma HLS unroll
            C[i][j] = A[i][j] - B[i][j];
        }
    }
}

// Inline Matrix Transpose Helper: AT = A^T
template<int M, int N>
inline void mat_transpose(const data_t A[M][N], data_t AT[N][M]) {
#pragma HLS inline
    mat_trans_i: for (int i = 0; i < M; i++) {
        #pragma HLS unroll
        mat_trans_j: for (int j = 0; j < N; j++) {
            #pragma HLS unroll
            AT[j][i] = A[i][j];
        }
    }
}

// Analytical division/inversion helper for 1x1 matrix: S_inv = 1 / S
inline void mat_inverse_1x1(const data_t A[1][1], data_t A_inv[1][1]) {
#pragma HLS inline
    A_inv[0][0] = (data_t)1 / A[0][0];
}

#if !defined(__SYNTHESIS__) && (defined(__GNUC__) || defined(__clang__))
#pragma GCC diagnostic pop
#endif

#endif // KALMAN_FILTER_H
