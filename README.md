# 2D Kalman Filter for Vitis HLS

This repository contains a synthesizable, high-performance C++ implementation of a 2D Kalman Filter designed for FPGA deployment using **Vitis HLS**. 

The design is optimized to run with an **Initiation Interval (II) of 1**, ensuring high-throughput processing. It also includes a bit-accurate simulation harness so you can test and verify the fixed-point quantization effects locally using standard compilers (`g++` / `clang++`) without needing Vivado/Vitis HLS installed.

---

## 1. Directory Structure

*   `kalman_filter.h`: Top-level function signature, data types (`ap_fixed<32, 16>`), and HLS-inlined matrix math helpers.
*   `kalman_filter.cpp`: Core synthesizable Kalman Filter logic containing the Predict and Update steps, static state/covariance registers, and compiler optimization pragmas.
*   `ap_fixed_mock.h`: A custom, bit-accurate header-only emulation of Xilinx's `ap_fixed` library. This allows local GCC/Clang compilers to perform true fixed-point arithmetic (truncation and two's complement wrap-around) for local verification.
*   `tb_kalman.cpp`: Comprehensive testbench generating a true physical trajectory (constant-acceleration), adding Gaussian measurement noise, running a double-precision reference filter, and asserting that the fixed-point filter's MSE deviation is $< 1\%$ of the signal variance.
*   `Makefile`: Local build configuration to build and run the simulation using `g++`.

---

## 2. Algorithm Architecture

The filter tracks a 2D state vector $x = [position, velocity]^T$ from 1D position measurements $z = [measured\_position]$.

### System Modeling
*   **State Vector ($x$):** $2 \times 1$
*   **Covariance Matrix ($P$):** $2 \times 2$
*   **State Transition ($F$):** $2 \times 2$ (Constant velocity dynamics with $dt = 0.1\text{s}$)
    $$F = \begin{bmatrix} 1.0 & 0.1 \\ 0.0 & 1.0 \end{bmatrix}$$
*   **Measurement Matrix ($H$):** $1 \times 2$ (Extracts position only)
    $$H = \begin{bmatrix} 1.0 & 0.0 \end{bmatrix}$$
*   **Process Noise ($Q$):** $2 \times 2$ covariance matrix
*   **Measurement Noise ($R$):** $1 \times 1$ covariance (scalar value representing noise variance)

### Equations
1.  **Predict Step:**
    *   $x_{k|k-1} = F \cdot x_{k-1}$
    *   $P_{k|k-1} = F \cdot P_{k-1} \cdot F^T + Q$
2.  **Update Step:**
    *   $y_k = z_k - H \cdot x_{k|k-1}$ (Innovation)
    *   $S_k = H \cdot P_{k|k-1} \cdot H^T + R$ (Innovation Covariance)
    *   $K_k = P_{k|k-1} \cdot H^T \cdot S_k^{-1}$ (Kalman Gain)
    *   $x_{k|k} = x_{k|k-1} + K_k \cdot y_k$ (Updated State)
    *   $P_{k|k} = (I - K_k \cdot H) \cdot P_{k|k-1}$ (Updated Covariance)

*Note: Since the measurement is 1D, the innovation covariance $S$ is a scalar ($1 \times 1$). The matrix inversion step $S_k^{-1}$ is calculated analytically in hardware using standard reciprocal division, preventing the need for complex matrix decomposition.*

---

## 3. HLS Optimizations & Pragmas

To achieve single-cycle throughput (`II=1`) and low latency, several HLS pragmas are used:

1.  **High-Throughput Pipelining:**
    ```cpp
    #pragma HLS pipeline II=1
    ```
    Placed at the top of the `kalman_filter_top` function to instruct the HLS compiler to construct a pipelined architecture capable of receiving a new measurement every single clock cycle.

2.  **Register Partitioning:**
    ```cpp
    #pragma HLS array_partition variable=x complete dim=0
    #pragma HLS array_partition variable=P complete dim=0
    ...
    ```
    All matrix buffers—including the persistent `static` state vector $x$ and covariance matrix $P$—are completely partitioned. This converts array memories into individual registers, allowing the pipeline to perform concurrent reads and writes to any element in a single cycle.

3.  **Function Inlining:**
    ```cpp
    #pragma HLS inline
    ```
    Applied to matrix helper routines (`mat_mul`, `mat_add`, `mat_sub`, `mat_transpose`, and `mat_inverse_1x1`). This embeds the math logic directly inside the pipelined top-level function, removing function call overhead and allowing the compiler to optimize across block boundaries.

4.  **Loop Unrolling:**
    ```cpp
    #pragma HLS unroll
    ```
    Used on all loops in matrix operations. When combined with array partitioning, loop unrolling implements the matrix math using parallel DSP blocks and registers on the FPGA fabric, removing loop latency.

---

## 4. Compile and Run Local Verification

You can compile and run the verification testbench on your local machine using standard tools.

### Prerequisites
*   A C++ compiler supporting C++11 (e.g., `g++` or `clang++`).
*   `make` utility.

### Commands
1.  **Build and Run the Simulation:**
    ```bash
    make run
    ```
2.  **Clean up the compiled executable:**
    ```bash
    make clean
    ```

---

## 5. Verification Results

The testbench generates a physical trajectory with constant acceleration, adds Gaussian noise to simulate sensor readings, and compares the HLS fixed-point output (`ap_fixed<32,16>`) with a double-precision floating-point reference.

Running the testbench yields:
```
==========================================================
               2D KALMAN FILTER TESTBENCH                 
==========================================================
 Step    True Pos      Meas Z     Double Pos      Fixed Pos     Double Vel      Fixed Vel
-----------------------------------------------------------------------------------------
    0     0.00100     0.02599        0.02477        0.02477        0.00244        0.00244
    1     0.00400    -0.12808       -0.06066       -0.06068       -0.13826       -0.13828
    2     0.00900    -0.13090       -0.10303       -0.10306       -0.21434       -0.21436
    3     0.01600     0.14622        0.01228        0.01219        0.16096        0.16110
    ...
-----------------------------------------------------------------------------------------
Mean Squared Error (MSE) - Position: 6.31934586e-08
Mean Squared Error (MSE) - Velocity: 1.29370966e-07
Reference Signal Variance - Position: 9.09208885e+00
Reference Signal Variance - Velocity: 2.94173920e-01
Max Absolute Deviation - Position:  7.06736654e-04
Max Absolute Deviation - Velocity:  9.13112004e-04
Fixed-Point Relative Error (%) - Position: 0.000001%
Fixed-Point Relative Error (%) - Velocity: 0.000044%
----------------------------------------------------------
SUCCESS: All fixed-point quantization errors are within < 1%.
==========================================================
```

The relative error due to 16-bit fractional fixed-point quantization is exceptionally small ($0.000001\%$ for position and $0.000044\%$ for velocity), verifying that `ap_fixed<32, 16>` provides sufficient dynamic range and precision for the application.
