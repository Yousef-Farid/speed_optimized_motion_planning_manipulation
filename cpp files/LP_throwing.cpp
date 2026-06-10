#include <iostream>
#include <vector>
#include <cstdio>
#include <array>
#include <cmath>
#include <fstream>
#include <filesystem>
#include <ilcplex/cplex.h>
#include <ilcplex/ilocplex.h>
#include "franka_model.h"
#include "franka_kinematics.hpp"
#include "franka_ik_He.hpp" 
#include "LP_throwing_subfun.hpp" 
#include <chrono>


int main() {

    // Initial and final positions for 7 joints
    std::vector<double> q0 = {0.560377, -1.12562,   -1.63722, -1.43257, -2.69182, 2.73448, -0.0872665};
    //std::vector<double> q1 = {1.13014,   0.0881114, -1.87792, -1.27768, -2.30966, 2.95637, -0.610865};
    std::vector<double> v0 = {0,         0,          0,        0,        0,       0,        0};
    //std::vector<double> v1 = {0.8059,    1.7171,    -0.3405,   0.2191,   0.5406,  0.3139,  -0.7408};

    std::vector<double> q1 = { 1.21949402,  0.13187772, -1.82425647, -1.36649564, -2.16822116,  2.96863484, -0.58914102};
    std::vector<double> v1 = { 0.89486388,  1.87605911, -0.60307927,  0.41360291,  0.74335623,  0.28419595, -1.0090848};



    int Num_joints = q0.size();
    std::cout << "Num_joints: " << Num_joints << std::endl;
    
    //std::array<double, 11> s = { 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0 };
    int Segmentation_Number = 10; // Number of segments
    std::vector<double> s = segmentRange(Segmentation_Number);

    int N = s.size() - 2;
    std::vector<double> Delta(N, 0.0);

    for (int i = 0; i < N; i++) {
        Delta[i] = s[i + 2] - s[i + 1];
    }


    // Initialize the array of JointData for 7 joints
    //std::array<JointData, Num_joints> all_joints;
    std::vector<JointData> all_joints(Num_joints); // Dynamic size

    // Fill vectors for each joint with size equal to the number of s values
    for (auto& joint : all_joints) {
        joint.q.resize(N);
        joint.dq_ds.resize(N);
        joint.d2q_ds2.resize(N);
        joint.d3q_ds3.resize(N);
    }

    // Loop through s values (excluding s[1] and s[s.size()-1])
    for (size_t i = 0; i < N; ++i) {
        double s_in = s[i + 1];

        // Compute trajectory at this s_in
        auto result = computeTrajectory(q0, q1, v0, v1, s_in);

        // Store the result for each joint
        for (size_t j = 0; j < Num_joints; ++j) {
            all_joints[j].q[i] = result[0][j];
            all_joints[j].dq_ds[i] = result[1][j];
            all_joints[j].d2q_ds2[i] = result[2][j];
            all_joints[j].d3q_ds3[i] = result[3][j];
        }
    }
    
    // Initialize the matrices for velocity, acceleration, and torque constraints
    Eigen::MatrixXd A_v(Num_joints * N, N);                  // Velocity matrix
    Eigen::MatrixXd A_a(2 * Num_joints * (N - 1), N);       // Acceleration matrix
    Eigen::MatrixXd A_tau(2 * Num_joints * (N - 1), N);     // Torque matrix
    Eigen::MatrixXd A_j(2 * Num_joints * (N - 2), N);       // Jerk matrix

    Eigen::VectorXd b_v(Num_joints * N);                    // Velocity constraint vector
    Eigen::VectorXd b_a(2 * Num_joints * (N - 1));          // Acceleration constraint vector
    Eigen::VectorXd b_tau(2 * Num_joints * (N - 1));        // Torque constraint vector
    Eigen::VectorXd b_j(2 * Num_joints * (N - 2));          // Jerk constraint vector

    // Combined sizes
    int rows_A_va_tau = A_v.rows() + A_a.rows() + A_tau.rows();
    Eigen::MatrixXd A_va_tau(rows_A_va_tau, N);
    Eigen::VectorXd b_va_tau(rows_A_va_tau);

    int rows_A_va_tau_j = rows_A_va_tau + A_j.rows();
    Eigen::MatrixXd A_va_tau_j(rows_A_va_tau_j, N);
    Eigen::VectorXd b_va_tau_j(rows_A_va_tau_j);

    A_v.setZero();

    // Velocity constraints
    int row = 0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < Num_joints; j++) {
            double q_prime = all_joints[j].dq_ds[i];
            A_v(row, i) = q_prime * q_prime;
            b_v(row) = VELOCITY_LIMITS[j] * VELOCITY_LIMITS[j]; // assume defined
            row++;
        }
    }

    // Acceleration constraints
    A_a.setZero();
    row = 0;
    for (int i = 0; i < N - 1; i++) {
        double delta = Delta[i];
        for (int j = 0; j < Num_joints; j++) {
            double q_prime_i  = all_joints[j].dq_ds[i];
            double q_double_i = all_joints[j].d2q_ds2[i];

            A_a(row, i)     = q_double_i - q_prime_i / (2.0 * delta);
            A_a(row, i + 1) = q_prime_i / (2.0 * delta);
            b_a(row) = ACCELERATION_LIMITS[j];
            row++;

            A_a(row, i)     = -(q_double_i - q_prime_i / (2.0 * delta));
            A_a(row, i + 1) = -q_prime_i / (2.0 * delta);
            b_a(row) = ACCELERATION_LIMITS[j];
            row++;
        }
    }

    // Torque constraints using calculateDynamics
    A_tau.setZero();
    Eigen::VectorXd q_k(Num_joints), dq_k(Num_joints), ddq_k(Num_joints);
    int row_tau = 0;
    for (int seg = 0; seg < N - 1; ++seg) {
        double delta = Delta[seg];
        for (int j = 0; j < Num_joints; ++j) {
            q_k(j) = all_joints[j].q[seg];
            dq_k(j) = all_joints[j].dq_ds[seg];
            ddq_k(j) = all_joints[j].d2q_ds2[seg];
        }

        auto dynamics = calculateDynamics(q_k, dq_k, ddq_k); // returns tuple<Eigen::VectorXd,...>
        Eigen::VectorXd m_k = std::get<0>(dynamics);
        Eigen::VectorXd c_k = std::get<1>(dynamics);
        Eigen::VectorXd g_k = std::get<2>(dynamics);

        for (int j = 0; j < Num_joints; ++j) {
            // Fill the matrix A_tau
            A_tau(row_tau, seg)     = c_k(j) - m_k(j) / (2.0 * delta);
            A_tau(row_tau, seg + 1) = m_k(j) / (2.0 * delta);
            b_tau(row_tau) = TORQUE_LIMITS[j] - g_k(j);
            row_tau++;

            A_tau(row_tau, seg)     = -(c_k(j) - m_k(j) / (2.0 * delta));
            A_tau(row_tau, seg + 1) = -m_k(j) / (2.0 * delta);
            b_tau(row_tau) = TORQUE_LIMITS[j] + g_k(j);
            row_tau++;
        }
    }

    // Combine A_v, A_a, A_tau into A_va_tau using block assignment
    int r0 = 0;
    A_va_tau.block(r0, 0, A_v.rows(), N) = A_v;
    r0 += A_v.rows();
    A_va_tau.block(r0, 0, A_a.rows(), N) = A_a;
    r0 += A_a.rows();
    A_va_tau.block(r0, 0, A_tau.rows(), N) = A_tau;

    // Combine b vectors
    int br = 0;
    b_va_tau.segment(br, b_v.size()) = b_v;
    br += b_v.size();
    b_va_tau.segment(br, b_a.size()) = b_a;
    br += b_a.size();
    b_va_tau.segment(br, b_tau.size()) = b_tau;

    // Solve first LP
    std::vector<double> solutionLP1 = solveLP(A_va_tau, b_va_tau, N);

    // Jerk constraints
    A_j.setZero();
    row = 0;
    for (int i = 0; i < N - 2; i++) {
        double delta = Delta[i];
        for (int j = 0; j < Num_joints; j++) {
            double q_pr_i   = all_joints[j].dq_ds[i];
            double q_pr_ii  = all_joints[j].d2q_ds2[i];
            double q_pr_iii = all_joints[j].d3q_ds3[i];

            double beta1 = q_pr_iii - (3.0 * q_pr_ii) / (2.0 * delta) + (q_pr_i) / (2.0 * delta * delta);
            double beta2 = (3.0 * q_pr_ii) / (2.0 * delta) - (q_pr_i) / (delta * delta);
            double beta3 = (q_pr_i) / (2.0 * delta * delta);

            // protect against negative or zero solutionLP1[i] (avoid domain error for sqrt)
            double s_val = solutionLP1[i];
            if (s_val <= 0.0) s_val = 1e-8; // small epsilon

            double gamma1 = -JERK_LIMITS[j] / std::sqrt(s_val);
            double gamma2 =  JERK_LIMITS[j] / std::sqrt(s_val);

            A_j(row, i)     = beta1;
            A_j(row, i + 1) = beta2;
            A_j(row, i + 2) = beta3;
            b_j(row) = gamma2;
            row++;

            A_j(row, i)     = -beta1;
            A_j(row, i + 1) = -beta2;
            A_j(row, i + 2) = -beta3;
            b_j(row) = -gamma1;
            row++;
        }
    }

    // Combine A_va_tau and A_j into A_va_tau_j (block)
    int rA = 0;
    A_va_tau_j.block(rA, 0, A_va_tau.rows(), N) = A_va_tau;
    rA += A_va_tau.rows();
    A_va_tau_j.block(rA, 0, A_j.rows(), N) = A_j;

    // Combine b vectors
    int rb = 0;
    b_va_tau_j.segment(rb, b_va_tau.size()) = b_va_tau;
    rb += b_va_tau.size();
    b_va_tau_j.segment(rb, b_j.size()) = b_j;

    // Solve LP2
    std::vector<double> solutionLP2 = solveLP(A_va_tau_j, b_va_tau_j, N);
    
    // ===========================
    // B-Spline Trajectory Section
    // ===========================
    std::vector<double> x(N + 2, 0.0);
    for (int i = 0; i < N; ++i) {
        x[i + 1] = solutionLP2[i];
    }
    x[N + 1] = 0.0;

    // Solve AC = b 
    std::vector<double> Cvec = solveEquations(x, Delta[0], N);
    // Construct x(s) = \dot{s}^2
    std::vector<double> s_global;
    std::vector<double> x_vals;
    std::vector<double> x_dot_vals;

    int total_samples = 707;

    Eigen::Matrix4d M;
    M <<  1,  4,  1, 0,
         -3,  0,  3, 0,
          3, -6,  3, 0,
         -1,  3, -3, 1;

    // Step through s globally
    for (int i = 0; i < total_samples; i++) {
        double s = double(i) / double(total_samples - 1); // s goes from 0 to 1

        // Determine segment index
        int seg = std::min(int(s * (Cvec.size() - 3)), int(Cvec.size() - 4)); 
        double s_i = double(seg) / double(Cvec.size() - 3); // start of segment
        double delta_s = 1.0 / double(Cvec.size() - 3);      // segment length

        double s_m = (s - s_i) / delta_s; // local s in [0,1]

        // Basis vectors
        Eigen::Vector4d v(1.0, s_m, s_m*s_m, s_m*s_m*s_m);
        //Eigen::Vector4d dv(0.0, 1.0, 2.0*s_m, 3.0*s_m*s_m);

        // Cubic coefficients for this segment
        Eigen::Vector4d Csegment(
            Cvec[seg],
            Cvec[seg+1],
            Cvec[seg+2],
            Cvec[seg+3]
        );

        double phi  = (1.0 / 6.0) * v.transpose().dot(M * Csegment);
        //double dphi = (1.0 / 6.0) * dv.transpose().dot(M * Csegment);

        s_global.push_back(s);
        x_vals.push_back(phi);
        //x_dot_vals.push_back(dphi / delta_s);
    }
    std::vector<double> sddot_cubic = compute_derivative(s_global, x_vals);
    
    // Calculate q(s) and its derivative (q'(s), q''(s), q'''(s)) for all samples during 4.5 seconds
    int N_ssn = s_global.size() + 1;
    for (auto& joint : all_joints) {
        joint.q.resize(N_ssn);
        joint.dq_ds.resize(N_ssn);
        joint.d2q_ds2.resize(N_ssn);
        joint.d3q_ds3.resize(N_ssn);
    }

    // Loop through s values (excluding s[1] and s[s.size()-1])
    for (size_t i = 0; i < N_ssn; ++i) {

        // Compute trajectory at this s_in
        auto result = computeTrajectory(q0, q1, v0, v1, s_global[i]);

        // Store the result for each joint
        for (size_t j = 0; j < Num_joints; ++j) {
            all_joints[j].q[i] = result[0][j];
            all_joints[j].dq_ds[i] = result[1][j];
            all_joints[j].d2q_ds2[i] = result[2][j];
            all_joints[j].d3q_ds3[i] = result[3][j];
        }
    }

    
    // Vector to store tau(s) values, q_s, and dq_ds_s values
    std::vector<Eigen::VectorXd> tau_s_values;
    std::vector<Eigen::VectorXd> q_s_values;
    std::vector<Eigen::VectorXd> dq_ds_s_values;

    // Process each s value
    for (size_t i = 0; i < 707; ++i) {

        // Retrieve joint states and derivatives at s (replace with actual joint data)
        Eigen::VectorXd q_s(Num_joints);
        Eigen::VectorXd dq_ds_s(Num_joints);
        Eigen::VectorXd d2q_ds2_s(Num_joints);

        for (size_t j = 0; j < Num_joints; ++j) {
            q_s[j] = all_joints[j].q[i];  // Example, replace with actual values
            dq_ds_s[j] = all_joints[j].dq_ds[i];  // Example, replace with actual values
            d2q_ds2_s[j] = all_joints[j].d2q_ds2[i];  // Example, replace with actual values
        }

        // Compute m(s), c(s), g(s)
        auto dynamics = calculateDynamics(q_s, dq_ds_s, d2q_ds2_s);
        Eigen::VectorXd m_s = std::get<0>(dynamics);
        Eigen::VectorXd c_s = std::get<1>(dynamics);
        Eigen::VectorXd g_s = std::get<2>(dynamics);

        // Compute tau(s)
        Eigen::VectorXd tau_s = m_s * sddot_cubic[i] + c_s * x_vals[i] + g_s;
        tau_s_values.push_back(tau_s);
        q_s_values.push_back(q_s);
        dq_ds_s_values.push_back(dq_ds_s);
    }

    // Create Data folder if it doesn't exist
    std::string folderPath = "Data";

    // Output s, sdot, q(s), dot{q(s)} and tau(s)
    std::ofstream outputFile("Data/tau_s_values_throwing.txt");
    if (outputFile.is_open()) {
        outputFile << "s_value, x_vals, q_s values, dq_ds_s values, tau(s) values\n";  // Updated header

        for (size_t i = 0; i < tau_s_values.size(); ++i) {
            outputFile << s_global[i] << ", " << x_vals[i] << ", ";  // Writing s_value and x_vals

            // Write q_s values
            for (size_t j = 0; j < q_s_values[i].size(); ++j) {
                outputFile << q_s_values[i][j];
                if (j < q_s_values[i].size() - 1) {
                    outputFile << ", ";
                }
            }

            outputFile << ", ";

            // Write dq_ds_s values
            for (size_t j = 0; j < dq_ds_s_values[i].size(); ++j) {
                outputFile << dq_ds_s_values[i][j]*sqrt(x_vals[i]);
                if (j < dq_ds_s_values[i].size() - 1) {
                    outputFile << ", ";
                }
            }

            outputFile << ", ";

            // Write tau_s values
            for (size_t j = 0; j < tau_s_values[i].size(); ++j) {
                outputFile << tau_s_values[i][j];
                if (j < tau_s_values[i].size() - 1) {
                    outputFile << ", ";
                }
            }

            outputFile << "\n";
        }

        outputFile.close();
        std::cout << "s_value, x_vals, q_s values, dq_ds_s values, tau(s) values saved in 'Data/tau_s_values_throwing.txt'.\n";
    }
    else {
        std::cerr << "Unable to open file for writing.\n";
    }
    /**/


   
    return 0;
}
