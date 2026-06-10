#ifndef LP_OA_SUBFUN_HPP
#define LP_OA_SUBFUN_HPP

#include "Eigen/Dense"
#include <vector>
#include <stdexcept>
#include <cmath>
#include <iostream>
#include <array>
#include <fstream>
#include "franka_model.h"
#include <ilcplex/ilocplex.h>
#include "franka_kinematics.hpp"
#include "franka_ik_He.hpp" 
#include <filesystem>
#include <utility>   // for std::pair


// Constants for joint limits
const std::array<double, 7> VELOCITY_LIMITS = { 2.1750, 2.1750, 2.1750, 2.1750, 2.6100, 2.6100, 2.6100 }; // rad/s
const std::array<double, 7> ACCELERATION_LIMITS = { 15, 7.5, 10, 12.5, 15, 20, 20 };                       // rad/s�
const std::array<double, 7> JERK_LIMITS = { 7500, 3750, 5000, 6250, 7500, 10000, 10000 };               // N�mm
const std::array<double, 7> TORQUE_LIMITS = { 87, 87, 87, 87, 12, 12, 12 };


std::vector<std::vector<double>> loadTrajectory(const std::string& filename)
{
    std::vector<std::vector<double>> traj;
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + filename);
    }

    std::string line;
    while (std::getline(file, line)) {
        std::stringstream ss(line);
        std::vector<double> row;
        double val;
        while (ss >> val) {
            row.push_back(val);
        }
        if (!row.empty())
            traj.push_back(row);
    }

    return traj;
}



// Function to compute numerical derivatives
std::vector<double> compute_derivative(const std::vector<double>& X, const std::vector<double>& Y) {
    std::vector<double> derivative(X.size());
    for (size_t i = 1; i < X.size() - 1; ++i) {
        derivative[i] = (Y[i + 1] - Y[i]) / (2*(X[i + 1] - X[i]));
    }
    derivative[0] = (Y[1] - Y[0]) / (2*(X[1] - X[0]));               // Forward difference for the first point
    derivative[X.size() - 1] = (Y[X.size() - 1] - Y[X.size() - 2]) / (2*(X[X.size() - 1] - X[X.size() - 2])); // Backward difference for the last point
    return derivative;
}

// Function to save data to a file
void save_to_file(const std::string& filename, const std::vector<double>& X, const std::vector<double>& Y) {
    std::ofstream file(filename);
    if (file.is_open()) {
        for (size_t i = 0; i < X.size(); ++i) {
            file << X[i] << " " << Y[i] << "\n";
        }
        file.close();
    }
}

// Function to multiply a 1x4 matrix with a 4x4 matrix
vector<double> multiply1x4With4x4(const vector<double>& mat1x4, const vector<vector<double>>& mat4x4) {
    vector<double> result(4, 0.0); // Result will be a 1x4 matrix
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            result[i] += mat1x4[j] * mat4x4[j][i];
        }
    }
    return result;
}

// Function to multiply a 1x4 matrix with a 4x1 matrix (result is a scalar)
double multiply1x4With4x1(const vector<double>& mat1x4, const vector<double>& mat4x1) {
    double result = 0.0; // Result will be a scalar
    for (int i = 0; i < 4; ++i) {
        result += mat1x4[i] * mat4x1[i];
    }
    return result;
}

// Function to calculate B-spline interpolation for one segment
void calculateBsplineSegment(
    double s_i, double s_ip1, double dt, const vector<double>& C,
    const vector<vector<double>>& CoefficientMatrix,
    vector<double>& s_values, vector<double>& phi_values, vector<double>& phi_prime_values) {

    for (double s = s_i + dt; s < s_ip1; s += dt) {
        double sm = (s - s_i) / (s_ip1 - s_i);  // Normalized value within the segment
        double sm_squared = sm * sm;
        double sm_cubed = sm_squared * sm;

        // B-spline basis vectors
        vector<double> BM11 = { 1, sm, sm_squared, sm_cubed };
        vector<double> BM21 = { 0, 1, 2 * sm, 3 * sm_squared };

        // Multiply basis vector with the coefficient matrix
        vector<double> intermediate_phi = multiply1x4With4x4(BM11, CoefficientMatrix);
        vector<double> intermediate_phi_prime = multiply1x4With4x4(BM21, CoefficientMatrix);

        // Compute phi(s) and phi'(s)
        double phi = multiply1x4With4x1(intermediate_phi, C);
        double phi_prime = multiply1x4With4x1(intermediate_phi_prime, C);

        // Store the results
        s_values.push_back(s);
        phi_values.push_back(phi);
        phi_prime_values.push_back(phi_prime);
    }
}

std::vector<double> solveEquations(const std::vector<double>& x, double delta_k, int N) {
    int rows = N + 1;      // equations
    int cols = N + 3;      // control points C[0] ... C[N+2]

    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(rows, cols);
    Eigen::VectorXd b = Eigen::VectorXd::Zero(rows);

    // -------------------------------------------------------
    // (1) First row: -C0 + C2 = (x1 - x0) / delta_k
    // -------------------------------------------------------
    A(0, 0) = -1.0;
    A(0, 2) = 1.0;
    b(0) = (x[1] - x[0]) / delta_k;

    // -------------------------------------------------------
    // (2) Middle rows: x_i = 1/6*C_{i-1} + 2/3*C_i + 1/6*C_{i+1}
    // -------------------------------------------------------
    for (int i = 1; i < N; ++i) {
        A(i, i - 1) = 1.0 / 6.0;
        A(i, i)     = 2.0 / 3.0;
        A(i, i + 1) = 1.0 / 6.0;
        b(i) = x[i];
    }

    // -------------------------------------------------------
    // (3) Last row: -3*C_N + 3*C_{N+2} = 0
    // -------------------------------------------------------
    A(N, N)     = -3.0;
    A(N, N + 2) = 3.0;
    b(N)        = 0.0;

    // -------------------------------------------------------
    // Solve with least squares (rectangular matrix)
    // -------------------------------------------------------
    Eigen::VectorXd C = A.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(b);

    // -------------------------------------------------------
    // Print control points
    // -------------------------------------------------------
    std::cout << "Computed Control Points:\n";
    for (int i = 0; i < cols; ++i) {
        std::cout << "C[" << i << "] = " << std::fixed << std::setprecision(5)
                  << C(i) << "\n";
    }
    std::cout << "... (total " << cols << " control points)\n\n";

    // -------------------------------------------------------
    // Print residual ||A*C - b||
    // -------------------------------------------------------
    double residual = (A * C - b).norm();
    std::cout << "Residual norm ||A*C - b|| = " 
              << std::setprecision(8) << residual << "\n";

    // Convert to std::vector and return
    std::vector<double> C_vec(cols);
    for (int i = 0; i < cols; ++i)
        C_vec[i] = C(i);

    return C_vec;
}

// ------------------------------------------------------------
// Evaluate cubic uniform B-spline segment
// Inputs:
//   C_im1, C_i, C_ip1, C_ip2 : 4 consecutive control points
//   s_m : local segment param in [0, 1]
// Returns:
//   (phi, dphi)
// ------------------------------------------------------------
std::pair<double, double> bspline_segment(
        double C_im1, double C_i, double C_ip1, double C_ip2,
        double s_m)
{
    // Basis matrix M
    Eigen::Matrix4d M;
    M <<  1,  4,  1,  0,
         -3,  0,  3,  0,
          3, -6,  3,  0,
         -1,  3, -3,  1;

    // v = [1, s, s^2, s^3]
    Eigen::Vector4d v;
    v << 1.0, s_m, s_m*s_m, s_m*s_m*s_m;

    // dv = [0, 1, 2s, 3s^2]
    Eigen::Vector4d dv;
    dv << 0.0, 1.0, 2.0*s_m, 3.0*s_m*s_m;

    // Cvec = [C_im1, C_i, C_ip1, C_ip2]
    Eigen::Vector4d Cvec;
    Cvec << C_im1, C_i, C_ip1, C_ip2;

    // phi = (1/6) * v^T M Cvec
    double phi  = (1.0/6.0) * (v.transpose() * M * Cvec)(0,0);
    double dphi = (1.0/6.0) * (dv.transpose() * M * Cvec)(0,0);


    return {phi, dphi};
}



struct CubicPolynomial {
    double a, b, c, d;
};

CubicPolynomial computeCoefficients(double q0, double q1, double v0, double v1) {
    CubicPolynomial coeffs;
    coeffs.d = q0;
    coeffs.c = v0;
    coeffs.a = 2 * (q0 - q1) + v0 + v1;
    coeffs.b = -3 * (q0 - q1) - 2 * v0 - v1;
    return coeffs;
}

// Struct to store trajectory data for one joint
struct JointTrajectory {
    std::vector<double> q;
    std::vector<double> dq_ds;
    std::vector<double> d2q_ds2;
    std::vector<double> d3q_ds3;
};

// Cubic Hermite interpolation over 3 segments [0.0, 0.4], [0.4, 0.7], [0.7, 1.0]
std::vector<std::vector<double>> computeTrajectory(
    const std::vector<double>& q0,
    const std::vector<double>& qs1,
    const std::vector<double>& qs2,
    const std::vector<double>& qT,
    double s)
{
    int Num_joints = q0.size();
    std::vector<std::vector<double>> result(4, std::vector<double>(Num_joints));
    std::vector<std::pair<double, double>> segments = { {0.0, 0.4}, {0.4, 0.7}, {0.7, 1.0} };
    std::vector<std::vector<double>> waypoints = {q0, qs1, qs2, qT};

    for (size_t seg = 0; seg < segments.size(); ++seg) {
        double s0 = segments[seg].first;
        double s1 = segments[seg].second;

        if (s >= s0 && s <= s1) {
            double h = s1 - s0;
            double tau = (s - s0) / h;

            for (int j = 0; j < Num_joints; ++j) {
                double qi0 = waypoints[seg][j];
                double qi1 = waypoints[seg + 1][j];

                double delta_q = qi1 - qi0;

                if (delta_q == 0.0) {
                    // If q1[i] equals q0[i], set derivatives to zero
                    result[0][j] = qi0;
                    result[1][j] = 0.0;
                    result[2][j] = 0.0;
                    result[3][j] = 0.0;
                }
                else {

                // Hermite cubic interpolation (zero boundary slopes by default)
                result[0][j] = (2 * std::pow(tau, 3) - 3 * std::pow(tau, 2) + 1) * qi0
                             + (-2 * std::pow(tau, 3) + 3 * std::pow(tau, 2)) * qi1;

                // First derivative
                result[1][j] = (6 * std::pow(tau, 2) - 6 * tau) * (qi0 - qi1) / h;

                // Second derivative
                result[2][j] = (12 * tau - 6) * (qi0 - qi1) / (h * h);

                // Third derivative (jerk)
                result[3][j] = 12 * (qi1 - qi0) / (h * h * h);
                }
            }
            break;
        }
    }

    return result;
}


std::vector<std::vector<std::vector<double>>> computeTrajectoryFromDataset(
    const std::vector<std::vector<double>>& traj,     // N x 7
    const std::vector<double>& s_global,              // N-vector
    double ds)                                        // spacing in s
{
    int N = traj.size();
    int J = traj[0].size();

    // Output: result[k][derivative][joint]
    // derivative: 0=q, 1=dq, 2=ddq, 3=jerk
    std::vector<std::vector<std::vector<double>>> result(
        N, std::vector<std::vector<double>>(4, std::vector<double>(J, 0.0)));

    for (int k = 0; k < N; k++) {
        // ----- q -----
        result[k][0] = traj[k];

        // ----- dq -----
        for (int j = 0; j < J; j++) {
            if (k == 0)
                result[k][1][j] = (traj[k+1][j] - traj[k][j]) / ds;
            else if (k == N-1)
                result[k][1][j] = (traj[k][j] - traj[k-1][j]) / ds;
            else
                result[k][1][j] = (traj[k+1][j] - traj[k-1][j]) / (2.0 * ds);
        }

        // ----- ddq -----
        for (int j = 0; j < J; j++) {
            if (k == 0 || k == N-1)
                result[k][2][j] = 0.0;
            else
                result[k][2][j] = (traj[k+1][j] - 2 * traj[k][j] + traj[k-1][j]) / (ds*ds);
        }

        // ----- jerk -----
        for (int j = 0; j < J; j++) {
            if (k < 2 || k > N-3)
                result[k][3][j] = 0.0;
            else
                result[k][3][j] =
                    (traj[k+2][j] - 3*traj[k+1][j] + 3*traj[k][j] - traj[k-1][j]) / (ds*ds*ds);
        }
    }

    return result;
}


// Define a structure to hold derivatives for a joint at each time step
struct JointData {
    std::vector<double> q;        // Joint positions
    std::vector<double> dq_ds;    // First derivatives (velocity)
    std::vector<double> d2q_ds2;  // Second derivatives (acceleration)
    std::vector<double> d3q_ds3;  // Third derivatives (jerk)
};

std::vector<double> segmentRange(int N) {
    std::vector<double> segments;
    double step = 1.0 / N;
    for (int i = 0; i <= N; ++i) {
        segments.push_back(i * step);
    }
    return segments;
}

// Overloaded function to handle 1D vectors
void saveVectorToFile(const std::vector<double>& vec, const std::string& filename) {
    // Prepend the folder path
    std::string filepath = filename;

    std::ofstream file(filepath);
    if (file.is_open()) {
        for (const auto& val : vec) {
            file << val << "\n";
        }
        file.close();
    }
    else {
        std::cerr << "Unable to open file " << filepath << std::endl;
    }
}

std::tuple<Eigen::MatrixXd, Eigen::MatrixXd, Eigen::VectorXd> calculateDynamics(
    const Eigen::VectorXd& q, const Eigen::VectorXd& dq, const Eigen::VectorXd& ddq) {

    // Calculate mass matrix M(q(s)) and multiply by q'(s)
    Eigen::MatrixXd M_matrix = MassMatrix(q);
    Eigen::VectorXd m_out = M_matrix * dq;

    // Calculate coriolis term: M(q(s))q''(s) + C(q(s), q'(s))q'(s)
    Eigen::MatrixXd C_matrix = CoriolisMatrix(q, dq);
    Eigen::VectorXd c_out = M_matrix * ddq + C_matrix * dq;

    // Calculate friction term: tau_f(q(s)) * sign(q'(s)) + G(q(s))
    Eigen::VectorXd tau_f = Friction(dq);
    Eigen::VectorXd G_vector = GravityVector(q);
    Eigen::VectorXd sign_dq = dq.array().sign();
    Eigen::VectorXd g_out = tau_f.cwiseProduct(sign_dq) + G_vector;

    return std::make_tuple(m_out, c_out, g_out);
}


std::vector<double> solveLP(const Eigen::MatrixXd& A_Matrix, const Eigen::VectorXd& b_Matrix, int numVars) {
    std::vector<double> result; // To store the optimization results
    std::cout << "Number of variables: " << numVars << std::endl;

    IloEnv env;
    try {
        IloModel model(env);
        IloNumVarArray x(env);

        // Define variables with custom bounds
        for (int i = 0; i < numVars; ++i) {
            if (i == 0) {
                x.add(IloNumVar(env, 0.01, 0.1));         // x[0] ∈ [0.0, 0.1]
            } 
            else if (i == 1) {
                x.add(IloNumVar(env, 0.05, 0.15));        // x[1] ∈ [0.01, 0.1]
            }
            else if (i == 28) {
                x.add(IloNumVar(env, 0.00002, 0.0002));        // x[8] ∈ [0.01, 0.1]
            }  
            else {
                x.add(IloNumVar(env, 0.06, 0.3)); // other variables ∈ [0.0, ∞)
            }
        }

        // Define objective
        IloExpr objective(env);
        for (int i = 0; i < numVars; ++i) {
            objective += x[i];
        }
        model.add(IloMaximize(env, objective));
        objective.end();

        // Add constraints
        for (int i = 0; i < A_Matrix.rows(); ++i) {
            IloExpr constraint(env);
            for (int j = 0; j < numVars; ++j) {
                constraint += A_Matrix(i, j) * x[j];
            }
            model.add(constraint <= b_Matrix[i]);
            constraint.end();
        }

        // Solve the model
        IloCplex cplex(model);
        if (cplex.solve()) {
            double T = 0.0;
            double ds = 1.0 / 30.0;
            result.resize(numVars);

            std::cout << "Optimal solution found!" << std::endl;
            for (int i = 0; i < numVars; ++i) {
                double x_val = cplex.getValue(x[i]);
                result[i] = x_val;
                std::cout << "x[" << i << "]: " << x_val << std::endl;

                T += ds / (sqrt(x_val)); // safe to do since x_val is a double
            }

            std::cout << "Objective value: " << cplex.getObjValue() << std::endl;
            std::cout << "Final value of time T_obstacle: " << T << std::endl;
        } else {
            std::cerr << "No feasible solution found!" << std::endl;
        }

    } catch (IloException& e) {
        std::cerr << "CPLEX Exception: " << e.getMessage() << std::endl;
    } catch (...) {
        std::cerr << "Unknown exception occurred." << std::endl;
    }

    env.end();
    return result;
}



// Function to set up and solve optimization problem
std::vector<double> solveLP3(const Eigen::MatrixXd& A_Matrix, const Eigen::VectorXd& b_Matrix, int N, double delta) {
    std::vector<double> C(N + 4); // Result vector for C

    IloEnv env;
    try {
        IloModel model(env);

        // Define decision variables x[i], including x[0] to x[N+1]
        IloNumVarArray x(env, N + 2, 0.5, 10, ILOFLOAT);

        // Define C variables (C[0] to C[N+3])
        IloNumVarArray C_vars(env, N + 4, -IloInfinity, IloInfinity, ILOFLOAT);

        IloExpr objective(env);

        // Objective: Maximize the sum of x[i] (excluding x[0] and x[N+1])
        for (int i = 1; i <= N; ++i) {
            objective += x[i];
        }
        model.add(IloMaximize(env, objective));
        objective.end();

        // Constraints for Ax <= b
        for (int i = 0; i < A_Matrix.rows(); ++i) {
            IloExpr constraint(env);
            for (int j = 0; j < N; ++j) {
                constraint += A_Matrix(i, j) * x[j + 1];
            }
            model.add(constraint <= b_Matrix[i]);
            constraint.end();
        }

        // Grid point constraints for C
        for (int i = 1; i <= N + 1; ++i) {
            IloExpr grid_constraint(env);
            grid_constraint = C_vars[i + 1] - 6.0 * x[i] + 4.0 * C_vars[i] + C_vars[i - 1];
            model.add(grid_constraint == 0);
            grid_constraint.end();
        }

        // Boundary conditions for C
        model.add(C_vars[2] == (x[1] - x[0]) / delta + C_vars[0]);
        model.add(C_vars[N + 3] == C_vars[N + 1]);

        // Constraints for x[0] = 0 and x[N+1] = x[N]
        model.add(x[0] == 0);
        model.add(x[N + 1] == x[N]);

        // Solve the model
        IloCplex cplex(model);
        if (cplex.solve()) {
            std::cout << "Optimal solution found!" << std::endl;

            // Retrieve C variables
            for (int i = 0; i < N + 4; ++i) {
                C[i] = cplex.getValue(C_vars[i]);
                //std::cout << "C[" << i << "]: " << C[i] << std::endl;
            }
            //std::cout << "Objective value: " << cplex.getObjValue() << std::endl;
        }
        else {
            //std::cerr << "No feasible solution found!" << std::endl;
        }
    }
    catch (IloException& e) {
        //std::cerr << "CPLEX Exception: " << e.getMessage() << std::endl;
    }
    catch (...) {
        //std::cerr << "Unknown exception occurred." << std::endl;
    }
    env.end();
    return C; // Return the C vector as the result
}



#endif // FRANKA_KINEMATICS_HPP