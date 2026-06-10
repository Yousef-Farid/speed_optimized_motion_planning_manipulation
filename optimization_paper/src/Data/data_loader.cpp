#include "data_loader.hpp"
#include <fstream>
#include <sstream>
#include <iostream>
#include <fstream>
#include <sys/stat.h> // for checking file existence and siz


TrajectoryData loadTrajectoryData(const std::vector<std::string>& files) {
    TrajectoryData data;

    for (const auto& file : files) {
        std::ifstream in(file);
        if (!in.is_open()) {
            std::cerr << "Failed to open file: " << file << "\n";
            continue;
        }

        std::string line;
        while (std::getline(in, line)) {
            if (line.empty()) continue;

            std::stringstream ss(line);
            std::string token;
            std::vector<double> row;
            while (std::getline(ss, token, ',')) {
                try {
                    row.push_back(std::stod(token));
                } catch (...) {
                    row.clear();
                    break;
                }
            }

            // Expecting 1 + 1 + 7 + 7 + 7 = 23 columns
            if (row.size() != 23) continue;

            data.s_value.push_back(row[0]);
            data.sdot_cubic.push_back(row[1]);

            std::vector<double> q(row.begin() + 2, row.begin() + 9);
            std::vector<double> dq(row.begin() + 9, row.begin() + 16);
            std::vector<double> tau(row.begin() + 16, row.begin() + 23);

            data.q_s.push_back(q);
            data.dq_ds_s.push_back(dq);
            data.tau_s.push_back(tau);
        }
    }

    return data;
}

struct CubicPolynomial {
    double a, b, c, d;
};

// Function to compute coefficients for the cubic polynomial
CubicPolynomial computeCoefficients(double v0, double v1, double delta_q) {
    CubicPolynomial coeffs;
    coeffs.d = 0.0;
    double c = v0 / delta_q;
    double a = (v1 + v0) / delta_q - 2.0;
    double b = 1.0 - a - c;

    coeffs.a = a;
    coeffs.b = b;
    coeffs.c = c;

    return coeffs;
}

inline std::vector<Eigen::Matrix<double, 7, 1>> movingAverageFilter(
    const std::vector<Eigen::Matrix<double, 7, 1>>& input,
    int window_size)
{
    std::vector<Eigen::Matrix<double, 7, 1>> output;
    int N = input.size();
    output.reserve(N);

    for (int i = 0; i < N; ++i) {
        Eigen::Matrix<double, 7, 1> avg = Eigen::Matrix<double, 7, 1>::Zero();
        int count = 0;
        for (int j = std::max(0, i - window_size / 2); j <= std::min(N - 1, i + window_size / 2); ++j) {
            avg += input[j];
            count++;
        }
        avg /= count;
        output.push_back(avg);
    }

    return output;
}


bool isFileEmpty(const std::string &filename) {
    struct stat file_stat;
    if (stat(filename.c_str(), &file_stat) != 0) {
        return true; // file doesn't exist
    }
    return file_stat.st_size == 0;
}

Eigen::Matrix<double,7, 1> obtainMean(const std::vector<Eigen::Matrix<double,7, 1>>& buffer_) 
{
        Eigen::Matrix<double,7, 1> mean = Eigen::Matrix<double,7, 1>::Zero();
        for (const auto& vector : buffer_) {
            mean += vector;
        }
        mean /= buffer_.size();
        return mean;
}
// Function to compute trajectory for multiple joints
std::vector<std::vector<double>> computeTrajectory(
    const std::vector<double>& q0,
    const std::vector<double>& q1,
    const std::vector<double>& v0,
    const std::vector<double>& v1,
    double s_in) {

    size_t n = q0.size();
    if (q1.size() != n || v0.size() != n || v1.size() != n) {
        throw std::invalid_argument("All input vectors must have the same size.");
    }

    // Initialize vectors for output
    std::vector<double> q_s(n), dq_ds(n), d2q_ds2(n), d3q_ds3(n);

    for (size_t i = 0; i < n; ++i) {
        double delta_q = q1[i] - q0[i];

        if (delta_q == 0.0) {
            // If q1[i] equals q0[i], set derivatives to zero
            q_s[i] = q0[i];
            dq_ds[i] = 0.0;
            d2q_ds2[i] = 0.0;
            d3q_ds3[i] = 0.0;
        }
        else {
            CubicPolynomial coeffs = computeCoefficients(v0[i], v1[i], delta_q);

            // Compute normalized polynomial and derivatives at s_in
            double s = s_in;
            double s2 = s * s;
            double s3 = s2 * s;

            double q_N = coeffs.a * s3 + coeffs.b * s2 + coeffs.c * s + coeffs.d;
            double dq_N_ds = 3 * coeffs.a * s2 + 2 * coeffs.b * s + coeffs.c;
            double d2q_N_ds2 = 6 * coeffs.a * s + 2 * coeffs.b;
            double d3q_N_ds3 = 6 * coeffs.a;

            // Scale normalized values by delta_q and shift by q0
            q_s[i] = q0[i] + delta_q * q_N;
            dq_ds[i] = delta_q * dq_N_ds;
            d2q_ds2[i] = delta_q * d2q_N_ds2;
            d3q_ds3[i] = delta_q * d3q_N_ds3;
        }
    }

    return { q_s, dq_ds, d2q_ds2, d3q_ds3 };
}
