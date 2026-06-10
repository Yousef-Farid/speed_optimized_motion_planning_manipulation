#include "data_loader.hpp"
#include "matplotlibcpp.h"
#include <vector>
#include <string>
#include <iostream>


namespace plt = matplotlibcpp;

void plotSingleColumn(const std::vector<double>& y, const std::string& title, const std::string& ylabel) {
    std::vector<double> x(y.size());
    for (size_t i = 0; i < y.size(); ++i) x[i] = i;
    plt::figure();
    plt::plot(x, y);
    plt::title(title);
    plt::xlabel("Sample Index");
    plt::ylabel(ylabel);
}

void plotJointMatrix(const std::vector<std::vector<double>>& data, const std::string& title, const std::string& ylabel) {
    std::vector<double> x(data.size());
    for (size_t i = 0; i < data.size(); ++i) x[i] = i;

    plt::figure();
    for (int j = 0; j < 7; ++j) {
        std::vector<double> joint(data.size());
        for (size_t i = 0; i < data.size(); ++i)
            joint[i] = data[i][j];
        plt::plot(x, joint, {{"label", "Joint " + std::to_string(j + 1)}});
    }
    plt::legend();
    plt::title(title);
    plt::xlabel("Sample Index");
    plt::ylabel(ylabel);
}

int main() {
    std::vector<std::string> files = {
        "data01.txt",
        "data12.txt",
        "data23.txt",
        "data34.txt",
        "data45.txt"
    };

    TrajectoryData data = loadTrajectoryData(files);
        // Compute q_ff, qdot_ff, and tau_ff
    std::vector<std::vector<double>> q_ff = data.q_s;
    std::vector<std::vector<double>> qdot_ff(data.dq_ds_s.size(), std::vector<double>(7, 0.0));
    std::vector<std::vector<double>> tau_ff = data.tau_s;

    for (size_t i = 0; i < data.dq_ds_s.size(); ++i) {
        for (int j = 0; j < 7; ++j) {
            qdot_ff[i][j] = data.dq_ds_s[i][j] * data.sdot_cubic[i];
        }
    }

    // Print q_ff
    std::cout << "\n=== q_ff ===\n";
    for (const auto& row : q_ff) {
        for (double val : row) std::cout << val << " ";
        std::cout << "\n";
    }

    // Print qdot_ff
    std::cout << "\n=== qdot_ff ===\n";
    for (const auto& row : qdot_ff) {
        for (double val : row) std::cout << val << " ";
        std::cout << "\n";
    }

    // Print tau_ff
    std::cout << "\n=== tau_ff ===\n";
    for (const auto& row : tau_ff) {
        for (double val : row) std::cout << val << " ";
        std::cout << "\n";
    }



    if (data.q_s.empty()) {
        std::cerr << "No data loaded!\n";
        return 1;
    }

    plotSingleColumn(data.s_value, "s_value vs Time Index", "s");
    plotSingleColumn(data.sdot_cubic, "sdot_cubic vs Time Index", "s_dot");

    plotJointMatrix(data.q_s, "q_s (Joint Positions)", "Position (rad)");
    plotJointMatrix(data.dq_ds_s, "dq_ds_s (Joint Velocities wrt s)", "dq/ds");
    plotJointMatrix(data.tau_s, "tau(s) (Joint Torques)", "Torque (Nm)");

    plt::show();  // Show all figures at once

    return 0;
}
