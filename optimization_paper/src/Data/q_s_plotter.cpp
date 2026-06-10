#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <string>
#include "matplotlibcpp.h"

namespace plt = matplotlibcpp;

int main() {
    std::vector<std::string> files = {
        "data01.txt",
        "data12.txt",
        "data23.txt",
        "data34.txt",
        "data45.txt"
    };

    std::vector<std::vector<double>> q_s; // each row = 7 joint values

    // Load and concatenate q_s from all files
for (const auto& file : files) {
    std::ifstream in(file);
    if (!in.is_open()) {
        std::cerr << "Failed to open " << file << "\n";
        continue;
    }

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;

        std::stringstream ss(line);
        std::string token;
        std::vector<double> q_row;
        int col = 0;

        while (std::getline(ss, token, ',')) {
            // Only extract columns 2 to 8 (inclusive)
            if (col >= 2 && col <= 8) {
                try {
                    q_row.push_back(std::stod(token));
                } catch (const std::invalid_argument&) {
                    std::cerr << "Non-numeric value in " << file << ": " << token << "\n";
                    q_row.clear(); // Invalidate this row
                    break;
                }
            }
            ++col;
        }

        if (q_row.size() == 7)
            q_s.push_back(q_row); // Accept only full 7-joint rows
    }
}


    if (q_s.empty()) {
        std::cerr << "No q_s data loaded!\n";
        return 1;
    }

    size_t N = q_s.size();
    std::vector<double> x(N);
    std::vector<std::vector<double>> joint_data(7, std::vector<double>(N));

    for (size_t i = 0; i < N; ++i) {
        x[i] = i;
        for (size_t j = 0; j < 7; ++j) {
            joint_data[j][i] = q_s[i][j];
        }
    }

    for (int j = 0; j < 7; ++j) {
        plt::plot(x, joint_data[j], {{"label", "Joint " + std::to_string(j + 1)}});
    }

    plt::legend();
    plt::title("Joint Trajectories (q_s)");
    plt::xlabel("Sample Index");
    plt::ylabel("Joint Value (rad)");
    plt::show();

    return 0;
}
