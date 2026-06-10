#ifndef DATA_LOADER_HPP
#define DATA_LOADER_HPP

#include <vector>
#include <string>
#include <cmath>
#include <Eigen/Dense>

struct TrajectoryData {
    std::vector<double> s_value;
    std::vector<double> sdot_cubic;
    std::vector<std::vector<double>> q_s;
    std::vector<std::vector<double>> dq_ds_s;
    std::vector<std::vector<double>> tau_s;
};

TrajectoryData loadTrajectoryData(const std::vector<std::string>& files);
std::vector<std::vector<double>> computeTrajectory(
    const std::vector<double>& q0,
    const std::vector<double>& q1,
    const std::vector<double>& v0,
    const std::vector<double>& v1,
    double s_in);

bool isFileEmpty(const std::string &filename);
Eigen::Matrix<double,7, 1> obtainMean(const std::vector<Eigen::Matrix<double,7, 1>>& buffer_);
inline std::vector<Eigen::Matrix<double, 7, 1>> movingAverageFilter(
    const std::vector<Eigen::Matrix<double, 7, 1>>& input,
    int window_size);

#endif