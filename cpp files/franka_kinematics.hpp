#ifndef FRANKA_KINEMATICS_HPP
#define FRANKA_KINEMATICS_HPP

#include "Eigen/Dense"
#include <vector>
#include <cmath>
#include "franka_ik_He.hpp" 


// Define the DHParameters structure
struct DHParameters {
    double a;       // Link length
    double alpha;   // Link twist
    double d;       // Link offset
    double theta;   // Joint angle (variable)
};

// Trajectory segment structure to hold position and orientation waypoints
struct TrajectorySegment {
    std::vector<double> start_position;     // x, y, z
    std::vector<double> start_orientation;  // roll, pitch, yaw
    std::vector<double> end_position;       // x, y, z
    std::vector<double> end_orientation;    // roll, pitch, yaw
    double start_time;
    double end_time;
};

struct EulerAngles {
    double roll;   // rotation around x-axis
    double pitch;  // rotation around y-axis
    double yaw;    // rotation around z-axis
};

// Define the DH parameters for the Franka Panda robot as a constant
const std::vector<DHParameters> PANDA_DH_PARAMS = 
{
    {0.0,      0.0,        0.333, 0},   // Joint 1
    {0.0,     -M_PI / 2,   0.0,   0},   // Joint 2
    {0.0,      M_PI / 2,   0.316, 0},   // Joint 3
    {0.0825,   M_PI / 2,   0.0,   0},   // Joint 4
    {-0.0825, -M_PI / 2,   0.384, 0},   // Joint 5
    {0.0,      M_PI / 2,   0.0,   0},   // Joint 6
    {0.088,    M_PI / 2,   0.0,   0}    // Joint 7
};

Eigen::Matrix4d dhTransformation(double a, double alpha, double d, double theta) 
{
    Eigen::Matrix4d T;
    T << cos(theta),            -sin(theta),              0,           a,
         sin(theta) * cos(alpha), cos(theta) * cos(alpha), -sin(alpha), -d * sin(alpha),
         sin(theta) * sin(alpha), cos(theta) * sin(alpha),  cos(alpha),  d * cos(alpha),
         0,                      0,                       0,           1;
    return T;
}

Eigen::Matrix4d forwardKinematics(const std::vector<DHParameters>& dh_params, const Eigen::VectorXd& joint_angles) 
{
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    for (size_t i = 0; i < dh_params.size(); ++i) {
        Eigen::Matrix4d T_i = dhTransformation(dh_params[i].a, dh_params[i].alpha, dh_params[i].d, joint_angles(i));
        T = T * T_i;
    }
    return T;
}

std::array<double, 16> from_xyzrpy2transformation_matrix(std::array<double, 6> xyzrpy) 
{
    std::array<double, 16> result;
    double x = xyzrpy[0];
    double y = xyzrpy[1];
    double z = xyzrpy[2];
    double roll = xyzrpy[3];
    double pitch = xyzrpy[4];
    double yaw = xyzrpy[5];

    // Convert roll, pitch, and yaw to radians
    //roll = roll * M_PI / 180.0;
    //pitch = pitch * M_PI / 180.0;
    //yaw = yaw * M_PI / 180.0;

    // Calculate transformation matrix elements
    double cosRoll = cos(roll);
    double sinRoll = sin(roll);
    double cosPitch = cos(pitch);
    double sinPitch = sin(pitch);
    double cosYaw = cos(yaw);
    double sinYaw = sin(yaw);

    result[0] = cosYaw * cosPitch;
    result[4] = sinYaw * cosPitch;
    result[8] = -sinPitch;
    result[12] = x;

    result[1] = cosYaw * sinPitch * sinRoll - sinYaw * cosRoll;
    result[5] = sinYaw * sinPitch * sinRoll + cosYaw * cosRoll;
    result[9] = cosPitch * sinRoll;
    result[13] = y;

    result[2] = cosYaw * sinPitch * cosRoll + sinYaw * sinRoll;
    result[6] = sinYaw * sinPitch * cosRoll - cosYaw * sinRoll;
    result[10] = cosPitch * cosRoll;
    result[14] = z;

    result[3] = 0.0;
    result[7] = 0.0;
    result[11] = 0.0;
    result[15] = 1.0;

    return result;
}

std::array<double, 7> compute_inverse_kinematics(std::array<double, 6> xyzrpy, double q7, std::array<double, 7> q_actual) 
//std::array<double, 7> compute_inverse_kinematics(std::array<double, 16> O_T_EE_array, double q7, std::array<double, 7> q_actual) 
{
    // Compute inverse kinematics available solutions
    std::array<std::array<double, 7>, 4> available_solutions = franka_IK_EE(from_xyzrpy2transformation_matrix(xyzrpy), q7, q_actual);
    //std::array<std::array<double, 7>, 4> available_solutions = franka_IK_EE(O_T_EE_array, q7, q_actual);

    // Discard any solution with nan values
    std::array<std::array<double, 7>, 4> filtered_solutions;
    int index = 0;
    for (int i = 0; i < 4; i++) {
        bool has_nan = false;
        for (int j = 0; j < 7; j++) {
            if (isnan(available_solutions[i][j])) {
                has_nan = true;
                break;
            }
        }
        if (!has_nan) {
            filtered_solutions[index] = available_solutions[i];
            index++;
        }
    }

    // If no solutions, return current joint angles
    if (index == 0) {
        // cout << "NO SOLUTIONS FOUND" << endl;
        return q_actual;
    }

    // Select solution with smallest joint angle difference from q_actual
    double min_diff = 1000.0;
    int min_index = 0;
    for (int i = 0; i < index; i++) {
        double diff = 0.0;
        for (int j = 0; j < 7; j++) {
            diff += abs(filtered_solutions[i][j] - q_actual[j]);
        }
        if (diff < min_diff) {
            min_diff = diff;
            min_index = i;
        }
    }

    // Return solution with smallest joint angle difference from q_actual
    return filtered_solutions[min_index];
}

//Trajectory planner
//(std::double x1, std::double v1, std::double x0, std::double v0, std::double T1, std::double T0, std::double t)
  std::tuple<double, double> trajectory_planner(double x1, double v1, double x0, double v0, double T1, double T0, double t)
{
        // Calculate the time difference
        double delta_T = T1 - T0;

        // Compute coefficients a, b, c, and d
        double a = (2 * (x0 - x1) + (v1 + v0) * delta_T) / pow(delta_T, 3);
        double b = (3 * (x1 - x0) - (2 * v0 + v1) * delta_T) / pow(delta_T, 2);
        double c = v0;
        double d = x0;

        // Shifted time for calculations
        double t_shifted = t - T0;

        // Calculate position (P), velocity (Pd), and acceleration (Pdd)
        double P = a * pow(t_shifted, 3) + b * pow(t_shifted, 2) + c * t_shifted + d;
        double Pd = 3 * a * pow(t_shifted, 2) + 2 * b * t_shifted + c;

        return {P, Pd};
}


// Generate trajectories for a segment
std::tuple<double, double, double, double, double, double> generate_trajectory(std::array<double, 13> sp, std::array<double, 13> ep, double time_) 
{
    // Calculate position trajectories (x, y, z)
    double x, vx, y, vy, z, vz;
    std::tie(x, vx) = trajectory_planner(ep[0], ep[1], sp[0], sp[1], ep[12], sp[12], time_);
    std::tie(y, vy) = trajectory_planner(ep[2], ep[3], sp[2], sp[3], ep[12], sp[12], time_);
    std::tie(z, vz) = trajectory_planner(ep[4], ep[5], sp[4], sp[5], ep[12], sp[12], time_);

    // Calculate orientation trajectories (roll, pitch, yaw)
    double roll, v_roll, pitch, v_pitch, yaw, v_yaw;
    std::tie(roll, v_roll)   =   trajectory_planner(ep[6],  ep[7],  sp[6],  sp[7],  ep[12], sp[12], time_);
    std::tie(pitch, v_pitch) =   trajectory_planner(ep[8],  ep[9],  sp[8],  sp[9],  ep[12], sp[12], time_);
    std::tie(yaw, v_yaw)     =   trajectory_planner(ep[10], ep[11], sp[10], sp[11], ep[12], sp[12], time_);

    return {x, y, z, roll, pitch, yaw};
}


EulerAngles rotationMatrixToEulerAngles(const std::array<std::array<double, 3>, 3>& R) 
{
    EulerAngles angles;

    // Check for gimbal lock
    if (R[2][0] < 1) {
        if (R[2][0] > -1) {
            angles.pitch = std::asin(-R[2][0]);
            angles.yaw = std::atan2(R[1][0], R[0][0]);
            angles.roll = std::atan2(R[2][1], R[2][2]);
        } else { // R[2][0] == -1
            // Gimbal lock, infinite solutions for roll + yaw
            angles.pitch = M_PI / 2;
            angles.yaw = -std::atan2(-R[1][2], R[1][1]);
            angles.roll = 0;
        }
    } else { // R[2][0] == 1
        // Gimbal lock, infinite solutions for roll - yaw
        angles.pitch = -M_PI / 2;
        angles.yaw = std::atan2(-R[1][2], R[1][1]);
        angles.roll = 0;
    }

    return angles;
}

// Function to compute trajectory positions at each time step
std::tuple<double, double, double> linear_projectile_motion_45d(double r_x, double r_y, double r_z, double p_x, double p_y, double p_z, double time_, double t_r) 
{
    double g = 9.81; // Acceleration due to gravity (m/s^2)
    double d_xy = sqrt(pow(p_x - r_x, 2) + pow(p_y - r_y, 2));
    double velocity_magnitude = sqrt((g * d_xy * d_xy) / (d_xy + (r_z - p_z)));
    double v_0 = .5;
    double v_xy = v_0*std::cos(M_PI/4);//velocity_magnitude / sqrt(2); // Since launch angle is 45 degrees
    double v_z = v_xy; // Vertical component at launch
    
    double t = time_ - t_r;
    double x_b = r_x + v_xy * t;
    double y_b = 0;//r_y + v_xy * t;
    double z_b = r_z + v_z * t - (0.5 * g * t * t);

    return {x_b, y_b, z_b};
}

#endif // FRANKA_KINEMATICS_HPP