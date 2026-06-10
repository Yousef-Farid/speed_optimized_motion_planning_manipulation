#include <iostream>
#include "franka_model.h"

int main() {
    // Create a sample joint velocity vector dq
    Eigen::Vector7d q, dq;
    q << 0.0, -0.78, 0, -3 * 0.78, 0, 1.57, 0.78;
    dq << 0.1, -0.2, 0.3, -0.4, 0.5, -0.6, 0.7;

    Eigen::Matrix7d mass_matrix = MassMatrix(q);
    Eigen::Matrix7d coriolis_matrix = CoriolisMatrix(q, dq);
    Eigen::Vector7d gravity_vector = GravityVector(q);
    Eigen::Vector7d friction_vector = Friction(dq);

    // Print the computed friction torques
    std::cout << "Mass Matrix:\n" << mass_matrix << "\n";
    std::cout << "Coriolis Matrix:\n" << coriolis_matrix << "\n";
    std::cout << "Gravity Vector:\n" << gravity_vector << "\n";
    std::cout << "Friction Vector:\n" << friction_vector << "\n";

    return 0;
}
