#include <pluginlib/class_list_macros.h>
#include <computed_torque.h> //library of the computed torque
#include <std_msgs/Float64.h>
#include <ros/duration.h>
#include <chrono>
#include <thread>
#include <fstream>
#include <sys/stat.h>
#include <vector>
#include <sstream>
#include <sys/stat.h>
#include <cmath>
#include <array>
#include <string>
#include <iostream>
#include <ros/ros.h>
#include <ros/time.h>
#include "Data/data_loader.hpp"


namespace optimization_paper
{

    bool ComputedTorque::init(hardware_interface::RobotHW *robot_hw, ros::NodeHandle &node_handle)
    {
        this->cvc_nh = node_handle;

        std::string arm_id; // checking up the arm id of the robot
        if (!node_handle.getParam("arm_id", arm_id))
        {
            ROS_ERROR("Computed Torque: Could not get parameter arm_id!");
            return false;
        }

        /* Inizializing the Kp and Kv gains */ 

        double kp1, kp2, kp3, kv1, kv2, kv3;

        if (!node_handle.getParam("kp1", kp1) || !node_handle.getParam("kp2", kp2) || !node_handle.getParam("kp3", kp3) || !node_handle.getParam("kv1", kv1) || !node_handle.getParam("kv2", kv2) || !node_handle.getParam("kv3", kv3))
        {
            ROS_ERROR("Computed Torque: Could not get parameter kpi or kv!");
            return false;
        }

        Kp = Eigen::MatrixXd::Identity(7, 7);
        Kp(0, 0) = kp1;
        Kp(1, 1) = kp1;
        Kp(2, 2) = kp1;
        Kp(3, 3) = kp1;
        Kp(4, 4) = kp2;
        Kp(5, 5) = kp2;
        Kp(6, 6) = kp3;

        Kv = Eigen::MatrixXd::Identity(7, 7);
        Kv(0, 0) = kv1;
        Kv(1, 1) = kv1;
        Kv(2, 2) = kv1;
        Kv(3, 3) = kv1;
        Kv(4, 4) = kv2;
        Kv(5, 5) = kv2;
        Kv(6, 6) = kv3;

        /* Assigning the time */

        if (!node_handle.getParam("dt", dt))
        {
            ROS_ERROR("Computed Torque: Could not get parameter dt!");
            return false;
        }

        std::vector<std::string> joint_names;
        if (!node_handle.getParam("joint_names", joint_names) || joint_names.size() != 7)
        {
            ROS_ERROR("Computed Torque: Error in parsing joints name!");
            return false;
        }

        franka_hw::FrankaModelInterface *model_interface = robot_hw->get<franka_hw::FrankaModelInterface>();
        if (model_interface == nullptr)
        {
            ROS_ERROR_STREAM("Computed Torque: Error getting model interface from hardware!");
            return false;
        }

        try
        {
            model_handle_.reset(new franka_hw::FrankaModelHandle(model_interface->getHandle(arm_id + "_model")));
        }
        catch (hardware_interface::HardwareInterfaceException &ex)
        {
            ROS_ERROR_STREAM("Computed Torque: Exception getting model handle from interface: " << ex.what());
            return false;
        }

        franka_hw::FrankaStateInterface *state_interface = robot_hw->get<franka_hw::FrankaStateInterface>();
        if (state_interface == nullptr)
        {
            ROS_ERROR_STREAM("Computed Torque: Error getting state interface from hardware");
            return false;
        }

        try
        {
            state_handle_.reset(new franka_hw::FrankaStateHandle(state_interface->getHandle(arm_id + "_robot")));
        }
        catch (hardware_interface::HardwareInterfaceException &ex)
        {
            ROS_ERROR_STREAM("Computed Torque: Exception getting state handle from interface: " << ex.what());
            return false;
        }

        hardware_interface::EffortJointInterface *effort_joint_interface = robot_hw->get<hardware_interface::EffortJointInterface>();
        if (effort_joint_interface == nullptr)
        {
            ROS_ERROR_STREAM("Computed Torque: Error getting effort joint interface from hardware!");
            return false;
        }

        for (size_t i = 0; i < 7; ++i)
        {
            try
            {
                joint_handles_.push_back(effort_joint_interface->getHandle(joint_names[i]));
            }
            catch (const hardware_interface::HardwareInterfaceException &ex)
            {
                ROS_ERROR_STREAM("Computed Torque: Exception getting joint handles: " << ex.what());
                return false;
            }
        }

        /* Initialize joint (torque,velocity) limits */
        tau_limit << 87, 87, 87, 87, 12, 12, 12;
        q_dot_limit << 2.175, 2.175, 2.175, 2.175, 2.61, 2.61, 2.61;

        /*Start command subscriber */
        this->sub_command_ = node_handle.subscribe<sensor_msgs::JointState>("command", 1, &ComputedTorque::setCommandCB, this); // it verify with the callback that the command has been received
        this->pub_err_ = node_handle.advertise<sensor_msgs::JointState>("tracking_error", 1);
        synergy_command_pub_ = nh.advertise<std_msgs::Float64>("/right_hand_v1_2_research/synergy_command", 10);

        return true;
    }

void ComputedTorque::starting(const ros::Time &time)
{
    // Get current robot state
    franka::RobotState robot_state = state_handle_->getRobotState();
    std::array<double, 49> mass_array = model_handle_->getMass();
    std::array<double, 7> coriolis_array = model_handle_->getCoriolis();

    // Map data to Eigen types
    q_curr = Eigen::Map<Eigen::Matrix<double, 7, 1>>(robot_state.q.data());
    dot_q_curr = Eigen::Map<Eigen::Matrix<double, 7, 1>>(robot_state.dq.data());
    M = Eigen::Map<Eigen::Matrix<double, 7, 7>>(mass_array.data());
    C = Eigen::Map<Eigen::Matrix<double, 7, 1>>(coriolis_array.data());

    // Initial desired values
    command_q_d << -M_PI_2, -M_PI_4, 0, -3 * M_PI_4, 0, M_PI_2, M_PI_4;
    command_q_d_old = q_curr;
    command_dot_q_d = dot_q_curr;
    command_dot_q_d_old = dot_q_curr;
    command_dot_dot_q_d.setZero();
    tau_ff_opt.setZero();

    meas_dot_q.setZero();
    meas_dot_q_old.setZero();
    meas_dot_dot_q.setZero();

    buffer_dq.push_back(dot_q_curr);

    Fric_with_acc.setZero(); 
    Fric_without_acc.setZero();

    // Gain initialization
    Kp_apix = Kp;
    Kv_apix = Kv;

    last_hand_command_time = ros::Time::now();
    last_hand_command_time_o = ros::Time::now();
    step = 0;
    counter = 1;
    tau_cmd_place.setZero();

    // Load data files
    std::vector<std::string> files = {
        "/home/darco/softhan_moveit_ws/src/optimization_paper/src/Data/throwing.txt",
    };

    TrajectoryData data = loadTrajectoryData(files);

    // Convert std::vector<std::vector<double>> to std::vector<Eigen::Matrix<double, 7, 1>>
    q_ff.clear();
    for (const auto& vec : data.q_s) {
        Eigen::Matrix<double, 7, 1> q;
        for (int i = 0; i < 7; ++i) q(i) = vec[i];
        q_ff.push_back(q);
    }

    tau_ff.clear();
    for (const auto& vec : data.tau_s) {
        Eigen::Matrix<double, 7, 1> tau;
        for (int i = 0; i < 7; ++i) tau(i) = vec[i];
        tau_ff.push_back(tau);
    }

    qdot_ff.clear();
    for (size_t i = 0; i < data.dq_ds_s.size(); ++i) {
        Eigen::Matrix<double, 7, 1> qdot;
        for (int j = 0; j < 7; ++j) qdot(j) = data.dq_ds_s[i][j];//  * sqrt(data.sdot_cubic[i])
        qdot_ff.push_back(qdot);
    }

    double dt = 0.001;  // <-- set your real sampling time
    qddot_ff.clear();
    // ---- First point (forward difference) ----
    {
        Eigen::Matrix<double, 7, 1> qddot;
        qddot = (q_ff[2] - 2 * q_ff[1] + q_ff[0]) / (dt * dt);
        qddot_ff.push_back(qddot);
    }

    // ---- Middle points (centered difference) ----
    for (size_t i = 1; i < q_ff.size() - 1; ++i) {
        Eigen::Matrix<double, 7, 1> qddot;
        qddot = (q_ff[i + 1] - 2 * q_ff[i] + q_ff[i - 1]) / (dt * dt);
        qddot_ff.push_back(qddot);
    }

    // ---- Last point (backward difference) ----
    {
        Eigen::Matrix<double, 7, 1> qddot;
        size_t N = q_ff.size();
        qddot = (q_ff[N - 1] - 2 * q_ff[N - 2] + q_ff[N - 3]) / (dt * dt);
        qddot_ff.push_back(qddot);
    }

    std::cout << "Size of q_ff: " << q_ff.size() << std::endl;

    ROS_INFO("Trajectory data successfully loaded with %lu waypoints.", q_ff.size());
}



    void ComputedTorque::update(const ros::Time &time, const ros::Duration &period)
    {
    // ROS_INFO_STREAM("Period: " << period.toSec() << " seconds");
        double time_ = ros::Time::now().toSec();
        Eigen::Matrix<double, 7, 1> q_d;
        Eigen::Matrix<double, 7, 1> dotq_d;
        Eigen::Matrix<double, 7, 1> dotdotq_d = Eigen::Matrix<double, 7, 1>::Zero();

        Eigen::Matrix<double, 7, 1> q0;
        Eigen::Matrix<double, 7, 1> q1;
        Eigen::Matrix<double, 7, 1> q2;
        Eigen::Matrix<double, 7, 1> q3;
        Eigen::Matrix<double, 7, 1> q4;
        Eigen::Matrix<double, 7, 1> q5;

        q0 << 0, -0.785, 0.0, -2.356, 0.0, 1.571, 0.785;
        q1 << 0.606537, -0.784553, -1.87792, -1.27768, -2.30966, 2.95637, -1.5708;
        q2 << 0.560377, -1.12562, -1.63722, -1.43257, -2.69182, 2.73448, -1.5708;
        q3 << 0.560377, -1.12562, -1.63722, -1.43257, -2.69182, 2.73448, -0.0872665;
        q4 << 1.13014, 0.0881114, -1.87792, -1.27768, -2.30966, 2.95637, -0.610865;

        double t1_, t2_, t3_, t4_, t5_, t6_;
        t1_ = 2;
        t2_ = t1_ + 2.02;
        t3_ = t2_ + 2.02;
        t4_ = t3_ + 3;
        t5_ = t4_ + 2.02;
        t6_ = t5_ + 0.707;
        //franka::RobotState robot_state = state_handle_->getRobotState();
        //q_curr = Eigen::Map<Eigen::Matrix<double, 7, 1>>(robot_state.q.data());

        // First phase: [0, t1_)
        if (time_ < t1_)
        {
            tau_ff_opt.setZero();
            command_q_d = q0;
            computeTorqueControl(command_q_d, command_dot_q_d, command_dot_dot_q_d);
        }

        // Second phase: [t1_, t2_)      
        else if (time_ >= t1_ && time_ <= t2_)
        {
            command_q_d << 0, -0.785, 0.0, -2.356, 0.0, 1.571, 0.785;
            command_init << 0.606537, -0.784553, -1.87792, -1.27768, -2.30966, 2.95637, -1.5708;

            // Generate trajectory at current time
            auto [q_d, dotq_d, dotdotq_d] = generate_trajectory(command_q_d, command_init, t1_, t2_, time_);

            command_q_d = q_d;
            command_dot_q_d = dotq_d;
            command_dot_dot_q_d = dotdotq_d;
            computeTorqueControl(command_q_d, command_dot_q_d, command_dot_dot_q_d);
        }
  
        // Second phase: [t2_, t3_)      
        else if (time_ >= t2_ && time_ <= t3_)
        {
            command_q_d << 0.606537, -0.784553, -1.87792, -1.27768, -2.30966, 2.95637, -1.5708;
            command_init << 0.560377, -1.12562, -1.63722, -1.43257, -2.69182, 2.73448, -1.5708;

            // Generate trajectory at current time
            auto [q_d, dotq_d, dotdotq_d] = generate_trajectory(command_q_d, command_init, t2_, t3_, time_);

            command_q_d = q_d;
            command_dot_q_d = dotq_d;
            command_dot_dot_q_d = dotdotq_d;
            computeTorqueControl(command_q_d, command_dot_q_d, command_dot_dot_q_d);
        }

        // Third phase: [t3_, t4_)
        else if (time_ >= t3_ && time_ < t4_)
        {
            tau_ff_opt.setZero();
            command_q_d = q2;
            computeTorqueControl(command_q_d, command_dot_q_d, command_dot_dot_q_d);

            // close hand slowly
            ros::Time current_time = ros::Time::now();
            if ((current_time - last_hand_command_time).toSec() >= 0.025)
            { // 50ms interval
                static int hand_step = 1;
                int steps = 50;
                float stepssize = 0.02;

                if (hand_step <= steps - 4)
                {
                    double value = hand_step * stepssize;
                    hand_command.data = value;
                    synergy_command_pub_.publish(hand_command);
                    hand_step++;
                    last_hand_command_time = current_time; // Reset timer
                }
            }
        }

        // Second phase: [t4_, t5_)      
        else if (time_ >= t4_ && time_ <= t5_)
        {
            command_q_d << 0.560377, -1.12562, -1.63722, -1.43257, -2.69182, 2.73448, -1.5708;
            command_init << 0.560377, -1.12562, -1.63722, -1.43257, -2.69182, 2.73448, -0.0872665;

            // Generate trajectory at current time
            auto [q_d, dotq_d, dotdotq_d] = generate_trajectory(command_q_d, command_init, t4_, t5_, time_);

            command_q_d = q_d;
            command_dot_q_d = dotq_d;
            command_dot_dot_q_d = dotdotq_d;
            computeTorqueControl(command_q_d, command_dot_q_d, command_dot_dot_q_d);
        }

        // Second phase: [t5_, t6_)      
        else if (time_ >= t5_ && time_ <= t6_)
        {
            int sample_numbers = 707;    
            double dt = (t6_ - t5_) / sample_numbers;
            tau_ff_opt.setZero();

            for (int j = 0; j < 7; ++j) {
                q_d(j) = q_ff[step][j];
                dotq_d(j) = qdot_ff[step][j];
                dotdotq_d(j)  = (qdot_ff[step+1][j] - qdot_ff[step][j])/dt;
            }
            computeTorqueControl(q_d, dotq_d, dotdotq_d);

            

            last_hand_command_time = ros::Time::now();
            if (time_ >= t6_-0.35)
            {   
                static int hand_step_o = 0;
                const int steps_o = 11; // 9 steps to gradually open hand
                const float step_size_o = 0.1;
                // open hand slowly
                if (counter % 35 == 0)
                {
                    if (hand_step_o <= steps_o)
                    {
                        double value = 1.0 - (hand_step_o * step_size_o); // Decreasing from 1.0 to 0.1
                        hand_command.data = value;
                        synergy_command_pub_.publish(hand_command);

                        hand_step_o++;
                    }
                }
            }

            
            step += 1;
            //std::cout << "Time: " << time_ <<  std::endl;
            //std::cout << "step: " << step <<  std::endl;
            
        }
        else if (time_ >= t6_)
        {
            //command_q_d = q5;
            command_q_d << q_ff[704][0], q_ff[704][1], q_ff[704][2], q_ff[704][3], q_ff[704][4], q_ff[704][5], q_ff[704][6];
            computeTorqueControl(command_q_d, command_dot_q_d, command_dot_dot_q_d); 
        }

        counter++;


    }

    void ComputedTorque::stopping(const ros::Time &)
    {
        // TO DO
    }

    void ComputedTorque::computeTorqueControl(const Eigen::Matrix<double, 7, 1> &command_q_d,
                                              const Eigen::Matrix<double, 7, 1> &command_dot_q_d,
                                              const Eigen::Matrix<double, 7, 1> &command_dot_dot_q_d)
    {
        // Make a non-const copy of command_dot_q_d
        Eigen::Matrix<double, 7, 1> command_dot_q_d_copy = command_dot_q_d;

        franka::RobotState robot_state = state_handle_->getRobotState();

        std::array<double, 49> mass_array = model_handle_->getMass();
        std::array<double, 7> coriolis_array = model_handle_->getCoriolis();
        std::array<double, 7> gravity_array = model_handle_->getGravity();

        M = Eigen::Map<Eigen::Matrix<double, 7, 7>>(mass_array.data());
        C = Eigen::Map<Eigen::Matrix<double, 7, 1>>(coriolis_array.data());
        G = Eigen::Map<Eigen::Matrix<double, 7, 1>>(gravity_array.data());

        q_curr = Eigen::Map<Eigen::Matrix<double, 7, 1>>(robot_state.q.data());
        dot_q_curr = Eigen::Map<Eigen::Matrix<double, 7, 1>>(robot_state.dq.data());
        tau_J_d = Eigen::Map<Eigen::Matrix<double, 7, 1>>(robot_state.tau_J_d.data());

        // Saturate desired velocity
        for (int i = 0; i < 7; ++i)
        {
            double ith_des_vel = std::abs(command_dot_q_d_copy(i) / q_dot_limit(i));
            if (ith_des_vel > 1.0)
            {
                command_dot_q_d_copy(i) /= ith_des_vel;
            }
        }
        buffer_dq.push_back(dot_q_curr);

        meas_dot_q = obtainMean(buffer_dq);
        meas_dot_dot_q = (meas_dot_q- meas_dot_q_old)/0.001;
        meas_dot_q_old = meas_dot_q;

        // Compute control errors
        error = command_q_d - q_curr;
        dot_error = command_dot_q_d - dot_q_curr;
        // std::cout << "q_curr: " << q_curr.transpose() << std::endl;
        // Publish tracking errors
        sensor_msgs::JointState error_msg;
        error_msg.header.stamp = ros::Time::now();
        error_msg.position.assign(error.data(), error.data() + error.size());
        error_msg.velocity.assign(dot_error.data(), dot_error.data() + dot_error.size());
        this->pub_err_.publish(error_msg);

        // PD Control gains
        Kp_apix = Kp;
        Kv_apix = Kv;

        // Computed torque control calculation
        tau_cmd = M * command_dot_dot_q_d + C + Kp_apix * error + Kv_apix * dot_error;
        // PD control calculation
        // tau_cmd = Kp_apix * error + Kv_apix * dot_error;
        // Torque saturation
        tau_cmd = saturateTorqueRate(tau_cmd, tau_J_d);
        // saveTorqueData(tau_cmd);

        for (int i = 0; i < 7; i++)
        {
            joint_handles_[i].setCommand(tau_cmd[i]);
        }

    }
    std::tuple<double, double, double> ComputedTorque::trajectory_planner(double x1, double v1, double x0, double v0, double T0, double T1, double t)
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
        double Pdd = 6 * a * t_shifted + 2 * b;

        return {P, Pd, Pdd};
    }

    std::tuple<Eigen::Matrix<double,7,1>, Eigen::Matrix<double,7,1>, Eigen::Matrix<double,7,1>>
    ComputedTorque::generate_trajectory(const Eigen::Matrix<double,7,1> &sp, const Eigen::Matrix<double,7,1> &ep, double T0, double T1, double time_)
    {
        // Initialize variables for position, velocity, and acceleration for each joint
        double x0, vx0, wx0, x1, vx1, wx1, x2, vx2, wx2, x3, vx3, wx3, x4, vx4, wx4, x5, vx5, wx5, x6, vx6, wx6;

        // Compute the trajectory for each joint
        std::tie(x0, vx0, wx0) = trajectory_planner(sp[0], 0, ep[0], 0, T1, T0, time_);
        std::tie(x1, vx1, wx1) = trajectory_planner(sp[1], 0, ep[1], 0, T1, T0, time_);
        std::tie(x2, vx2, wx2) = trajectory_planner(sp[2], 0, ep[2], 0, T1, T0, time_);
        std::tie(x3, vx3, wx3) = trajectory_planner(sp[3], 0, ep[3], 0, T1, T0, time_);
        std::tie(x4, vx4, wx4) = trajectory_planner(sp[4], 0, ep[4], 0, T1, T0, time_);
        std::tie(x5, vx5, wx5) = trajectory_planner(sp[5], 0, ep[5], 0, T1, T0, time_);
        std::tie(x6, vx6, wx6) = trajectory_planner(sp[6], 0, ep[6], 0, T1, T0, time_);

        // Store joint positions, velocities, and accelerations in Eigen matrices
        command_q_d << x0, x1, x2, x3, x4, x5, x6;
        command_dot_q_d << vx0, vx1, vx2, vx3, vx4, vx5, vx6;
        command_dot_dot_q_d << wx0, wx1, wx2, wx3, wx4, wx5, wx6;

        return {command_q_d, command_dot_q_d, command_dot_dot_q_d};
    }

    /* Check for the effort commanded */
    Eigen::Matrix<double, 7, 1> ComputedTorque::saturateTorqueRate(
        const Eigen::Matrix<double, 7, 1> &tau_d_calculated,
        const Eigen::Matrix<double, 7, 1> &tau_J_d)
    {
        Eigen::Matrix<double, 7, 1> tau_d_saturated{};
        for (size_t i = 0; i < 7; i++)
        {
            double difference = tau_d_calculated[i] - tau_J_d[i];
            tau_d_saturated[i] = tau_J_d[i] + std::max(std::min(difference, kDeltaTauMax), -kDeltaTauMax);
        }
        return tau_d_saturated;
    }

    void ComputedTorque::setCommandCB(const sensor_msgs::JointStateConstPtr &msg)
    {
        if ((msg->position).size() != 7 || (msg->position).empty())
        {

            ROS_FATAL("Desired position has not dimension 7 or is empty!", (msg->position).size());
        }

        if ((msg->velocity).size() != 7 || (msg->velocity).empty())
        {

            ROS_FATAL("Desired velocity has not dimension 7 or is empty!", (msg->velocity).size());
        }

        // TODO: Here we assign acceleration to effort (use trajectory_msgs::JointTrajectoryMessage)
        if ((msg->effort).size() != 7 || (msg->effort).empty())
        {

            ROS_FATAL("Desired effort (acceleration) has not dimension 7 or is empty!", (msg->effort).size());
        }

        command_q_d = Eigen::Map<const Eigen::Matrix<double, 7, 1>>((msg->position).data());
        command_dot_q_d = Eigen::Map<const Eigen::Matrix<double, 7, 1>>((msg->velocity).data());
        command_dot_dot_q_d = Eigen::Map<const Eigen::Matrix<double, 7, 1>>((msg->effort).data());
    }

}

PLUGINLIB_EXPORT_CLASS(optimization_paper::ComputedTorque, controller_interface::ControllerBase);