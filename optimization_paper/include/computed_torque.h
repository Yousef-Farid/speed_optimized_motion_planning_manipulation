#pragma once

#include <array>
#include <string>
#include <vector>
#include <math.h>
#include <Eigen/Dense>
#include <tuple>

#include <controller_interface/multi_interface_controller.h>

#include <franka_hw/franka_model_interface.h>
#include <franka_hw/franka_state_interface.h>

#include <hardware_interface/robot_hw.h>
#include <hardware_interface/joint_command_interface.h>

#include <ros/console.h>
#include <ros/node_handle.h>
#include <ros/ros.h>
#include <ros/time.h>

#include <franka/robot_state.h>

// Ros Message
#include <sensor_msgs/JointState.h>
#include <std_msgs/Float64.h>

#define DEBUG 0

namespace optimization_paper
{

    class ComputedTorque : public controller_interface::MultiInterfaceController<franka_hw::FrankaModelInterface,
                                                                                 hardware_interface::EffortJointInterface, franka_hw::FrankaStateInterface>
    {

    public:
        bool init(hardware_interface::RobotHW *robot_hw, ros::NodeHandle &node_handle);
        void starting(const ros::Time &);
        void stopping(const ros::Time &);
        void update(const ros::Time &, const ros::Duration &period);

    private:
    
        bool flag = false; // flag for check of the desired command velocity

        /* Definig the timing */

        double dt;

        Eigen::Matrix<double, 7, 1> dq_filtered_;
        double filter_params_; // Or another appropriate type for your filter parameter

        std_msgs::Float64 hand_command;

        // Joint (torque, velocity) limits vector [Nm], from datasheet https://frankaemika.github.io/docs/control_parameters.html

        Eigen::Matrix<double, 7, 1> tau_limit;
        Eigen::Matrix<double, 7, 1> q_dot_limit;

        /* Gain Matrices */

        Eigen::Matrix<double, 7, 7> Kp;
        Eigen::Matrix<double, 7, 7> Kv;

        Eigen::Matrix<double, 7, 7> Kp_apix;
        Eigen::Matrix<double, 7, 7> Kv_apix;

        /* Defining q_current, dot_q_current, and tau_cmd */

        Eigen::Matrix<double, 7, 1> q_curr;
        Eigen::Matrix<double, 7, 1> dot_q_curr;
        Eigen::Matrix<double, 7, 1> tau_cmd;
        Eigen::Matrix<double, 7, 1> tau_cmd_place;
        Eigen::Matrix<double, 7, 1> u_final;

        /* Error and dot error feedback */

        Eigen::Matrix<double, 7, 1> error;
        Eigen::Matrix<double, 7, 1> dot_error;

        /* Used for saving the last command position and command velocity, and old values to calculate the estimation */

        Eigen::Matrix<double, 7, 1> command_q_d; // desired command position
        Eigen::Matrix<double, 7, 1> command_q_d_old;
        Eigen::Matrix<double, 7, 1> command_init;

        Eigen::Matrix<double, 7, 1> command_dot_q_d; // desired command velocity
        Eigen::Matrix<double, 7, 1> command_dot_q_d_old;
        
        Eigen::Matrix<double, 7, 1> command_dot_dot_q_d; // estimated desired acceleration command
        
        Eigen::Matrix<double, 7, 1> meas_dot_q; // measured joint velocity
        Eigen::Matrix<double, 7, 1> meas_dot_q_old;
        Eigen::Matrix<double, 7, 1> meas_dot_dot_q; // estimated measured joint acceleration
        
        Eigen::Matrix<double, 7, 1> Fric_with_acc; 
        Eigen::Matrix<double, 7, 1> Fric_without_acc; 
        
        std::vector<Eigen::Matrix<double, 7, 1>> buffer_dq;

        
        
        Eigen::Matrix<double, 7, 1> tau_ff_opt;

        /* Mass Matrix and Coriolis vector */

        Eigen::Matrix<double, 7, 7> M;
        Eigen::Matrix<double, 7, 1> C;
        Eigen::Matrix<double, 7, 1> G;

        /* Check the effort limits */

        Eigen::Matrix<double, 7, 1> saturateTorqueRate(const Eigen::Matrix<double, 7, 1> &tau_d_calculated,
                                                       const Eigen::Matrix<double, 7, 1> &tau_J_d);

        void computeTorqueControl(const Eigen::Matrix<double, 7, 1> &command_q_d,
                                              const Eigen::Matrix<double, 7, 1> &command_dot_q_d,
                                              const Eigen::Matrix<double, 7, 1> &command_dot_dot_q_d);

        void saveTorqueData(const Eigen::Matrix<double, 7, 1> &tau);

        // Function to generate trajectory using cubic polynomial interpolation
        std::tuple<double, double, double> trajectory_planner(double x1, double v1, double x0, double v0, double T1, double T0, double t);

    	
    	std::tuple<Eigen::Matrix<double,7,1>, Eigen::Matrix<double,7,1>, Eigen::Matrix<double,7,1>>
        generate_trajectory(const Eigen::Matrix<double,7,1> &sp, const Eigen::Matrix<double,7,1> &ep, double T0, double T1, double time_);


        bool readTrajectoryFile(const std::string &filepath, std::vector<Eigen::VectorXd> &data_values);

        Eigen::Matrix<double, 7, 1> tau_J_d;

        static constexpr double kDeltaTauMax{1.0};

        /* ROS variables */

        ros::NodeHandle cvc_nh;
        ros::Subscriber sub_command_;
        ros::Publisher pub_err_;
        ros::Publisher synergy_command_pub_;
        ros::NodeHandle nh;
        ros::Time last_hand_command_time;
        ros::Time last_hand_command_time_o;
        double value; // Define 'value' as needed
        int steps;    // Define 'steps' as needed'

        int step;
        int counter;
        std::vector<Eigen::Matrix<double, 7, 1>> q_samples;

        double T1 = 2.0;
        double T2 = T1 + 4.04;
        double T3 = T2 + 2.0;
        double T4 = T3 + 3;
        double T5 = T4 + 3;
        double T6 = T5 + 4.515;
        

        std::vector<Eigen::Matrix<double, 7, 1>> q_ff;
        std::vector<Eigen::Matrix<double, 7, 1>> qdot_ff;
        std::vector<Eigen::Matrix<double, 7, 1>> qddot_ff;
        std::vector<Eigen::Matrix<double, 7, 1>> tau_ff;
        std::vector<Eigen::Matrix<double, 7, 1>> q_des;
        std::vector<Eigen::Matrix<double, 7, 1>> qdot_des;

        void setCommandCB(const sensor_msgs::JointStateConstPtr &msg);

        std::unique_ptr<franka_hw::FrankaStateHandle> state_handle_;
        std::unique_ptr<franka_hw::FrankaModelHandle> model_handle_;
        std::vector<hardware_interface::JointHandle> joint_handles_;
        
    };

}
