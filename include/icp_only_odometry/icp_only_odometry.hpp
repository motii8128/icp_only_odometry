#include <rclcpp/rclcpp.hpp>

#include <tf2_ros/transform_broadcaster.h>
#include <tf2_ros/transform_listener.h>
#include <tf2_ros/buffer.h>
#include <tf2/LinearMath/Quaternion.h>

#include <sensor_msgs/msg/laser_scan.hpp>
#include <geometry_msgs/msg/transform_stamped.hpp>
#include <nav_msgs/msg/occupancy_grid.hpp>


#include "p2l_icp.hpp"
#include "p2p_icp.hpp"
#include "occupancy_grid_builder.hpp"
#include "map_cloud.hpp"

namespace tria_localization
{
    class IcpOnlyOdometry : public rclcpp::Node
    {
        public:
        IcpOnlyOdometry();

        void scan_callback(const sensor_msgs::msg::LaserScan::SharedPtr msg);

        void publish_transform();
        void publish_map();

        private:
        std::unique_ptr<tf2_ros::TransformBroadcaster> tf_broadcaster_;

        rclcpp::Publisher<nav_msgs::msg::OccupancyGrid>::SharedPtr map_publisher_;
        rclcpp::Subscription<sensor_msgs::msg::LaserScan>::SharedPtr scan_subscriber_;

        std::shared_ptr<OccupancyGridBuilder> builder_;
        std::shared_ptr<PointCloudMap> pc_map_;

        bool initalized_;

        double x_, y_, yaw_;

        int p2l_max_iteration_;
        double p2l_tolerance_;
        double p2l_radius_search_;
        double p2l_neighbor_threshold_;

        int p2p_max_iteration_;
        double p2p_tolerance_;
        double p2p_neighbor_threshold_;

        Points prev_points_;
    };
}