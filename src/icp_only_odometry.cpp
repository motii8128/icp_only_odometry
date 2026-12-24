#include "icp_only_odometry/icp_only_odometry.hpp"

namespace tria_localization
{
    IcpOnlyOdometry::IcpOnlyOdometry() : Node("icp_only_odometry")
    {
        p2l_max_iteration_ = this->declare_parameter("p2l.max_iteration", 1000);
        p2l_tolerance_ = this->declare_parameter("p2l.tolerance", 0.001);
        p2l_radius_search_ = this->declare_parameter("p2l.search_radius", 0.1);
        p2l_neighbor_threshold_ = this->declare_parameter("p2l.neighbor_threshold", 0.25);

        p2p_max_iteration_ = this->declare_parameter("p2p.max_iteration", 1000);
        p2p_tolerance_ = this->declare_parameter("p2p.tolerance", 0.001);
        p2p_neighbor_threshold_ = this->declare_parameter("p2p.neighbor_threshold", 0.2);

        GridParams params;
        params.resolution = this->declare_parameter("resolution", 0.05);
        params.min_range = this->declare_parameter("min_range", 0.02);
        params.max_range = this->declare_parameter("max_range", 12.0);
        params.l_occ = this->declare_parameter("l_occ", 0.85);
        params.l_free = this->declare_parameter("l_free", -0.4);
        params.l_min = this->declare_parameter("l_min", -2.0);
        params.l_max = this->declare_parameter("l_max", 3.5);

        params.occupied_threshold = this->declare_parameter("occupied_threshold", 0.65);
        params.free_threshold = this->declare_parameter("free_threshold", 0.35);

        x_ = 0.0;
        y_ = 0.0;
        yaw_ = 0.0;

        MapParams map_params;
        map_params.max_range = params.max_range;
        map_params.min_range = params.min_range;
        map_params.max_count = 20;
        map_params.voxel_size = params.resolution;
        pc_map_ = std::make_shared<PointCloudMap>(map_params);

        builder_ = std::make_shared<OccupancyGridBuilder>(params);

        tf_broadcaster_ = std::make_unique<tf2_ros::TransformBroadcaster>(*this);
        map_publisher_ = this->create_publisher<nav_msgs::msg::OccupancyGrid>("/map", rclcpp::QoS(1).transient_local().reliable());

        using std::placeholders::_1;

        scan_subscriber_ = this->create_subscription<sensor_msgs::msg::LaserScan>(
            "/lidar",
            rclcpp::SensorDataQoS().reliable(),
            std::bind(&IcpOnlyOdometry::scan_callback, this, _1)
        );

        RCLCPP_INFO(this->get_logger(), "LidarOnlyOdometerが初期化されました");

        prev_points_ = Points(0);
    }

    void IcpOnlyOdometry::scan_callback(const sensor_msgs::msg::LaserScan::SharedPtr msg)
    {
        const auto range_min = msg->range_min;
        const auto range_max = msg->range_max;
        const auto angle_min = msg->angle_min;
        const auto angle_increment = msg->angle_increment;

        Points new_points;
        for(size_t i = 0; i < msg->ranges.size(); i++)
        {
            const auto r = msg->ranges[i];
            if (!std::isfinite(r) || r < range_min || r > range_max) continue;
            
            const double th = static_cast<double>(angle_min) + static_cast<double>(i) * angle_increment;

            new_points.emplace_back(
                Point{r * std::cos(th), r * std::sin(th)}
            );
        }

        if(prev_points_.empty())
        {
            RCLCPP_INFO(this->get_logger(), "最初のスキャンを受信");
            pc_map_->add_scan(new_points, 0.0, 0.0, 0.0);
            builder_->add_scan(new_points, 0.0, 0.0, 0.0);
            prev_points_ = new_points;
            return;
        }

        // 点と線対応のICPでフレーム間の変位を計算する
        Point_to_Line p2l_icp(p2l_max_iteration_, p2l_radius_search_, p2l_tolerance_, p2l_neighbor_threshold_);
        const auto p2l_result = p2l_icp.compute(new_points, prev_points_);
        prev_points_ = new_points;
        if(!p2l_result)
        {
            RCLCPP_ERROR(this->get_logger(), "P2L ICPが収束しませんでした。");
            return;
        }
        const auto delta_translation = p2l_icp.get_translation();
        const auto delta_yaw = p2l_icp.get_yaw();

        // 点と点対応のICPでフレームとマップの変位を計算する
        Point_to_Point p2p_icp(p2p_max_iteration_, p2p_tolerance_, p2p_neighbor_threshold_);
        // フレーム間変位を予測として利用する
        // delta は「前フレーム座標系」での変位なので、現在の向きで回してから足す(姿勢の合成)
        const double c_ = std::cos(yaw_), s_ = std::sin(yaw_);
        const double pred_x = x_ + c_ * delta_translation[0] - s_ * delta_translation[1];
        const double pred_y = y_ + s_ * delta_translation[0] + c_ * delta_translation[1];
        const double pred_yaw = std::atan2(std::sin(yaw_ + delta_yaw), std::cos(yaw_ + delta_yaw));
        p2p_icp.set_pose(pred_x, pred_y, pred_yaw);
        // 自分の周りの点群のみ利用する
        Points target = pc_map_->local_points(Point{static_cast<float>(pred_x), static_cast<float>(pred_y)}, 12.0);
        
        const auto p2p_result = p2p_icp.compute(new_points, target);
        if(!p2p_result)
        {
            RCLCPP_ERROR(this->get_logger(), "P2P ICPが収束しませんでした。");
            return;
        }
        const auto icp_trans = p2p_icp.get_translation();
        const auto icp_yaw = p2p_icp.get_yaw();
        x_ = icp_trans[0];
        y_ = icp_trans[1];
        yaw_ = icp_yaw;

        pc_map_->add_scan(new_points, x_, y_, yaw_);
        builder_->add_scan(new_points, x_, y_, yaw_);

        publish_transform();
        publish_map();
    }

    void IcpOnlyOdometry::publish_transform()
    {
        auto transform_stamped = geometry_msgs::msg::TransformStamped();

        transform_stamped.header.stamp = this->get_clock()->now();
        transform_stamped.header.frame_id = "map";
        transform_stamped.child_frame_id = "odom";

        transform_stamped.transform.translation.x = x_;
        transform_stamped.transform.translation.y = y_;

        transform_stamped.transform.rotation.w = 0.0;
        transform_stamped.transform.rotation.x = 0.0;
        if(std::isfinite(yaw_) && yaw_ != 0.0)
        {
            transform_stamped.transform.rotation.w = std::cos(yaw_ / 2.0);
            transform_stamped.transform.rotation.z = std::sin(yaw_ / 2.0);
        }
        else
        {
            RCLCPP_WARN(this->get_logger(), "yawが非有限値です: %f", yaw_);
            transform_stamped.transform.rotation.w = 1.0;
            transform_stamped.transform.rotation.z = 0.0;
        }

        tf_broadcaster_->sendTransform(transform_stamped);
    }

    void IcpOnlyOdometry::publish_map()
    {
        auto map_msg = nav_msgs::msg::OccupancyGrid();

        to_occupancy_grid_msg(builder_->to_grid(), map_msg);
        map_msg.header.frame_id = "map";
        map_msg.header.stamp = this->get_clock()->now();
        map_publisher_->publish(map_msg);
    }
}

int main(int argc, char** argv) {
    rclcpp::init(argc, argv);
    rclcpp::spin(std::make_shared<tria_localization::IcpOnlyOdometry>());
    rclcpp::shutdown();
    return 0;
}