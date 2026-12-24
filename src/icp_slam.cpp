#include <cmath>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

#include <rclcpp/rclcpp.hpp>
#include <tf2_ros/transform_broadcaster.h>

#include <sensor_msgs/msg/laser_scan.hpp>
#include <geometry_msgs/msg/transform_stamped.hpp>
#include <geometry_msgs/msg/pose_stamped.hpp>
#include <nav_msgs/msg/occupancy_grid.hpp>
#include <nav_msgs/msg/path.hpp>

#include "icp_only_odometry/lidar_slam.hpp"
#include "icp_only_odometry/occupancy_grid_builder.hpp"

namespace tria_localization
{
    /// 2D LiDAR SLAMノード
    ///   sub : cloud_topic (sensor_msgs/PointCloud ※PointCloud2ではない, 既定 /lidar)
    ///   pub : /map (OccupancyGrid), /slam/keyframes (Path)
    ///   tf  : map -> odom (ループクローズの補正), odom -> base_link (連続した推定姿勢)
    /// LiDARのフレーム = base_frame と仮定している(オフセットがあるなら別途static TFで補正すること)
    class IcpSlamNode : public rclcpp::Node
    {
        public:
        IcpSlamNode() : Node("icp_slam")
        {
            SlamParams sp;
            sp.p2l_max_iteration = declare_parameter("p2l.max_iteration", sp.p2l_max_iteration);
            sp.p2l_tolerance = declare_parameter("p2l.tolerance", sp.p2l_tolerance);
            sp.p2l_search_radius = declare_parameter("p2l.search_radius", sp.p2l_search_radius);
            sp.p2l_neighbor_threshold = declare_parameter("p2l.neighbor_threshold", sp.p2l_neighbor_threshold);
            sp.p2p_max_iteration = declare_parameter("p2p.max_iteration", sp.p2p_max_iteration);
            sp.p2p_tolerance = declare_parameter("p2p.tolerance", sp.p2p_tolerance);
            sp.p2p_neighbor_threshold = declare_parameter("p2p.neighbor_threshold", sp.p2p_neighbor_threshold);
            sp.use_scan_to_map = declare_parameter("use_scan_to_map", sp.use_scan_to_map);
            sp.min_inlier_ratio = declare_parameter("min_inlier_ratio", sp.min_inlier_ratio);
            sp.max_correction_xy = declare_parameter("max_correction_xy", sp.max_correction_xy);
            sp.max_correction_yaw = declare_parameter("max_correction_yaw", sp.max_correction_yaw);
            sp.degraded_edge_scale = declare_parameter("degraded_edge_scale", sp.degraded_edge_scale);

            sp.kf_dist = declare_parameter("keyframe.distance", sp.kf_dist);
            sp.kf_yaw = declare_parameter("keyframe.yaw", sp.kf_yaw);
            sp.local_map_keyframes = declare_parameter("local_map.keyframes", sp.local_map_keyframes);
            sp.voxel_size = declare_parameter("voxel_size", sp.voxel_size);
            sp.min_range = declare_parameter("min_range", 0.05);
            sp.max_range = declare_parameter("max_range", 12.0);

            sp.loop_closure = declare_parameter("loop.enabled", sp.loop_closure);
            sp.loop_search_radius = declare_parameter("loop.search_radius", sp.loop_search_radius);
            sp.loop_min_path_gap = declare_parameter("loop.min_path_gap", sp.loop_min_path_gap);
            sp.loop_max_candidates = declare_parameter("loop.max_candidates", sp.loop_max_candidates);
            sp.loop_submap_half = declare_parameter("loop.submap_half", sp.loop_submap_half);
            sp.loop_min_inlier_ratio = declare_parameter("loop.min_inlier_ratio", sp.loop_min_inlier_ratio);
            sp.loop_max_rmse = declare_parameter("loop.max_rmse", sp.loop_max_rmse);
            sp.loop_max_shift_xy = declare_parameter("loop.max_shift_xy", sp.loop_max_shift_xy);
            sp.loop_max_shift_yaw = declare_parameter("loop.max_shift_yaw", sp.loop_max_shift_yaw);

            cloud_topic_ = declare_parameter("cloud_topic", std::string("/lidar"));
            z_min_ = declare_parameter("z_min", -0.2);   // 3D LiDARのとき、この高さ範囲の点だけを2Dに射影して使う[m]
            z_max_ = declare_parameter("z_max", 0.5);
            input_voxel_ = declare_parameter("input_voxel", 0.05);   // 入力点群の間引き(0以下で無効)
            map_frame_ = declare_parameter("map_frame", std::string("map"));
            odom_frame_ = declare_parameter("odom_frame", std::string("odom"));
            base_frame_ = declare_parameter("base_frame", std::string("base_link"));

            GridParams gp;
            gp.resolution = declare_parameter("resolution", 0.05);
            gp.min_range = sp.min_range;
            gp.max_range = sp.max_range;
            gp.l_occ = declare_parameter("l_occ", 0.85);
            gp.l_free = declare_parameter("l_free", -0.4);
            gp.l_min = declare_parameter("l_min", -2.0);
            gp.l_max = declare_parameter("l_max", 3.5);
            gp.occupied_threshold = declare_parameter("occupied_threshold", 0.65);
            gp.free_threshold = declare_parameter("free_threshold", 0.35);

            slam_ = std::make_unique<LidarSlam>(sp);
            builder_ = std::make_unique<OccupancyGridBuilder>(gp);

            tf_broadcaster_ = std::make_unique<tf2_ros::TransformBroadcaster>(*this);
            map_pub_ = create_publisher<nav_msgs::msg::OccupancyGrid>("/map", rclcpp::QoS(1).transient_local().reliable());
            path_pub_ = create_publisher<nav_msgs::msg::Path>("/slam/keyframes", rclcpp::QoS(1).transient_local().reliable());

            using std::placeholders::_1;
            cloud_sub_ = create_subscription<sensor_msgs::msg::LaserScan>(
                cloud_topic_, rclcpp::SensorDataQoS().reliable(), std::bind(&IcpSlamNode::cloud_callback, this, _1));

            RCLCPP_INFO(get_logger(), "icp_slam を初期化しました");
        }

        private:
        // sensor_msgs/PointCloud → センサ座標系の2D点群(x,y)。zが範囲外の点は捨てる
        Points convert_cloud(const sensor_msgs::msg::LaserScan& msg)
        {
            const auto range_min = msg.range_min;
            const auto range_max = msg.range_max;
            const auto angle_min = msg.angle_min;
            const auto angle_increment = msg.angle_increment;
            Points new_points;
            for(size_t i = 0; i < msg.ranges.size(); i++)
            {
                const auto r = msg.ranges[i];
                if (!std::isfinite(r) || r < range_min || r > range_max) continue;
                
                const double th = static_cast<double>(angle_min) + static_cast<double>(i) * angle_increment;

                new_points.emplace_back(
                    Point{r * std::cos(th), r * std::sin(th)}
                );
            }

            return new_points;
        }

        void cloud_callback(const sensor_msgs::msg::LaserScan::SharedPtr msg)
        {
            auto pts = convert_cloud(*msg);

            const auto res = slam_->process(pts);
            if(!res.initialized) return;

            if(res.degraded)
            {
                RCLCPP_WARN_THROTTLE(get_logger(), *get_clock(), 2000,
                    "scan-to-map不採用: 対応点率=%.2f(下限%.2f) 修正量=%.3fm(上限%.2f) %.3frad(上限%.2f) ローカルマップ点数=%d",
                    res.inlier_ratio, slam_->params().min_inlier_ratio,
                    res.correction_xy, slam_->params().max_correction_xy,
                    res.correction_yaw, slam_->params().max_correction_yaw, res.local_map_points);
            }

            publish_tf(msg->header.stamp);

            if(res.keyframe_added)
            {
                const auto& kfs = slam_->keyframes();
                if(res.graph_optimized)
                {
                    // ループクローズで過去のキーフレーム姿勢が変わったので、地図を作り直す
                    builder_->clear();
                    for(const auto& kf : kfs) builder_->add_scan(kf.scan, kf.pose.x, kf.pose.y, kf.pose.yaw);
                    RCLCPP_INFO(get_logger(), "ループクローズ #%d: 地図を再構築しました(キーフレーム%zu枚)", res.loop_closures, kfs.size());
                }
                else
                {
                    const auto& kf = kfs.back();
                    builder_->add_scan(kf.scan, kf.pose.x, kf.pose.y, kf.pose.yaw);
                }
                publish_map(msg->header.stamp);
                publish_keyframes(msg->header.stamp);
            }
        }

        static void set_yaw(geometry_msgs::msg::Quaternion& q, double yaw)
        {
            q.x = 0.0; q.y = 0.0;
            q.z = std::sin(yaw / 2.0);
            q.w = std::cos(yaw / 2.0);
        }

        void publish_tf(const builtin_interfaces::msg::Time& stamp)
        {
            const Pose2 m2o = slam_->map_to_odom();
            const Pose2 odom = slam_->odom_pose();

            geometry_msgs::msg::TransformStamped t1, t2;
            t1.header.stamp = stamp;
            t1.header.frame_id = map_frame_;
            t1.child_frame_id = odom_frame_;
            t1.transform.translation.x = m2o.x;
            t1.transform.translation.y = m2o.y;
            set_yaw(t1.transform.rotation, m2o.yaw);

            t2.header.stamp = stamp;
            t2.header.frame_id = odom_frame_;
            t2.child_frame_id = base_frame_;
            t2.transform.translation.x = odom.x;
            t2.transform.translation.y = odom.y;
            set_yaw(t2.transform.rotation, odom.yaw);

            tf_broadcaster_->sendTransform(std::vector<geometry_msgs::msg::TransformStamped>{t1, t2});
        }

        void publish_map(const builtin_interfaces::msg::Time& stamp)
        {
            nav_msgs::msg::OccupancyGrid msg;
            to_occupancy_grid_msg(builder_->to_grid(), msg);
            msg.header.frame_id = map_frame_;
            msg.header.stamp = stamp;
            map_pub_->publish(msg);
        }

        void publish_keyframes(const builtin_interfaces::msg::Time& stamp)
        {
            nav_msgs::msg::Path path;
            path.header.frame_id = map_frame_;
            path.header.stamp = stamp;
            for(const auto& kf : slam_->keyframes())
            {
                geometry_msgs::msg::PoseStamped ps;
                ps.header = path.header;
                ps.pose.position.x = kf.pose.x;
                ps.pose.position.y = kf.pose.y;
                set_yaw(ps.pose.orientation, kf.pose.yaw);
                path.poses.push_back(ps);
            }
            path_pub_->publish(path);
        }

        std::unique_ptr<LidarSlam> slam_;
        std::unique_ptr<OccupancyGridBuilder> builder_;
        std::unique_ptr<tf2_ros::TransformBroadcaster> tf_broadcaster_;
        rclcpp::Publisher<nav_msgs::msg::OccupancyGrid>::SharedPtr map_pub_;
        rclcpp::Publisher<nav_msgs::msg::Path>::SharedPtr path_pub_;
        rclcpp::Subscription<sensor_msgs::msg::LaserScan>::SharedPtr cloud_sub_;
        std::string cloud_topic_;
        double z_min_ = -0.2, z_max_ = 0.5, input_voxel_ = 0.05;
        std::string map_frame_, odom_frame_, base_frame_;
    };
}

int main(int argc, char** argv)
{
    rclcpp::init(argc, argv);
    rclcpp::spin(std::make_shared<tria_localization::IcpSlamNode>());
    rclcpp::shutdown();
    return 0;
}
