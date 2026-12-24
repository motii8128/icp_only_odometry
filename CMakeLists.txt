cmake_minimum_required(VERSION 3.8)
project(icp_only_odometry)

if(CMAKE_COMPILER_IS_GNUCXX OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  add_compile_options(-Wall -Wextra)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(ament_cmake REQUIRED)
find_package(rclcpp REQUIRED)
find_package(sensor_msgs REQUIRED)
find_package(geometry_msgs REQUIRED)
find_package(nav_msgs REQUIRED)
find_package(tf2_ros REQUIRED)

# 既存: ICPオドメトリ + scan-to-map
add_executable(icp_only_odometry src/icp_only_odometry.cpp)
target_include_directories(icp_only_odometry
  SYSTEM PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
ament_target_dependencies(icp_only_odometry rclcpp sensor_msgs geometry_msgs nav_msgs tf2_ros)

# 追加: キーフレーム + ポーズグラフ + ループクローズのSLAM
add_executable(icp_slam src/icp_slam.cpp)
target_include_directories(icp_slam
  SYSTEM PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
ament_target_dependencies(icp_slam rclcpp sensor_msgs geometry_msgs nav_msgs tf2_ros)

install(TARGETS
  icp_only_odometry
  icp_slam
  DESTINATION lib/${PROJECT_NAME}
)

install(
  DIRECTORY launch
  DESTINATION share/${PROJECT_NAME}/
)

# ROS不要の合成データ検証 (colcon build --cmake-args -DBUILD_SIM_TEST=ON)
option(BUILD_SIM_TEST "build test/test_slam_sim.cpp" OFF)
if(BUILD_SIM_TEST)
  add_executable(test_slam_sim test/test_slam_sim.cpp)
  target_include_directories(test_slam_sim PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
endif()

ament_package()
