// ROS不要の動作確認: 部屋の中を一周する合成LiDARデータでSLAMを走らせ、ループクローズの効果を見る
#include <cstdio>
#include <random>
#include "icp_only_odometry/lidar_slam.hpp"

using namespace tria_localization;

struct Seg { double x0, y0, x1, y1; };

static void add_rect(std::vector<Seg>& w, double x0, double y0, double x1, double y1)
{
    w.push_back({x0, y0, x1, y0}); w.push_back({x1, y0, x1, y1});
    w.push_back({x1, y1, x0, y1}); w.push_back({x0, y1, x0, y0});
}

static Points scan_at(const std::vector<Seg>& walls, const Pose2& pose, std::mt19937& rng, double noise)
{
    std::normal_distribution<double> g(0.0, noise);
    Points pts;
    const int beams = 360;
    for(int i = 0; i < beams; i++)
    {
        const double a = -M_PI + 2.0 * M_PI * i / beams;
        const double th = pose.yaw + a;
        const double dx = std::cos(th), dy = std::sin(th);
        double best = 1e9;
        for(const auto& s : walls)
        {
            const double ex = s.x1 - s.x0, ey = s.y1 - s.y0;
            const double den = dx * ey - dy * ex;
            if(std::abs(den) < 1e-12) continue;
            const double qx = s.x0 - pose.x, qy = s.y0 - pose.y;
            const double t = (qx * ey - qy * ex) / den;
            const double u = (qx * dy - qy * dx) / den;
            if(t > 0.0 && u >= 0.0 && u <= 1.0) best = std::min(best, t);
        }
        if(best > 11.5) continue;
        const double r = best + g(rng);
        pts.push_back(Point{static_cast<float>(r * std::cos(a)), static_cast<float>(r * std::sin(a))});
    }
    return pts;
}

static std::vector<Pose2> make_path()
{
    // 中央ブロックの周りを一周して出発点に戻る
    const double wp[5][2] = {{-3.5, -2.8}, {3.5, -2.8}, {3.5, 2.8}, {-3.5, 2.8}, {-3.5, -2.8}};
    std::vector<Pose2> path;
    double yaw = 0.0;
    const double step = 0.1;
    for(int s = 0; s < 4; s++)
    {
        const double dx = wp[s + 1][0] - wp[s][0], dy = wp[s + 1][1] - wp[s][1];
        const double len = std::hypot(dx, dy);
        const double target_yaw = std::atan2(dy, dx);
        // その場で旋回
        while(std::abs(normalize_angle(target_yaw - yaw)) > 1e-6)
        {
            const double d = normalize_angle(target_yaw - yaw);
            yaw = normalize_angle(yaw + std::max(-0.1, std::min(0.1, d)));
            path.push_back(Pose2{wp[s][0], wp[s][1], yaw});
        }
        for(double l = step; l <= len + 1e-9; l += step)
            path.push_back(Pose2{wp[s][0] + dx * l / len, wp[s][1] + dy * l / len, yaw});
    }
    return path;
}

static void run(const char* name, SlamParams params, const std::vector<Seg>& walls, const std::vector<Pose2>& path, double noise)
{
    std::mt19937 rng(1);
    LidarSlam slam(params);
    const Pose2 gt0 = path.front();
    double max_err = 0.0, sum_err = 0.0;
    Pose2 last_est, last_gt;
    int degraded = 0;
    std::vector<Pose2> gts;
    for(const auto& gt : path)
    {
        const auto r = slam.process(scan_at(walls, gt, rng, noise));
        if(r.degraded) degraded++;
        last_est = r.map_pose;
        last_gt = between(gt0, gt);
    }
    // 最終キーフレーム群のATE(キーフレーム姿勢 vs 真値) は経路を再走査せず終端誤差で評価
    const double end_err = std::hypot(last_est.x - last_gt.x, last_est.y - last_gt.y);
    const double end_yaw = std::abs(normalize_angle(last_est.yaw - last_gt.yaw));
    std::printf("%-28s end error: %.3f m, %.2f deg | keyframes %zu | loops %d | degraded frames %d\n",
        name, end_err, end_yaw * 180.0 / M_PI, slam.keyframes().size(), slam.loop_closure_count(), degraded);
    (void)max_err; (void)sum_err;
}

static void test_pose_graph()
{
    // 一周する四角形の軌道。各エッジにバイアスを入れて、最後に始点へのループ拘束を入れる
    PoseGraph2D g;
    const int n = 41;   // 40辺で1周 (一辺10ステップ)
    std::vector<Pose2> truth;
    Pose2 p{0, 0, 0};
    truth.push_back(p);
    std::vector<Pose2> rel;
    for(int i = 0; i < n - 1; i++)
    {
        const bool turn = (i % 10 == 9);
        Pose2 r{turn ? 0.0 : 1.0, 0.0, turn ? M_PI / 2.0 : 0.0};
        rel.push_back(r);
        p = compose(p, r);
        truth.push_back(p);
    }
    Pose2 est = truth[0];
    g.add_node(est);
    for(int i = 0; i < n - 1; i++)
    {
        Pose2 noisy = rel[i];
        noisy.x += 0.02;                 // 並進バイアス
        noisy.yaw += 0.01;               // 回転バイアス
        est = compose(est, noisy);
        g.add_node(est);
        PoseEdge e; e.from = i; e.to = i + 1; e.meas = noisy; e.w_xy = 1e3; e.w_yaw = 1e4;
        g.add_edge(e);
    }
    const double before = std::hypot(g.poses().back().x - truth.back().x, g.poses().back().y - truth.back().y);
    PoseEdge loop; loop.from = 0; loop.to = n - 1; loop.meas = between(truth[0], truth.back());
    loop.w_xy = 1e3; loop.w_yaw = 1e4; loop.robust = true;
    g.add_edge(loop);
    g.optimize();
    const double after = std::hypot(g.poses().back().x - truth.back().x, g.poses().back().y - truth.back().y);
    double mid = 0.0;
    for(size_t i = 0; i < truth.size(); i++) mid = std::max(mid, std::hypot(g.poses()[i].x - truth[i].x, g.poses()[i].y - truth[i].y));
    std::printf("pose graph test: final-node error %.3f m -> %.3f m (max over all nodes %.3f m)\n", before, after, mid);
}

int main()
{
    test_pose_graph();

    std::vector<Seg> walls;
    add_rect(walls, -6.0, -4.5, 6.0, 4.5);     // 外壁
    add_rect(walls, -1.8, -1.0, 1.8, 1.0);     // 中央ブロック
    add_rect(walls, 4.2, 1.5, 4.7, 2.0);       // 柱
    add_rect(walls, -5.0, -3.8, -4.4, -3.4);
    add_rect(walls, -2.0, 3.0, -1.4, 3.6);
    walls.push_back({0.5, -4.5, 0.5, -3.3});   // 突き出た壁
    walls.push_back({2.5, 4.5, 2.5, 3.6});
    const auto path = make_path();
    std::printf("path: %zu scans\n", path.size());

    SlamParams base;
    for(double noise : {0.01, 0.02})
    {
        std::printf("-- range noise sigma = %.2f m --\n", noise);
        SlamParams p = base; p.loop_closure = false;
        run("scan-to-map, no loop", p, walls, path, noise);
        p = base;
        run("scan-to-map + loop closure", p, walls, path, noise);
        p = base; p.use_scan_to_map = false; p.loop_closure = false;
        run("scan-to-scan only, no loop", p, walls, path, noise);
        p = base; p.use_scan_to_map = false;
        run("scan-to-scan + loop closure", p, walls, path, noise);
    }
    return 0;
}
