#ifndef TRIA_LOCALIZATION_LIDAR_SLAM_HPP_
#define TRIA_LOCALIZATION_LIDAR_SLAM_HPP_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <unordered_map>
#include <vector>

#include "common_define.hpp"
#include "kd_tree.hpp"
#include "p2l_icp.hpp"
#include "p2p_icp.hpp"
#include "pose_graph.hpp"

namespace tria_localization
{
    struct SlamParams
    {
        // --- スキャンマッチング ---
        int    p2l_max_iteration = 100;
        double p2l_tolerance = 0.001;
        double p2l_search_radius = 0.1;
        double p2l_neighbor_threshold = 0.25;

        int    p2p_max_iteration = 100;
        double p2p_tolerance = 0.001;
        double p2p_neighbor_threshold = 0.2;

        bool   use_scan_to_map = true;       // falseにするとscan-to-scanだけ(ドリフトの再現・デバッグ用)
        double min_inlier_ratio = 0.3;       // scan-to-mapの対応が取れた点の割合がこれ未満なら不採用
        double degraded_edge_scale = 0.1;    // scan-to-map不採用(予測のみ)で作ったキーフレームのオドメトリ拘束の重み倍率
        double max_correction_xy = 0.5;      // scan-to-mapの結果が予測からこれ以上ずれたら不採用[m]
        double max_correction_yaw = 0.5;     // [rad]
        double max_delta_xy = 1.5;           // scan-to-scanの1フレーム変位の上限(これ以上は異常として無視)
        double max_delta_yaw = 1.0;

        // --- キーフレーム/ローカルマップ ---
        double kf_dist = 0.5;                // [m]
        double kf_yaw = 0.35;                // [rad]
        int    local_map_keyframes = 15;     // scan-to-mapに使う直近キーフレーム数
        double voxel_size = 0.05;
        double min_range = 0.05;
        double max_range = 12.0;

        // --- ループクローズ ---
        bool   loop_closure = true;
        double loop_search_radius = 3.0;     // 現在の推定位置からこの範囲のキーフレームを候補にする[m]
        double loop_min_path_gap = 15.0;     // 走行距離でこれ以上離れたキーフレームだけ候補にする[m]
        int    loop_max_candidates = 3;
        int    loop_submap_half = 2;         // 候補の前後何枚のキーフレームでサブマップを作るか
        int    loop_min_interval = 3;        // 成功後、次の試行までのキーフレーム数
        double loop_min_inlier_ratio = 0.7;  // 採用条件: 0.1m以内に対応点がある割合
        double loop_max_rmse = 0.04;         // 採用条件: 対応点の残差RMS[m]
        double loop_max_shift_xy = 3.0;      // 採用条件: 現在の推定からの修正量の上限[m]
        double loop_max_shift_yaw = 0.8;     // [rad]

        // --- ポーズグラフの重み (1/σ²) ---
        double odom_w_xy = 1.0 / (0.03 * 0.03);
        double odom_w_yaw = 1.0 / (0.01 * 0.01);
        double loop_w_xy = 1.0 / (0.05 * 0.05);
        double loop_w_yaw = 1.0 / (0.02 * 0.02);
    };

    struct Keyframe
    {
        int id = 0;
        Pose2 pose;            // map座標系での姿勢 (最適化で更新される)
        Points scan;           // センサ座標系のスキャン
        double path_length = 0.0;
    };

    struct SlamStepResult
    {
        bool initialized = false;
        bool degraded = false;         // scan-to-mapが使えずscan-to-scanの予測で進んだ
        double inlier_ratio = 0.0;     // scan-to-map: 0.2m以内に対応点がある点の割合
        double correction_xy = 0.0;    // scan-to-map: 予測からの修正量[m]
        double correction_yaw = 0.0;   // [rad]
        int    local_map_points = 0;
        bool keyframe_added = false;
        bool graph_optimized = false;  // ループクローズでキーフレーム姿勢が書き換わった
        int  loop_closures = 0;        // 累計
        Pose2 map_pose;                // map → センサ
        Pose2 odom_pose;               // odom → センサ (ループクローズでジャンプしない連続した姿勢)
    };

    /// ROS非依存の2D LiDAR SLAM本体
    ///   フロントエンド: scan-to-scan(P2L) → scan-to-localmap(P2P)
    ///   バックエンド  : キーフレーム + ポーズグラフ + ICPによるループクローズ
    class LidarSlam
    {
        public:
        explicit LidarSlam(const SlamParams& params = SlamParams()) : params_(params) {}

        SlamStepResult process(const Points& raw_scan)
        {
            SlamStepResult res;
            Points scan = filter_scan(raw_scan);
            if(scan.size() < 20)
            {
                res = make_result();
                res.degraded = true;
                return res;
            }

            if(!initialized_)
            {
                initialized_ = true;
                map_pose_ = Pose2{};
                odom_pose_ = Pose2{};
                add_keyframe(scan);
                prev_scan_ = scan;
                res = make_result();
                res.keyframe_added = true;
                return res;
            }

            // 1. scan-to-scan: フレーム間変位 T_prev_new
            Pose2 delta;
            {
                Points src = scan, tgt = prev_scan_;
                Point_to_Line p2l(params_.p2l_max_iteration, params_.p2l_search_radius, params_.p2l_tolerance, params_.p2l_neighbor_threshold);
                if(p2l.compute(src, tgt))
                {
                    const auto t = p2l.get_translation();
                    Pose2 d{t[0], t[1], normalize_angle(p2l.get_yaw())};
                    if(std::hypot(d.x, d.y) <= params_.max_delta_xy && std::abs(d.yaw) <= params_.max_delta_yaw) delta = d;
                }
            }
            prev_scan_ = scan;

            // 予測 = 前の姿勢 ∘ 変位 (回転を考慮した合成)
            const Pose2 predicted = compose(map_pose_, delta);
            Pose2 refined = predicted;
            bool degraded = false;
            double dbg_ratio = 0.0, dbg_xy = 0.0, dbg_yaw = 0.0;

            // 2. scan-to-localmap
            if(params_.use_scan_to_map && local_map_.size() >= 30)
            {
                Point_to_Point p2p(params_.p2p_max_iteration, params_.p2p_tolerance, params_.p2p_neighbor_threshold);
                p2p.set_pose(predicted.x, predicted.y, predicted.yaw);
                Points target = local_map_;   // KdTreeが並べ替えるのでコピーを渡す
                p2p.compute(scan, target);

                const auto t = p2p.get_translation();
                const Pose2 cand{t[0], t[1], normalize_angle(p2p.get_yaw())};
                const Pose2 diff = between(predicted, cand);
                dbg_ratio = p2p.inlier_ratio();
                dbg_xy = std::hypot(diff.x, diff.y);
                dbg_yaw = std::abs(diff.yaw);
                const bool ok = dbg_ratio >= params_.min_inlier_ratio
                             && dbg_xy <= params_.max_correction_xy
                             && dbg_yaw <= params_.max_correction_yaw;
                if(ok) refined = cand;
                else degraded = true;
            }
            else if(params_.use_scan_to_map)
            {
                degraded = true;
            }

            // 3. 姿勢更新。odom姿勢は「ステップ間の増分」だけで積み、ループクローズの補正ジャンプを含めない
            const Pose2 step = between(map_pose_, refined);
            odom_pose_ = compose(odom_pose_, step);
            map_pose_ = refined;
            path_length_ += std::hypot(step.x, step.y);

            // 4. キーフレーム判定
            res = make_result();
            res.degraded = degraded;
            res.inlier_ratio = dbg_ratio;
            res.correction_xy = dbg_xy;
            res.correction_yaw = dbg_yaw;
            res.local_map_points = static_cast<int>(local_map_.size());
            {
                // 劣化時でも移動量が閾値を超えたらキーフレームを作る。
                // 作らないとローカルマップが更新されず、以後ずっとscan-to-mapが失敗し続けてしまう。
                // 予測だけで作ったキーフレームはドリフトしやすいので、オドメトリ拘束は弱くする。
                const Pose2 rel = between(keyframes_.back().pose, map_pose_);
                if(std::hypot(rel.x, rel.y) >= params_.kf_dist || std::abs(rel.yaw) >= params_.kf_yaw)
                {
                    add_keyframe(scan, degraded);
                    res.keyframe_added = true;
                    if(params_.loop_closure && !degraded && try_loop_closure())
                    {
                        res.graph_optimized = true;
                    }
                    res.map_pose = map_pose_;
                    res.loop_closures = loop_count_;
                }
            }
            return res;
        }

        const std::vector<Keyframe>& keyframes() const { return keyframes_; }
        Pose2 map_pose() const { return map_pose_; }
        Pose2 odom_pose() const { return odom_pose_; }
        /// map → odom (TFのmap→odom)。ループクローズの補正はここに現れる
        Pose2 map_to_odom() const { return compose(map_pose_, inverse(odom_pose_)); }
        int loop_closure_count() const { return loop_count_; }
        const PoseGraph2D& graph() const { return graph_; }
        const SlamParams& params() const { return params_; }

        private:
        SlamParams params_;
        bool initialized_ = false;
        Pose2 map_pose_, odom_pose_;
        double path_length_ = 0.0;
        Points prev_scan_;
        Points local_map_;                 // map座標系
        std::vector<Keyframe> keyframes_;
        PoseGraph2D graph_;
        int loop_count_ = 0;
        int last_loop_kf_ = -1000;

        SlamStepResult make_result() const
        {
            SlamStepResult r;
            r.initialized = initialized_;
            r.map_pose = map_pose_;
            r.odom_pose = odom_pose_;
            r.loop_closures = loop_count_;
            return r;
        }

        Points filter_scan(const Points& in) const
        {
            Points out;
            out.reserve(in.size());
            for(const auto& p : in)
            {
                const double r = std::hypot(p[0], p[1]);
                if(!std::isfinite(r) || r < params_.min_range || r > params_.max_range) continue;
                out.push_back(p);
            }
            return out;
        }

        static Point transform_point(const Pose2& pose, const Point& p)
        {
            const double c = std::cos(pose.yaw), s = std::sin(pose.yaw);
            return Point{static_cast<float>(c * p[0] - s * p[1] + pose.x), static_cast<float>(s * p[0] + c * p[1] + pose.y)};
        }

        // ボクセルごとに平均して間引く
        class VoxelAccumulator
        {
            public:
            explicit VoxelAccumulator(double voxel) : voxel_(voxel) {}
            void add(double x, double y)
            {
                const int32_t ix = static_cast<int32_t>(std::floor(x / voxel_));
                const int32_t iy = static_cast<int32_t>(std::floor(y / voxel_));
                const uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(ix)) << 32) | static_cast<uint32_t>(iy);
                auto& c = cells_[key];
                c.x += x; c.y += y; c.n++;
            }
            Points points() const
            {
                Points out;
                out.reserve(cells_.size());
                for(const auto& kv : cells_) out.push_back(Point{static_cast<float>(kv.second.x / kv.second.n), static_cast<float>(kv.second.y / kv.second.n)});
                return out;
            }
            private:
            struct Cell { double x = 0.0, y = 0.0; int n = 0; };
            double voxel_;
            std::unordered_map<uint64_t, Cell> cells_;
        };

        void add_keyframe(const Points& scan, bool weak_edge = false)
        {
            Keyframe kf;
            kf.id = static_cast<int>(keyframes_.size());
            kf.pose = map_pose_;
            kf.scan = scan;
            kf.path_length = path_length_;

            const int node = graph_.add_node(kf.pose);
            if(!keyframes_.empty())
            {
                PoseEdge e;
                e.from = keyframes_.back().id;
                e.to = node;
                e.meas = between(keyframes_.back().pose, kf.pose);
                const double scale = weak_edge ? params_.degraded_edge_scale : 1.0;
                e.w_xy = params_.odom_w_xy * scale;
                e.w_yaw = params_.odom_w_yaw * scale;
                e.robust = false;
                graph_.add_edge(e);
            }
            keyframes_.push_back(std::move(kf));
            rebuild_local_map();
        }

        void rebuild_local_map()
        {
            VoxelAccumulator acc(params_.voxel_size);
            const int n = static_cast<int>(keyframes_.size());
            const int first = std::max(0, n - params_.local_map_keyframes);
            for(int i = first; i < n; i++)
            {
                for(const auto& p : keyframes_[i].scan)
                {
                    const Point w = transform_point(keyframes_[i].pose, p);
                    acc.add(w[0], w[1]);
                }
            }
            local_map_ = acc.points();
        }

        // 現在(最新)のキーフレームについてループを探す。成功して最適化したらtrue
        bool try_loop_closure()
        {
            const int k = static_cast<int>(keyframes_.size()) - 1;
            if(k - last_loop_kf_ < params_.loop_min_interval) return false;
            const Keyframe& cur = keyframes_[k];

            // 候補: 距離が近く、走行距離では十分離れているキーフレーム
            std::vector<std::pair<double, int>> cands;
            for(int c = 0; c < k; c++)
            {
                if(cur.path_length - keyframes_[c].path_length < params_.loop_min_path_gap) continue;
                const double d = std::hypot(cur.pose.x - keyframes_[c].pose.x, cur.pose.y - keyframes_[c].pose.y);
                if(d <= params_.loop_search_radius) cands.emplace_back(d, c);
            }
            if(cands.empty()) return false;
            std::sort(cands.begin(), cands.end());

            std::vector<int> tried;
            bool any = false;
            for(const auto& dc : cands)
            {
                if(static_cast<int>(tried.size()) >= params_.loop_max_candidates) break;
                const int c = dc.second;
                bool near_tried = false;
                for(int t : tried) if(std::abs(t - c) <= params_.loop_submap_half * 2) near_tried = true;
                if(near_tried) continue;
                tried.push_back(c);

                Pose2 T_c_k;
                double ratio = 0.0, rmse = 0.0;
                if(!match_to_submap(c, k, T_c_k, ratio, rmse)) continue;

                PoseEdge e;
                e.from = c;
                e.to = k;
                e.meas = T_c_k;
                e.w_xy = params_.loop_w_xy;
                e.w_yaw = params_.loop_w_yaw;
                e.robust = true;
                graph_.add_edge(e);
                loop_count_++;
                last_loop_kf_ = k;
                any = true;
                std::fprintf(stderr, "[slam] loop closure: kf %d -> kf %d (inlier %.2f, rmse %.3f m)\n", c, k, ratio, rmse);
                break;   // 1キーフレームにつき1本まで
            }

            if(!any) return false;

            graph_.optimize();
            for(size_t i = 0; i < keyframes_.size(); i++) keyframes_[i].pose = graph_.poses()[i];
            map_pose_ = keyframes_.back().pose;   // 現在姿勢 = 最新キーフレーム姿勢
            rebuild_local_map();
            return true;
        }

        // キーフレームk のスキャンを、cの周辺キーフレームで作ったサブマップ(c座標系)にICPで合わせる
        bool match_to_submap(int c, int k, Pose2& T_c_k, double& ratio, double& rmse)
        {
            const int h = params_.loop_submap_half;
            VoxelAccumulator acc(params_.voxel_size);
            for(int i = std::max(0, c - h); i <= std::min(k - 1, c + h); i++)
            {
                const Pose2 T_c_i = between(keyframes_[c].pose, keyframes_[i].pose);
                for(const auto& p : keyframes_[i].scan)
                {
                    const Point q = transform_point(T_c_i, p);
                    acc.add(q[0], q[1]);
                }
            }
            Points target = acc.points();
            if(target.size() < 30) return false;

            const Pose2 guess = between(keyframes_[c].pose, keyframes_[k].pose);
            Pose2 est = guess;

            // 粗→密: 対応距離を段階的に狭める
            const double thresholds[3] = {0.8, 0.4, 0.2};
            for(double thr : thresholds)
            {
                Point_to_Point icp(60, 1e-4, thr);
                icp.set_pose(est.x, est.y, est.yaw);
                Points t = target;
                icp.compute(keyframes_[k].scan, t);
                if(icp.inlier_ratio() < 0.1) return false;
                const auto tr = icp.get_translation();
                est = Pose2{tr[0], tr[1], normalize_angle(icp.get_yaw())};
            }

            // 最終評価
            Points t = target;
            KdTree kd(t);
            const double thr = 0.1;
            size_t count = 0;
            double sum = 0.0;
            for(const auto& p : keyframes_[k].scan)
            {
                const Point q = transform_point(est, p);
                Point nearest{0.0f, 0.0f};
                double d2 = 0.0;
                kd.nearest_point(q, &nearest, &d2);
                if(d2 <= thr * thr) { count++; sum += d2; }
            }
            ratio = static_cast<double>(count) / static_cast<double>(keyframes_[k].scan.size());
            rmse = count > 0 ? std::sqrt(sum / count) : std::numeric_limits<double>::infinity();

            const Pose2 shift = between(guess, est);
            if(ratio < params_.loop_min_inlier_ratio || rmse > params_.loop_max_rmse) return false;
            if(std::hypot(shift.x, shift.y) > params_.loop_max_shift_xy || std::abs(shift.yaw) > params_.loop_max_shift_yaw) return false;

            T_c_k = est;
            return true;
        }
    };
}

#endif
