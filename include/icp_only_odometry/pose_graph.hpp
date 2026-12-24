#ifndef TRIA_LOCALIZATION_POSE_GRAPH_HPP_
#define TRIA_LOCALIZATION_POSE_GRAPH_HPP_

#include <algorithm>
#include <cmath>
#include <vector>

namespace tria_localization
{
    /// SE(2)の姿勢 (ROS非依存)
    struct Pose2
    {
        double x = 0.0, y = 0.0, yaw = 0.0;
    };

    inline double normalize_angle(double a)
    {
        while(a >  M_PI) a -= 2.0 * M_PI;
        while(a < -M_PI) a += 2.0 * M_PI;
        return a;
    }

    /// a ∘ b : 「aの座標系で表したb」をworld座標系の姿勢にする
    inline Pose2 compose(const Pose2& a, const Pose2& b)
    {
        const double c = std::cos(a.yaw), s = std::sin(a.yaw);
        return Pose2{a.x + c * b.x - s * b.y, a.y + s * b.x + c * b.y, normalize_angle(a.yaw + b.yaw)};
    }

    inline Pose2 inverse(const Pose2& a)
    {
        const double c = std::cos(a.yaw), s = std::sin(a.yaw);
        return Pose2{-(c * a.x + s * a.y), -(-s * a.x + c * a.y), normalize_angle(-a.yaw)};
    }

    /// aから見たbの相対姿勢 (inverse(a) ∘ b)
    inline Pose2 between(const Pose2& a, const Pose2& b)
    {
        return compose(inverse(a), b);
    }

    /// 相対姿勢の拘束 (from → to)。meas = between(pose_from, pose_to) を観測値とする
    struct PoseEdge
    {
        int from = 0, to = 0;
        Pose2 meas;
        double w_xy = 100.0;    // 情報行列(対角)の並進成分  = 1/σ²
        double w_yaw = 400.0;   // 情報行列(対角)の回転成分
        bool robust = false;    // trueならHuberカーネルで外れ値(誤ったループ)の影響を抑える
    };

    /// 2Dポーズグラフ最適化 (Levenberg-Marquardt, 密行列のCholesky)
    /// ノード数が数百程度までを想定。それ以上になったらEigenのSparseCholeskyやg2o/gtsamに置き換える
    class PoseGraph2D
    {
        public:
        int add_node(const Pose2& p)
        {
            poses_.push_back(p);
            return static_cast<int>(poses_.size()) - 1;
        }

        void add_edge(const PoseEdge& e) { edges_.push_back(e); }

        const std::vector<Pose2>& poses() const { return poses_; }
        std::vector<Pose2>& poses() { return poses_; }
        const std::vector<PoseEdge>& edges() const { return edges_; }
        size_t size() const { return poses_.size(); }

        double huber_delta = 1.0;   // ロバスト化の閾値 (マハラノビス距離)

        /// ノード0を固定して最適化する。コスト最終値を返す(失敗時は負)
        double optimize(int max_iteration = 30, double tolerance = 1e-6)
        {
            const int n = static_cast<int>(poses_.size());
            if(n < 2 || edges_.empty()) return -1.0;
            const int dim = 3 * n;

            std::vector<double> H(static_cast<size_t>(dim) * dim), b(dim), step(dim);
            double lambda = 1e-4;
            double cost = total_cost(poses_);

            for(int iter = 0; iter < max_iteration; iter++)
            {
                build_system(H, b);

                bool improved = false;
                for(int retry = 0; retry < 8; retry++)
                {
                    std::vector<double> A = H;
                    for(int i = 0; i < dim; i++) A[static_cast<size_t>(i) * dim + i] += lambda * (1.0 + H[static_cast<size_t>(i) * dim + i]);
                    for(int i = 0; i < dim; i++) step[i] = -b[i];
                    if(!cholesky_solve(A, dim, step)) { lambda *= 10.0; continue; }

                    std::vector<Pose2> cand = poses_;
                    for(int i = 0; i < n; i++)
                    {
                        cand[i].x += step[3 * i];
                        cand[i].y += step[3 * i + 1];
                        cand[i].yaw = normalize_angle(cand[i].yaw + step[3 * i + 2]);
                    }
                    const double c = total_cost(cand);
                    if(c < cost)
                    {
                        double max_step = 0.0;
                        for(int i = 0; i < dim; i++) max_step = std::max(max_step, std::abs(step[i]));
                        poses_ = cand;
                        cost = c;
                        lambda = std::max(1e-9, lambda * 0.3);
                        improved = true;
                        if(max_step < tolerance) return cost;
                        break;
                    }
                    lambda *= 4.0;
                }
                if(!improved) break;
            }
            return cost;
        }

        private:
        std::vector<Pose2> poses_;
        std::vector<PoseEdge> edges_;

        // 誤差 e = [R_i^T (t_j - t_i) - t_meas ; wrap(yaw_j - yaw_i - yaw_meas)]
        static void error(const Pose2& pi, const Pose2& pj, const PoseEdge& ed, double e[3])
        {
            const double c = std::cos(pi.yaw), s = std::sin(pi.yaw);
            const double dx = pj.x - pi.x, dy = pj.y - pi.y;
            e[0] = c * dx + s * dy - ed.meas.x;
            e[1] = -s * dx + c * dy - ed.meas.y;
            e[2] = normalize_angle(pj.yaw - pi.yaw - ed.meas.yaw);
        }

        // 誤差のマハラノビス距離と、ロバスト重み・コスト
        void robustify(const PoseEdge& ed, const double e[3], double& weight, double& cost) const
        {
            const double chi2 = ed.w_xy * (e[0] * e[0] + e[1] * e[1]) + ed.w_yaw * e[2] * e[2];
            weight = 1.0;
            cost = chi2;
            if(ed.robust)
            {
                const double chi = std::sqrt(chi2);
                if(chi > huber_delta)
                {
                    weight = huber_delta / chi;
                    cost = 2.0 * huber_delta * chi - huber_delta * huber_delta;
                }
            }
        }

        double total_cost(const std::vector<Pose2>& poses) const
        {
            double sum = 0.0;
            for(const auto& ed : edges_)
            {
                double e[3], w, c;
                error(poses[ed.from], poses[ed.to], ed, e);
                robustify(ed, e, w, c);
                sum += c;
            }
            return sum;
        }

        void build_system(std::vector<double>& H, std::vector<double>& b) const
        {
            const int dim = static_cast<int>(poses_.size()) * 3;
            std::fill(H.begin(), H.end(), 0.0);
            std::fill(b.begin(), b.end(), 0.0);

            for(const auto& ed : edges_)
            {
                const Pose2& pi = poses_[ed.from];
                const Pose2& pj = poses_[ed.to];
                double e[3], w, c;
                error(pi, pj, ed, e);
                robustify(ed, e, w, c);

                const double cs = std::cos(pi.yaw), sn = std::sin(pi.yaw);
                const double dx = pj.x - pi.x, dy = pj.y - pi.y;

                // d e / d (x_i, y_i, yaw_i)
                double A[3][3] = {
                    {-cs, -sn, -sn * dx + cs * dy},
                    { sn, -cs, -cs * dx - sn * dy},
                    {0.0, 0.0, -1.0}
                };
                // d e / d (x_j, y_j, yaw_j)
                double B[3][3] = {
                    { cs, sn, 0.0},
                    {-sn, cs, 0.0},
                    {0.0, 0.0, 1.0}
                };

                const double om[3] = {ed.w_xy * w, ed.w_xy * w, ed.w_yaw * w};
                const int oi = 3 * ed.from, oj = 3 * ed.to;

                for(int r = 0; r < 3; r++)
                {
                    for(int k = 0; k < 3; k++)
                    {
                        double hii = 0.0, hij = 0.0, hjj = 0.0;
                        for(int m = 0; m < 3; m++)
                        {
                            hii += A[m][r] * om[m] * A[m][k];
                            hij += A[m][r] * om[m] * B[m][k];
                            hjj += B[m][r] * om[m] * B[m][k];
                        }
                        H[static_cast<size_t>(oi + r) * dim + (oi + k)] += hii;
                        H[static_cast<size_t>(oi + r) * dim + (oj + k)] += hij;
                        H[static_cast<size_t>(oj + k) * dim + (oi + r)] += hij;
                        H[static_cast<size_t>(oj + r) * dim + (oj + k)] += hjj;
                    }
                    double bi = 0.0, bj = 0.0;
                    for(int m = 0; m < 3; m++)
                    {
                        bi += A[m][r] * om[m] * e[m];
                        bj += B[m][r] * om[m] * e[m];
                    }
                    b[oi + r] += bi;
                    b[oj + r] += bj;
                }
            }

            // ノード0を固定(ゲージ自由度の除去)
            for(int k = 0; k < 3; k++)
            {
                for(int i = 0; i < dim; i++)
                {
                    H[static_cast<size_t>(k) * dim + i] = 0.0;
                    H[static_cast<size_t>(i) * dim + k] = 0.0;
                }
                H[static_cast<size_t>(k) * dim + k] = 1.0;
                b[k] = 0.0;
            }
        }

        // A x = rhs をCholesky分解で解く。結果はrhsに上書きされる。Aは破壊される
        static bool cholesky_solve(std::vector<double>& A, int n, std::vector<double>& rhs)
        {
            for(int j = 0; j < n; j++)
            {
                double* Lj = &A[static_cast<size_t>(j) * n];
                double s = Lj[j];
                for(int k = 0; k < j; k++) s -= Lj[k] * Lj[k];
                if(!(s > 1e-12)) return false;
                const double d = std::sqrt(s);
                Lj[j] = d;
                for(int i = j + 1; i < n; i++)
                {
                    double* Li = &A[static_cast<size_t>(i) * n];
                    double t = Li[j];
                    for(int k = 0; k < j; k++) t -= Li[k] * Lj[k];
                    Li[j] = t / d;
                }
            }
            // L y = rhs
            for(int i = 0; i < n; i++)
            {
                const double* Li = &A[static_cast<size_t>(i) * n];
                double t = rhs[i];
                for(int k = 0; k < i; k++) t -= Li[k] * rhs[k];
                rhs[i] = t / Li[i];
            }
            // L^T x = y
            for(int i = n - 1; i >= 0; i--)
            {
                double t = rhs[i];
                for(int k = i + 1; k < n; k++) t -= A[static_cast<size_t>(k) * n + i] * rhs[k];
                rhs[i] = t / A[static_cast<size_t>(i) * n + i];
            }
            return true;
        }
    };
}

#endif
