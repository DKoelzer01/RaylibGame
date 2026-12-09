#include "cmaes.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

namespace {
void MatVec(const std::vector<std::vector<double>>& m, const std::vector<double>& v, std::vector<double>& out) {
    for (size_t i = 0; i < m.size(); ++i) {
        double s = 0.0;
        for (size_t j = 0; j < v.size(); ++j) s += m[i][j] * v[j];
        out[i] = s;
    }
}

void MatMul(const std::vector<std::vector<double>>& a, const std::vector<std::vector<double>>& b, std::vector<std::vector<double>>& out) {
    for (size_t i = 0; i < a.size(); ++i) {
        for (size_t j = 0; j < b[0].size(); ++j) {
            double s = 0.0;
            for (size_t k = 0; k < b.size(); ++k) s += a[i][k] * b[k][j];
            out[i][j] = s;
        }
    }
}

void EigenDecompose(std::vector<std::vector<double>> C, std::vector<std::vector<double>>& B, std::vector<double>& D) {
    const size_t n = C.size();
    B.assign(n, std::vector<double>(n, 0.0));
    for (size_t i = 0; i < n; ++i) B[i][i] = 1.0;
    D.assign(n, 1.0);

    for (int sweep = 0; sweep < 50; ++sweep) {
        double off = 0.0;
        for (size_t i = 0; i < n; ++i)
            for (size_t j = i + 1; j < n; ++j) off += std::fabs(C[i][j]);
        if (off < 1e-30) break;

        for (size_t i = 0; i < n; ++i) {
            for (size_t j = i + 1; j < n; ++j) {
                double t = 0.5 * std::atan2(2.0 * C[i][j], C[j][j] - C[i][i]);
                double cosT = std::cos(t), sinT = std::sin(t);
                std::vector<std::vector<double>> J(n, std::vector<double>(n, 0.0));
                for (size_t k = 0; k < n; ++k) J[k][k] = 1.0;
                J[i][i] = J[j][j] = cosT;
                J[i][j] = sinT;
                J[j][i] = -sinT;

                std::vector<std::vector<double>> JT(n, std::vector<double>(n, 0.0));
                for (size_t r = 0; r < n; ++r)
                    for (size_t c = 0; c < n; ++c) JT[r][c] = J[c][r];

                std::vector<std::vector<double>> CJ(n, std::vector<double>(n, 0.0));
                MatMul(C, J, CJ);
                MatMul(JT, CJ, C);
                std::vector<std::vector<double>> BJ(n, std::vector<double>(n, 0.0)); // MatMul must not alias its output
                MatMul(B, J, BJ);
                B = BJ;
            }
        }
    }

    for (size_t i = 0; i < n; ++i) D[i] = std::sqrt(std::max(C[i][i], 1e-20));
}
}
CmaEs::CmaEs(const std::vector<double>& mean, double sigma, int lambda, uint32_t seed)
    : mean_(mean), pc_(mean.size(), 0.0), ps_(mean.size(), 0.0), D_(mean.size(), 1.0),
      C_(mean.size(), std::vector<double>(mean.size(), 0.0)), B_(mean.size(), std::vector<double>(mean.size(), 0.0)),
      sigma_(sigma), rng_(seed), gen_(0), haveSecond_(false), second_(0.0) {
    for (size_t i = 0; i < mean_.size(); ++i) {
        C_[i][i] = 1.0;
        B_[i][i] = 1.0;
    }

    const int n = Dim();
    const int requestedLambda = lambda <= 0 ? 4 + static_cast<int>(3.0 * std::log(static_cast<double>(n))) : lambda;
    lambda_ = requestedLambda;
    const int mu = lambda_ / 2;
    w_.assign(mu, 0.0);
    double wSum = 0.0;
    for (int i = 0; i < mu; ++i) {
        w_[i] = std::log(mu + 0.5) - std::log(i + 1);
        wSum += w_[i];
    }
    for (int i = 0; i < mu; ++i) w_[i] /= wSum;

    double w2Sum = 0.0;
    for (double w : w_) w2Sum += w * w;
    mueff_ = 1.0 / w2Sum;
    const double dn = static_cast<double>(n);
    cc_ = (4.0 + mueff_ / dn) / (dn + 4.0 + 2.0 * mueff_ / dn);
    cs_ = (mueff_ + 2.0) / (dn + mueff_ + 5.0);
    c1_ = 2.0 / ((dn + 1.3) * (dn + 1.3) + mueff_);
    cmu_ = std::min(1.0 - c1_, 2.0 * (mueff_ - 2.0 + 1.0 / mueff_) / ((dn + 2.0) * (dn + 2.0) + mueff_));
    damps_ = 1.0 + 2.0 * std::max(0.0, std::sqrt((mueff_ - 1.0) / (dn + 1.0)) - 1.0) + cs_;
    chiN_ = std::sqrt(dn) * (1.0 - 1.0 / (4.0 * dn) + 1.0 / (21.0 * dn * dn));

    y_.assign(lambda_, std::vector<double>(n, 0.0));
}

int CmaEs::Dim() const { return static_cast<int>(mean_.size()); }
int CmaEs::Lambda() const { return lambda_; }
int CmaEs::Generation() const { return gen_; }
const std::vector<double>& CmaEs::Mean() const { return mean_; }
double CmaEs::Sigma() const { return sigma_; }

std::vector<std::vector<double>> CmaEs::Ask() {
    const int n = Dim();
    std::vector<std::vector<double>> x(lambda_);
    for (int k = 0; k < lambda_; ++k) {
        std::vector<double> z(n, 0.0);
        int i = 0;
        while (i < n) {
            if (haveSecond_) {
                z[i++] = second_;
                haveSecond_ = false;
                continue;
            }
            double u1 = (rng_() + 0.5) / 4294967296.0;
            double u2 = (rng_() + 0.5) / 4294967296.0;
            double radius = std::sqrt(-2.0 * std::log(u1));
            double angle = 2.0 * 3.14159265358979323846 * u2;
            z[i++] = radius * std::cos(angle);
            if (i < n) {
                z[i++] = radius * std::sin(angle);
                haveSecond_ = true;
                second_ = z[i - 1];
            }
        }
        std::vector<double> y(n, 0.0);
        for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (int j = 0; j < n; ++j) s += B_[i][j] * D_[j] * z[j];
            y[i] = s;
        }
        y_[k] = y;
        x[k].assign(n, 0.0);
        for (int i = 0; i < n; ++i) x[k][i] = mean_[i] + sigma_ * y[i];
    }
    return x;
}
void CmaEs::Tell(const std::vector<double>& cost) {
    const int n = Dim();
    std::vector<int> indices(lambda_);
    std::iota(indices.begin(), indices.end(), 0);
    std::stable_sort(indices.begin(), indices.end(), [&](int a, int b) { return cost[a] < cost[b]; });

    std::vector<double> ymean(n, 0.0);
    for (int i = 0; i < lambda_ / 2; ++i) {
        const std::vector<double>& y = y_[indices[i]];
        for (int j = 0; j < n; ++j) ymean[j] += w_[i] * y[j];
    }

    for (int i = 0; i < n; ++i) mean_[i] += sigma_ * ymean[i];

    std::vector<double> t(n, 0.0);
    std::vector<double> bt(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += B_[j][i] * ymean[j];
        bt[i] = s;
    }
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += B_[i][j] * (bt[j] / D_[j]);
        t[i] = s;
    }

    for (int i = 0; i < n; ++i) ps_[i] = (1.0 - cs_) * ps_[i] + std::sqrt(cs_ * (2.0 - cs_) * mueff_) * t[i];
    ++gen_;
    double psNorm = 0.0;
    for (double p : ps_) psNorm += p * p;
    psNorm = std::sqrt(psNorm);
    const double hsig = (psNorm / std::sqrt(1.0 - std::pow(1.0 - cs_, 2.0 * gen_)) / chiN_ < 1.4 + 2.0 / (n + 1.0)) ? 1.0 : 0.0;

    for (int i = 0; i < n; ++i) pc_[i] = (1.0 - cc_) * pc_[i] + hsig * std::sqrt(cc_ * (2.0 - cc_) * mueff_) * ymean[i];

    std::vector<std::vector<double>> rankOne(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) rankOne[i][j] = pc_[i] * pc_[j];

    std::vector<std::vector<double>> rankMu(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < lambda_ / 2; ++i) {
        const std::vector<double>& y = y_[indices[i]];
        for (int a = 0; a < n; ++a)
            for (int b = 0; b < n; ++b) rankMu[a][b] += w_[i] * y[a] * y[b];
    }

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            C_[i][j] = (1.0 - c1_ - cmu_) * C_[i][j]
                + c1_ * (rankOne[i][j] + (1.0 - hsig) * cc_ * (2.0 - cc_) * C_[i][j])
                + cmu_ * rankMu[i][j];
        }
    }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            double avg = 0.5 * (C_[i][j] + C_[j][i]);
            C_[i][j] = C_[j][i] = avg;
        }

    sigma_ *= std::exp((cs_ / damps_) * (psNorm / chiN_ - 1.0));
    sigma_ = std::min(std::max(sigma_, 1e-12), 1e6);

    EigenDecompose(C_, B_, D_);
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(Cmaes, Sphere) {
    const std::vector<double> mean{3, -2, 1, 4, -3};
    CmaEs cmaes(mean, 1.0, 0, 7);
    for (int g = 0; g < 200; ++g) {
        const auto candidates = cmaes.Ask();
        std::vector<double> cost(candidates.size());
        for (size_t k = 0; k < candidates.size(); ++k) {
            double sum = 0.0;
            for (double x : candidates[k]) sum += x * x;
            cost[k] = sum;
        }
        cmaes.Tell(cost);
    }
    double norm = 0.0;
    for (double x : cmaes.Mean()) norm += x * x;
    EXPECT_LT(norm, 1e-6);
}

TEST(Cmaes, IllConditioned) {
    const std::vector<double> mean(5, 0.0);
    CmaEs cmaes(mean, 0.5, 0, 3);
    for (int g = 0; g < 1500; ++g) {
        const auto candidates = cmaes.Ask();
        std::vector<double> cost(candidates.size());
        for (size_t k = 0; k < candidates.size(); ++k) {
            double sum = 0.0;
            for (size_t i = 0; i < candidates[k].size(); ++i)
                sum += std::pow(1000.0, static_cast<double>(i) / 4.0) * std::pow(candidates[k][i] - 1.0, 2);
            cost[k] = sum;
        }
        cmaes.Tell(cost);
    }
    for (int i = 0; i < 5; ++i) EXPECT_NEAR(cmaes.Mean()[i], 1.0, 1e-2);
}

TEST(Cmaes, Deterministic) {
    auto run = [](uint32_t seed) {
        CmaEs cmaes(std::vector<double>(5, 0.0), 1.0, 0, seed);
        for (int g = 0; g < 20; ++g) {
            const auto candidates = cmaes.Ask();
            std::vector<double> cost(candidates.size());
            for (size_t k = 0; k < candidates.size(); ++k) {
                double sum = 0.0;
                for (double x : candidates[k]) sum += x * x;
                cost[k] = sum;
            }
            cmaes.Tell(cost);
        }
        return cmaes.Mean();
    };
    const auto a = run(7), b = run(7), c = run(8);
    EXPECT_EQ(a, b);
    EXPECT_NE(a, c);
}
#endif
