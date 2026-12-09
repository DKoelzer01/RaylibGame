#ifndef CMAES_H
#define CMAES_H

#include <cstdint>
#include <random>
#include <vector>

class CmaEs {
public:
    // mean: start point (dim = size); sigma: initial step; lambda <= 0 means 4 + int(3*ln(dim)); seed: all randomness.
    CmaEs(const std::vector<double>& mean, double sigma, int lambda, uint32_t seed);
    int Dim() const; int Lambda() const; int Generation() const;
    std::vector<std::vector<double>> Ask();      // Lambda() candidates x = mean + sigma*B*(D.*z)
    void Tell(const std::vector<double>& cost);  // cost[k] for candidate k of the last Ask (lower is better)
    const std::vector<double>& Mean() const; double Sigma() const;
private:
    std::vector<double> mean_, pc_, ps_, D_;
    std::vector<std::vector<double>> C_, B_, y_;
    double sigma_, mueff_, cc_, cs_, c1_, cmu_, damps_, chiN_;
    std::vector<double> w_;
    std::mt19937 rng_;
    int gen_;
    int lambda_;
    bool haveSecond_;
    double second_;
};

#endif
