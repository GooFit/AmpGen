#pragma once

#if USE_ROOT
#include <TRandom3.h>
#else
#include <random>
#endif

#include "AmpGen/MsgService.h"

namespace AmpGen {
  // wrapper class around random

  class Random {
  public:
    Random(const unsigned long seed = 0) : m_engine(seed) {}
#if USE_ROOT
    TRandom3 m_engine;
#else
    std::mt19937 m_engine;
#endif

    void setSeed(const unsigned long seed) {
#if USE_ROOT
      m_engine.SetSeed(seed);
#else
      m_engine = std::mt19937{seed};
#endif
    }
  };

  class UniformDistribution {
  public:
    UniformDistribution(double min = 0, double max = 1)
        :
#if USE_ROOT
          m_min(min), m_max(max)
#else
          m_dist(min, max)
#endif
    {};
    double operator()(Random &engine) const {
#if USE_ROOT
      return engine.m_engine.Uniform(m_min, m_max);
#else
      return m_dist(engine.m_engine);
#endif
    }
#if USE_ROOT
    double m_min;
    double m_max;
#else
    mutable std::uniform_real_distribution<double> m_dist;
#endif
  };

  class ExponentialDistribution {
  public:
    ExponentialDistribution(double tau)
        :
#if USE_ROOT
          m_tau(tau)
#else
          m_dist(1. / tau)
#endif
    {};
    double operator()(Random &engine) {
#if USE_ROOT
      return engine.m_engine.Exp(m_tau);
#else
      return m_dist(engine.m_engine);
#endif
    }
#if USE_ROOT
    double m_tau;
#else
    std::exponential_distribution<double> m_dist;
#endif
  };

  class GaussianDistribution {
  public:
    GaussianDistribution(double mean = 0, double sigma = 1)
        :
#if USE_ROOT
          m_mean(mean), m_sigma(sigma)
#else
          m_dist(mean, sigma)
#endif
    {};
    double operator()(Random &engine) const {
#if USE_ROOT
      return engine.m_engine.Gaus(m_mean, m_sigma);
#else
      return m_dist(engine.m_engine);
#endif
    }
#if USE_ROOT
    double m_mean;
    double m_sigma;
#else
    mutable std::normal_distribution<double> m_dist;
#endif
  };

  class PoissonDistribution {
  public:
    PoissonDistribution(double mean)
        :
#if USE_ROOT
          m_mean(mean)
#else
          m_dist(mean)
#endif
    {};
    int operator()(Random &engine) const {
#if USE_ROOT
      return engine.m_engine.Poisson(m_mean);
#else
      return m_dist(engine.m_engine);
#endif
    }
#if USE_ROOT
    double m_mean;
#else
    mutable std::poisson_distribution<int> m_dist;
#endif
  };

  /// Generate points randomly on a sphere
  class SphericalDistribution {
  public:
    SphericalDistribution() {};

    std::tuple<double, double, double> operator()(Random &engine) const {
#if USE_ROOT
      double px, py, pz;
      engine.m_engine.Sphere(px, py, pz, 1);
      return {px, py, pz};
#else
      auto cZ = 2 * m_dist(engine.m_engine) - 1;
      auto sZ = std::sqrt(1 - cZ * cZ);
      auto phi = 2 * M_PI * m_dist(engine.m_engine);
      return std::tuple<double, double, double>{sZ * cos(phi), sZ * sin(phi), cZ};
#endif
    }
#if !USE_ROOT 
    mutable std::uniform_real_distribution<double> m_dist{0, 1};
#endif
  };
}
