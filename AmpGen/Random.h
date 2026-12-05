#pragma once

#include <cmath>
#include <random>
#include <tuple>

#if USE_ROOT
#include <TRandom3.h>
#endif

#include "AmpGen/MsgService.h"

namespace AmpGen {
  // wrapper class around random

  class Random {
  public:
    Random(const unsigned long seed = 0, const bool stdEngine = false)
        :
#if USE_ROOT
          m_engine(seed), m_std(stdEngine), m_stdEngine(seed)
#else
          m_engine(seed)
#endif
    {}
#if USE_ROOT
    TRandom3 m_engine;
    bool m_std; ///< if true, use the standard library engine instead of TRandom3
    std::mt19937 m_stdEngine;
#else
    std::mt19937 m_engine;
#endif

    void setSeed(const unsigned long seed) {
#if USE_ROOT
      m_engine.SetSeed(seed);
      m_stdEngine = std::mt19937{seed};
#else
      m_engine = std::mt19937{seed};
#endif
    }

    /// true if this engine uses the standard library implementation
    bool useStd() const {
#if USE_ROOT
      return m_std;
#else
      return true;
#endif
    }

    /// the standard library engine, which gives identical results in USE_ROOT and non-USE_ROOT builds
    std::mt19937 &stdEngine() {
#if USE_ROOT
      return m_stdEngine;
#else
      return m_engine;
#endif
    }
  };

  class UniformDistribution {
  public:
    UniformDistribution(double min = 0, double max = 1) : m_min(min), m_max(max), m_dist(min, max) {}
    double operator()(Random &engine) const {
#if USE_ROOT
      if(!engine.useStd()) return engine.m_engine.Uniform(m_min, m_max);
#endif
      return m_dist(engine.stdEngine());
    }
    double m_min;
    double m_max;
    mutable std::uniform_real_distribution<double> m_dist;
  };

  class ExponentialDistribution {
  public:
    ExponentialDistribution(double tau) : m_tau(tau), m_dist(1. / tau) {}
    double operator()(Random &engine) {
#if USE_ROOT
      if(!engine.useStd()) return engine.m_engine.Exp(m_tau);
#endif
      return m_dist(engine.stdEngine());
    }
    double m_tau;
    std::exponential_distribution<double> m_dist;
  };

  class GaussianDistribution {
  public:
    GaussianDistribution(double mean = 0, double sigma = 1) : m_mean(mean), m_sigma(sigma), m_dist(mean, sigma) {}
    double operator()(Random &engine) const {
#if USE_ROOT
      if(!engine.useStd()) return engine.m_engine.Gaus(m_mean, m_sigma);
#endif
      return m_dist(engine.stdEngine());
    }
    double m_mean;
    double m_sigma;
    mutable std::normal_distribution<double> m_dist;
  };

  class PoissonDistribution {
  public:
    PoissonDistribution(double mean) : m_mean(mean), m_dist(mean) {}
    int operator()(Random &engine) const {
#if USE_ROOT
      if(!engine.useStd()) return engine.m_engine.Poisson(m_mean);
#endif
      return m_dist(engine.stdEngine());
    }
    double m_mean;
    mutable std::poisson_distribution<int> m_dist;
  };

  /// Generate points randomly on a sphere
  class SphericalDistribution {
  public:
    SphericalDistribution() {}

    std::tuple<double, double, double> operator()(Random &engine) const {
#if USE_ROOT
      if(!engine.useStd()) {
        double px, py, pz;
        engine.m_engine.Sphere(px, py, pz, 1);
        return {px, py, pz};
      }
#endif
      auto cZ = 2 * m_dist(engine.stdEngine()) - 1;
      auto sZ = std::sqrt(1 - cZ * cZ);
      auto phi = 2 * M_PI * m_dist(engine.stdEngine());
      return std::tuple<double, double, double>{sZ * cos(phi), sZ * sin(phi), cZ};
    }
    mutable std::uniform_real_distribution<double> m_dist{0, 1};
  };
}
