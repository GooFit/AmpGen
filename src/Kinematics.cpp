#include "AmpGen/Kinematics.h"

#include <cmath>

#include "AmpGen/Expression.h"
#include "AmpGen/EventList.h"
#include "AmpGen/Event.h"

using namespace AmpGen;

namespace {
  // Minimal ROOT-free vector helpers, matching TLorentzVector/TVector3 semantics
  using Vec4 = std::array<double, 4>; // px, py, pz, E
  struct Vec3 {
    double x, y, z;
  };

  Vec4 p4FromEvent(const Event &evt, const unsigned &ref) { return {evt[4 * ref + 0], evt[4 * ref + 1], evt[4 * ref + 2], evt[4 * ref + 3]}; }

  Vec4 p4FromEvent(const Event &evt, const std::vector<unsigned> &ref) {
    Vec4 rt{0, 0, 0, 0};
    for(auto &r : ref)
      for(unsigned k = 0; k != 4; ++k) rt[k] += evt[4 * r + k];
    return rt;
  }

  Vec4 add(const Vec4 &a, const Vec4 &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]}; }
  double dot(const Vec4 &a, const Vec4 &b) { return a[3] * b[3] - a[0] * b[0] - a[1] * b[1] - a[2] * b[2]; }

  /// space-like dot product in the rest frame of pX, as in dotProduct(TLorentzVector, ...)
  double dotProductRest(const Vec4 &p1, const Vec4 &p2, const Vec4 &pX) { return -dot(p1, p2) + dot(p1, pX) * dot(p2, pX) / dot(pX, pX); }

  Vec3 vect(const Vec4 &p) { return {p[0], p[1], p[2]}; }
  Vec3 add(const Vec3 &a, const Vec3 &b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
  Vec3 cross(const Vec3 &a, const Vec3 &b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
  double dot3(const Vec3 &a, const Vec3 &b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
  double mag(const Vec3 &a) { return std::sqrt(dot3(a, a)); }
  Vec3 unit(const Vec3 &a) { return {a.x / mag(a), a.y / mag(a), a.z / mag(a)}; }

  /// Lorentz boost with velocity beta = (bx, by, bz), matching TLorentzVector::Boost
  void boost(Vec4 &p, const double &bx, const double &by, const double &bz) {
    double b2 = bx * bx + by * by + bz * bz;
    double gamma = 1. / std::sqrt(1. - b2);
    double bp = bx * p[0] + by * p[1] + bz * p[2];
    double gamma2 = b2 > 0 ? (gamma - 1.) / b2 : 0.;
    double e = p[3];
    p[0] += gamma2 * bp * bx + gamma * bx * e;
    p[1] += gamma2 * bp * by + gamma * by * e;
    p[2] += gamma2 * bp * bz + gamma * bz * e;
    p[3] = gamma * (e + bp);
  }

  /// boost into the rest frame of pRef, as in p.Boost(-pRef.BoostVector())
  void boostToRestFrame(Vec4 &p, const Vec4 &pRef) { boost(p, -pRef[0] / pRef[3], -pRef[1] / pRef[3], -pRef[2] / pRef[3]); }
} // namespace

MomentumTransfer::MomentumTransfer(const std::vector<unsigned> &_p1, const std::vector<unsigned> &_p2) : p1(_p1), p2(_p2) {
  for(auto &p : p1) s.push_back(p);
  for(auto &p : p2) s.push_back(p);
}

double MomentumTransfer::operator()(const Event &evt) const {
  double s0 = evt.s(s);
  double s1 = evt.s(p1);
  double s2 = evt.s(p2);
  return sqrt(MomentumTransfer::Q2(s0, s1, s2));
}
double MomentumTransfer::Q2(const double &s, const double &s1, const double &s2) const { return s / 4. - (s1 + s2) / 2. + (s1 - s2) * (s1 - s2) / (4 * s); }

HelicityCosine::HelicityCosine(const std::vector<unsigned> &p1, const std::vector<unsigned> &p2, const std::vector<unsigned> &pR) : _i(p1), _j(p2), _pR(pR) {}

HelicityCosine::HelicityCosine(const unsigned &i, const unsigned &j, const std::vector<unsigned> &pR) : _i(1, i), _j(1, j), _pR(pR) {}

double HelicityCosine::operator()(std::vector<Event>::iterator evt) const { return (*this)(*evt); }
double HelicityCosine::operator()(const Event &evt) const {
  auto PR = p4FromEvent(evt, _pR);
  auto pi = p4FromEvent(evt, _i);
  auto pj = p4FromEvent(evt, _j);
  return dotProductRest(pi, pj, PR) / sqrt(dotProductRest(pi, pi, PR) * dotProductRest(pj, pj, PR));
}

double AmpGen::acoplanarity(const Event &evt) {
  auto p0 = p4FromEvent(evt, 0);
  auto p1 = p4FromEvent(evt, 1);
  auto p2 = p4FromEvent(evt, 2);
  auto p3 = p4FromEvent(evt, 3);
  auto pD = add(add(p0, p1), add(p2, p3));
  boostToRestFrame(p0, pD);
  boostToRestFrame(p1, pD);
  boostToRestFrame(p2, pD);
  boostToRestFrame(p3, pD);
  auto t1 = unit(cross(vect(p0), vect(p1)));
  auto t2 = unit(cross(vect(p2), vect(p3)));
  return acos(dot3(t1, t2));
}

double AmpGen::PHI(const Event &evt) { return phi(evt, 0, 1, 3, 2); }

double AmpGen::phi(const Event &evt, int i, int j, int k, int w) {
  auto pA_4vec = p4FromEvent(evt, i);
  auto pB_4vec = p4FromEvent(evt, j);
  auto pC_4vec = p4FromEvent(evt, k);
  auto pD_4vec = p4FromEvent(evt, w);
  auto pM = add(add(pA_4vec, pB_4vec), add(pC_4vec, pD_4vec));
  boostToRestFrame(pA_4vec, pM);
  boostToRestFrame(pB_4vec, pM);
  boostToRestFrame(pC_4vec, pM);
  boostToRestFrame(pD_4vec, pM);
  auto pA = vect(pA_4vec);
  auto pB = vect(pB_4vec);
  auto pC = vect(pC_4vec);
  auto pD = vect(pD_4vec);
  auto n1 = unit(cross(pA, pB));
  auto n2 = unit(cross(pC, pD));

  double cosPhi = dot3(n1, n2);
  double sinPhi = dot3(pD, n1) / mag(cross(pD, unit(add(pA, pB))));
  return std::atan2(sinPhi, cosPhi);
}

void AmpGen::boost(Event &evt, const std::tuple<double, double, double> &n, const double &v) {
  double gamma = 1. / sqrt(1 - v * v);
  auto &[nx, ny, nz] = n;
  double norm = sqrt(nx * nx + ny * ny + nz * nz);

  for(unsigned i = 0; i < evt.size() / 4; ++i) {
    double nv = evt[4 * i] * nx + evt[4 * i + 1] * ny + evt[4 * i + 2] * nz;
    evt[4 * i + 0] += ((gamma - 1) * nv / norm + gamma * evt[4 * i + 3] * v) * nx / norm;
    evt[4 * i + 1] += ((gamma - 1) * nv / norm + gamma * evt[4 * i + 3] * v) * ny / norm;
    evt[4 * i + 2] += ((gamma - 1) * nv / norm + gamma * evt[4 * i + 3] * v) * nz / norm;
    evt[4 * i + 3] = gamma * (evt[4 * i + 3] + v * nv / norm);
  }
}

void AmpGen::rotate(Event &evt, const std::tuple<double, double, double> &n, const double &v) {
  auto &[nx, ny, nz] = n;
  double cv = cos(v);
  double sv = sin(v);
  double norm = sqrt(nx * nx + ny * ny + nz * nz);
  for(unsigned i = 0; i < evt.size() / 4; ++i) {
    double ix = evt[4 * i + 0];
    double iy = evt[4 * i + 1];
    double iz = evt[4 * i + 2];
    double k = (1 - cv) * (ix * nx + iy * ny + iz * nz);
    evt[4 * i + 0] = cv * ix + sv * (iz * ny - iy * nz) / norm + k * nx / (norm * norm);
    evt[4 * i + 1] = cv * iy + sv * (ix * nz - iz * nx) / norm + k * ny / (norm * norm);
    evt[4 * i + 2] = cv * iz + sv * (iy * nx - ix * ny) / norm + k * nz / (norm * norm);
  }
}


