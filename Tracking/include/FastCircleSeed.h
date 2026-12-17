#ifndef FAST_CIRCLE_FIT_H
#define FAST_CIRCLE_FIT_H

#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <numeric>
#include <vector>

#include "utils.h"

/*
 * Generic version of the CMS FastCircleFit.
 * Fits a circle to a set of weighted 2D hits using the method
 * described by Strandlie & Frühwirth (NIM A488 (2002)).
 *
 * This class is also used to pre-fit the hits in order to provide a
 * reliable initialization of position and momentum when the GenFit
 * fitter is invoked. In particular, the GenFit initialization is obtained
 * by computing the PCA with respect to a chosen reference point
 * (e.g. the production vertex of the tracks), and extracting the corresponding
 * momentum at that point (see GenfitTrack.cpp).
 */
class FastCircleFit {

public:
  FastCircleFit(const std::vector<Point2D_xy>& points) {
    size_t N = points.size();
    std::vector<double> x(N), y(N), z(N), w(N);
    calculate(points, x, y, z, w);
  }

  Point2D_xy closestPointTo(const Point2D_xy& hit) const {
    // vector from circle center to hit
    double ux = hit.x - x0_;
    double uy = hit.y - y0_;

    double r = std::sqrt(ux * ux + uy * uy);

    // if the hit is exactly at the center (degenerate)
    if (r == 0) {
      // return arbitrary point on the circle
      return Point2D_xy{x0_ + rho_, y0_};
    }

    double scale = rho_ / r;

    // closest point on circle
    return Point2D_xy{x0_ + scale * ux, y0_ + scale * uy};
  }

  // Unit tangent to the circle at pca, oriented along the direction of motion. The direction is
  // the sign of the net angle turned around the circle center along the ordered hits
  // (counterclockwise for a positive angle): taking it from the whole sequence, and not from a
  // single hit, makes it robust against a misplaced hit at the start of the sequence.
  Point2D_xy tangentAtPCA(const Point2D_xy& pca, const std::vector<Point2D_xy>& orderedHits) const {

    double turnedAngle = 0.;
    for (std::size_t i = 1; i < orderedHits.size(); ++i) {
      const double ax = orderedHits[i - 1].x - x0_, ay = orderedHits[i - 1].y - y0_;
      const double bx = orderedHits[i].x - x0_, by = orderedHits[i].y - y0_;
      turnedAngle += std::atan2(ax * by - ay * bx, ax * bx + ay * by);
    }

    Point2D_xy tangent;

    double dx = pca.x - x0_;
    double dy = pca.y - y0_;

    if (turnedAngle > 0.) {

      tangent.x = -dy;
      tangent.y = dx;
    } else {

      tangent.x = dy;
      tangent.y = -dx;
    }

    double norm = std::sqrt(tangent.x * tangent.x + tangent.y * tangent.y);
    if (norm > 0) {
      tangent.x /= norm;
      tangent.y /= norm;
    }

    return tangent;
  }

  double x0() const { return x0_; }
  double y0() const { return y0_; }
  double rho() const { return rho_; }
  double chi2() const { return chi2_; }

private:
  template <typename C>
  void calculate(const std::vector<Point2D_xy>& pts, C& x, C& y, C& z, C& weight) {
    const size_t N = pts.size();

    // Transform input points
    for (size_t i = 0; i < N; ++i) {
      x[i] = pts[i].x;
      y[i] = pts[i].y;
      z[i] = pts[i].x * pts[i].x + pts[i].y * pts[i].y; // artificial third coordinate

      double r2 = x[i] * x[i] + y[i] * y[i];
      weight[i] = 1.0f / (r2);
    }

    double totalWeight = std::accumulate(weight.begin(), weight.end(), 0.0f);
    double invTotWeight = 1.0f / totalWeight;

    // Weighted mean in (x, y, z)
    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    for (size_t i = 0; i < N; ++i) {
      mean[0] += weight[i] * x[i];
      mean[1] += weight[i] * y[i];
      mean[2] += weight[i] * z[i];
    }
    mean *= invTotWeight;

    // Build covariance matrix
    Eigen::Matrix3d A = Eigen::Matrix3d::Zero();
    for (size_t i = 0; i < N; ++i) {
      double dx = x[i] - mean[0];
      double dy = y[i] - mean[1];
      double dz = z[i] - mean[2];
      double w = weight[i];

      A(0, 0) += w * dx * dx;
      A(1, 0) += w * dy * dx;
      A(1, 1) += w * dy * dy;
      A(2, 0) += w * dz * dx;
      A(2, 1) += w * dz * dy;
      A(2, 2) += w * dz * dz;
    }
    A *= 1.0f / double(N);

    // Eigenvalue decomposition
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eigen(A);
    Eigen::Vector3d n = eigen.eigenvectors().col(0); // smallest eigenvalue

    // Plane: n•(x,y,z) + c = 0
    double c = -(n[0] * mean[0] + n[1] * mean[1] + n[2] * mean[2]);

    // Extract circle parameters
    double tmp = 0.5 / n[2];
    x0_ = -n[0] * tmp;
    y0_ = -n[1] * tmp;

    double rho2 = (1 - n[2] * n[2] - 4 * c * n[2]) * tmp * tmp;
    rho_ = std::sqrt(rho2);

    // Compute chi2-like sum
    double S = 0;
    for (size_t i = 0; i < N; ++i) {
      double res = c + n[0] * x[i] + n[1] * y[i] + n[2] * z[i];
      S += res * res * weight[i];
    }
    chi2_ = S;
  }

  double x0_{0};
  double y0_{0};
  double rho_{0};
  double chi2_{0};
};

#endif // FAST_CIRCLE_FIT_H
