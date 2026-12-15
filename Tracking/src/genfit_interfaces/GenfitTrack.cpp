/*
 * Copyright (c) 2020-2024 Key4hep-Project.
 *
 * This file is part of Key4hep.
 * See https://key4hep.github.io/key4hep-doc/ for further info.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include "GenfitTrack.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace GenfitInterface {

GenfitTrack::GenfitTrack(const edm4hep::Track& track, const bool skipTrackOrdering,
                         const dd4hep::rec::WireTracker_info_struct* wire_info,
                         const dd4hep::DDSegmentation::BitFieldCoder* decoder,
                         const GenfitInterface::GenfitField* fieldMap)
    : m_originalTrack(track), m_posInit(0., 0., 0.), m_momInit(0., 0., 0.), m_covInit(6), m_edm4hepTrack(),
      m_wireInfo(wire_info), m_dcDecoder(decoder), m_fieldMap(fieldMap)

{

  CheckInitialization();
  OrderHits(track, skipTrackOrdering);
}

GenfitTrack::~GenfitTrack() {}

/**
 * @brief Check if required Genfit components are properly initialized.
 *
 * This method verifies whether the singleton instances of `genfit::FieldManager`
 * and `genfit::MaterialEffects` have been initialized. These components are essential
 * for tracking operations in the Genfit framework.
 *
 * @note This method should be called before performing any tracking-related operations
 * that depend on magnetic field or material effects.
 */
void GenfitTrack::CheckInitialization() {

  if (!genfit::FieldManager::getInstance()->isInitialized()) {
    throw std::runtime_error("Error: FieldManager is not initialized!");
  }

  if (!genfit::MaterialEffects::getInstance()->isInitialized()) {
    throw std::runtime_error("Error: MaterialEffects is not initialized!");
  }
}

/**
 * @brief Orders the tracker hits of a track according to their spatial progression.
 *
 * This method determines a suitable starting point among the track hits,
 * typically the one closest to the interaction region (|r| minimum).
 *
 * All hits are then sorted according to their 3D distance from the chosen
 * starting point, ensuring a consistent ordering along the track trajectory.
 * The ordered hits are stored in the internal MutableTrack object for
 * subsequent processing (e.g. track fitting).
 *
 * @param track The input track whose tracker hits must be reordered.
 * @param skipTrackOrdering If true, skip the track ordering step.
 */
void GenfitTrack::OrderHits(const edm4hep::Track& track, bool skipTrackOrdering) {

  if (skipTrackOrdering) {

    bool first = true;
    for (const auto& hit : track.getTrackerHits()) {

      m_edm4hepTrack.addToTrackerHits(hit);
      auto pos = hit.getPosition();

      if (first) {
        m_firstHitReferencePoint = TVector3(pos.x * dd4hep::mm, pos.y * dd4hep::mm, pos.z * dd4hep::mm);
        first = false;
      }

      m_lastHitReferencePoint = TVector3(pos.x * dd4hep::mm, pos.y * dd4hep::mm, pos.z * dd4hep::mm);
    }
    return;
  }

  const auto hits = track.getTrackerHits();
  std::vector<std::pair<float, std::size_t>> distIndex;

  // Track endpoints in cylindrical radius
  double rMin = std::numeric_limits<double>::max();
  double firstX = 0., firstY = 0., firstZ = 0.;

  // Loop over hits to find the hit with smallest r = sqrt(x^2 + y^2)
  for (const auto& hit : hits) {
    const auto p = hit.getPosition();
    double r = std::hypot(p.x, p.y);

    if (r < rMin) {
      rMin = r;
      firstX = p.x;
      firstY = p.y;
      firstZ = p.z;
    }
  }

  // Compute distances from the chosen starting point
  distIndex.reserve(hits.size());

  for (std::size_t i = 0; i < hits.size(); ++i) {
    const auto p = hits[i].getPosition();
    const float d = std::hypot(p.x - firstX, p.y - firstY, p.z - firstZ);

    distIndex.emplace_back(d, i);
  }

  // Sort hits along the track
  std::ranges::sort(distIndex, {}, &std::pair<float, std::size_t>::first);

  bool first = true;
  for (const auto& [_, idx] : distIndex) {
    const auto& hit = hits[idx];
    auto pos = hit.getPosition();
    m_edm4hepTrack.addToTrackerHits(hit);

    if (first) {
      m_firstHitReferencePoint = TVector3(pos.x * dd4hep::mm, pos.y * dd4hep::mm, pos.z * dd4hep::mm);
      first = false;
    }

    m_lastHitReferencePoint = TVector3(pos.x * dd4hep::mm, pos.y * dd4hep::mm, pos.z * dd4hep::mm);
  }
}

/**
 * @brief Order hits by their 3D distance from the start of the track (copy of OrderHits).
 *
 * The start is the hit with the smallest transverse distance from the reference point; the hits
 * are then sorted by their 3D distance from the start. With the reference point at the origin
 * this is the order of OrderHits.
 *
 * The reference point is the origin, or, for a displaced track (the hit closest to the origin lies
 * outside RadiusForDisplacedTracking, if > 0), that closest hit.
 *
 * @param hitIndices indices of the hits of m_edm4hepTrack to order.
 * @param RadiusForDisplacedTracking radius [cm] of the prompt region; <= 0 treats every track as
 *        prompt (reference point at the origin).
 * @param KeepFirstArc if true, the order is cut to the first arc: it stops at the first full
 *        turn of psi, the angle around the circle fitted to the given hits accumulated along the
 *        order, or where phi_local = |psi| restarts near 0 (sawtooth) before a full turn; the cut
 *        is applied only if it keeps at least 3 hits, and only if the order is geometrically
 *        ordered (mean |dphi| between consecutive hits at most 0.5 rad).
 * @return the same indices ordered by distance from the start.
 */
std::vector<std::size_t> GenfitTrack::OrderByNeighbouringDistance(const std::vector<std::size_t>& hitIndices,
                                                                  double RadiusForDisplacedTracking,
                                                                  bool KeepFirstArc) const {

  const auto hits = m_edm4hepTrack.getTrackerHits();
  const std::size_t N = hitIndices.size();
  if (N < 3) {
    return hitIndices;
  }

  // Reference point [mm]: the origin, or for a displaced track (the hit closest to the origin lies
  // outside RadiusForDisplacedTracking, if > 0) that closest hit
  double refX = 0., refY = 0.;
  double closestDist2 = std::numeric_limits<double>::max();
  std::size_t closestHit = 0;
  for (std::size_t k = 0; k < N; ++k) {
    const auto p = hits[hitIndices[k]].getPosition();
    const double d2 = p.x * p.x + p.y * p.y + p.z * p.z;
    if (d2 < closestDist2) {
      closestDist2 = d2;
      closestHit = k;
    }
  }
  if (RadiusForDisplacedTracking > 0. && std::sqrt(closestDist2) * dd4hep::mm > RadiusForDisplacedTracking) {
    const auto p = hits[hitIndices[closestHit]].getPosition();
    refX = p.x;
    refY = p.y;
  }

  // Start: the hit with the smallest transverse distance from the reference point
  double rMin = std::numeric_limits<double>::max();
  double firstX = 0., firstY = 0., firstZ = 0.;
  for (const std::size_t idx : hitIndices) {
    const auto p = hits[idx].getPosition();
    const double r = std::hypot(p.x - refX, p.y - refY);
    if (r < rMin) {
      rMin = r;
      firstX = p.x;
      firstY = p.y;
      firstZ = p.z;
    }
  }

  // Sort by the 3D distance from the start
  std::vector<std::pair<float, std::size_t>> distIndex;
  distIndex.reserve(N);
  for (const std::size_t idx : hitIndices) {
    const auto p = hits[idx].getPosition();
    distIndex.emplace_back(std::hypot(p.x - firstX, p.y - firstY, p.z - firstZ), idx);
  }
  std::ranges::sort(distIndex, {}, &std::pair<float, std::size_t>::first);

  std::vector<std::size_t> ordered;
  ordered.reserve(N);
  for (const auto& [_, idx] : distIndex) {
    ordered.push_back(idx);
  }
  // First arc: up to the first full turn of the unwrapped angle psi, or to the sawtooth restart
  // of phi_local = |psi| near 0 before a full turn is accumulated
  if (KeepFirstArc) {
    // Circle fitted to the xy positions of the given hits, for the angle around its center
    std::vector<Point2D_xy> points_arc;
    points_arc.reserve(N);
    for (const std::size_t idx : hitIndices) {
      const auto pos = hits[idx].getPosition();
      points_arc.emplace_back(pos.x, pos.y);
    }
    const FastCircleFit arcCircle(points_arc);
    const double x0 = arcCircle.x0();
    const double y0 = arcCircle.y0();

    // Gate: no cut if the order is not geometrically ordered (mean |dphi| between consecutive
    // hits above 0.5 rad), since the sawtooth would then be meaningless
    double sumStep = 0.;
    for (std::size_t k = 1; k < N; ++k) {
      const auto before = hits[ordered[k - 1]].getPosition();
      const auto after = hits[ordered[k]].getPosition();
      double dphi = std::atan2(after.y - y0, after.x - x0) - std::atan2(before.y - y0, before.x - x0);
      dphi -= 2. * std::numbers::pi * std::round(dphi / (2. * std::numbers::pi)); // wrap to (-pi, pi]
      sumStep += std::abs(dphi);
    }
    const bool geometricallyOrdered = sumStep / static_cast<double>(N - 1) <= 0.5;

    std::size_t wrap = N;
    double psi = 0., peak = 0.;
    auto previous = hits[ordered[0]].getPosition();
    for (std::size_t k = 1; geometricallyOrdered && k < N; ++k) {
      const auto current = hits[ordered[k]].getPosition();
      double dphi = std::atan2(current.y - y0, current.x - x0) - std::atan2(previous.y - y0, previous.x - x0);
      dphi -= 2. * std::numbers::pi * std::round(dphi / (2. * std::numbers::pi)); // wrap to (-pi, pi]
      psi += dphi;
      previous = current;

      if (std::abs(psi) >= 2. * std::numbers::pi) {
        wrap = k;
        break;
      }

      const double phiLocal = std::abs(psi); // |psi| < 2*pi here
      if (k > 1 && peak - phiLocal > std::numbers::pi && phiLocal < std::numbers::pi / 2.) {
        wrap = k;
        break;
      }
      peak = std::max(peak, phiLocal);
    }

    // Only the first arc if it has at least 3 hits, all the hits otherwise
    if (wrap < N && wrap >= 3) {
      ordered.resize(wrap);
    }
  }

  return ordered;
}

/**
 * @brief Order hits along the trajectory of a spiraling track, by following the track in the
 *        (phi, r) plane around the xy circle center.
 *
 * OrderHits sorts by distance from the innermost hit, which is only valid up to the first
 * turning point: for a looper the hits of later turns interleave in distance. Here a circle is
 * fitted to the xy positions of the given hits, and each hit gets its angle phi and radius r
 * around the circle center. In this plane the trajectory is a continuous curve: along one turn r
 * changes slowly (the center of each turn drifts as the track loses energy), and phi advances
 * by about one degree per hit. The order follows that curve:
 *   1. it starts at the anchor, the hit closest to the reference point (3D distance);
 *   2. the rotation sense is the one with more hits in the first 0.5 rad after the anchor within
 *      15 mm of its radius (the track leaves the anchor in one sense only); counterclockwise on
 *      a tie;
 *   3. the next hit is the unused one with the smallest positive angular advance, up to 1.75 rad
 *      (about 100 deg, to bridge the gaps between subdetectors), whose radius is within 15 mm of
 *      the radius trend of the current piece of curve (straight line in r against the angle
 *      accumulated along the piece, fitted to its last 20 hits; the mean radius of the piece
 *      while it has fewer than 5 hits);
 *   4. if no hit qualifies, the piece ends and a new piece starts at the unused hit with the
 *      smallest positive angular advance, whatever its radius.
 * After one revolution the curve continues on the hits of the next turn that were left unused,
 * so the turns are not interleaved as long as they are separated in r by more than the hit
 * scatter (about 5 mm in the drift chamber). The order is returned without any check of its
 * quality.
 *
 * Unlike the looper treatment of the fitter, no pT gate is applied: the caller decides to which
 * tracks this ordering applies.
 *
 * The reference point is the origin, or, for a displaced track (the hit closest to the origin lies
 * outside RadiusForDisplacedTracking, if > 0), that closest hit.
 *
 * @param hitIndices indices of the hits of m_edm4hepTrack to order.
 * @param RadiusForDisplacedTracking radius [cm] of the prompt region; <= 0 treats every track as
 *        prompt (reference point at the origin).
 * @param KeepFirstArc if true, the order is cut to the first arc: it stops at the first full
 *        turn of psi, the angle around the circle fitted to the given hits accumulated along the
 *        order, or where phi_local = |psi| restarts near 0 (sawtooth) before a full turn; the cut
 *        is applied only if it keeps at least 3 hits, and only if the order is geometrically
 *        ordered (mean |dphi| between consecutive hits at most 0.5 rad).
 * @return the same indices in trajectory order (the input order only for fewer than 3 hits or a
 *         failed circle fit).
 */
std::vector<std::size_t> GenfitTrack::OrderHitsByTrajectory(const std::vector<std::size_t>& hitIndices,
                                                            double RadiusForDisplacedTracking,
                                                            bool KeepFirstArc) const {

  const auto hits = m_edm4hepTrack.getTrackerHits();
  const std::size_t N = hitIndices.size();
  if (N < 3) {
    return hitIndices;
  }

  // Reference point [mm]: the origin, or for a displaced track (the hit closest to the origin lies
  // outside RadiusForDisplacedTracking, if > 0) that closest hit
  double refX = 0., refY = 0., refZ = 0.;
  double closestDist2 = std::numeric_limits<double>::max();
  std::size_t closestHit = 0;
  for (std::size_t k = 0; k < N; ++k) {
    const auto p = hits[hitIndices[k]].getPosition();
    const double d2 = p.x * p.x + p.y * p.y + p.z * p.z;
    if (d2 < closestDist2) {
      closestDist2 = d2;
      closestHit = k;
    }
  }
  if (RadiusForDisplacedTracking > 0. && std::sqrt(closestDist2) * dd4hep::mm > RadiusForDisplacedTracking) {
    const auto p = hits[hitIndices[closestHit]].getPosition();
    refX = p.x;
    refY = p.y;
    refZ = p.z;
  }

  std::vector<Point2D_xy> points_xy;
  points_xy.reserve(N);
  for (const std::size_t idx : hitIndices) {
    const auto pos = hits[idx].getPosition();
    points_xy.emplace_back(pos.x, pos.y);
  }

  const FastCircleFit circle(points_xy);
  const double rho = circle.rho();
  if (!std::isfinite(rho) || rho <= 0.) {
    return hitIndices;
  }

  // Angle and radius around the circle center, per position k of hitIndices
  const double x0 = circle.x0();
  const double y0 = circle.y0();
  std::vector<double> phi_val(N), r_val(N);
  for (std::size_t k = 0; k < N; ++k) {
    phi_val[k] = std::atan2(points_xy[k].y - y0, points_xy[k].x - x0);
    r_val[k] = std::hypot(points_xy[k].x - x0, points_xy[k].y - y0);
  }

  // Anchor: the start of the trajectory, i.e. the hit closest to the reference point
  std::size_t anchor = 0;
  double bestDist = std::numeric_limits<double>::max();
  for (std::size_t k = 0; k < N; ++k) {
    const auto p = hits[hitIndices[k]].getPosition();
    const double d = std::hypot(p.x - refX, p.y - refY, p.z - refZ);
    if (d < bestDist) {
      bestDist = d;
      anchor = k;
    }
  }

  constexpr double kRTol = 15.0;           // [mm] max distance of a hit from the radius trend
  constexpr double kMaxAdvance = 1.75;     // [rad] max angular step inside a piece of curve
  constexpr double kSenseWindow = 0.5;     // [rad] angular window after the anchor for the sense
  constexpr std::size_t kTrendHits = 20;   // last hits of the piece used for the radius trend
  constexpr std::size_t kMinTrendHits = 5; // below this the trend is the mean radius of the piece

  // Rotation sense: the one with more hits just after the anchor at about its radius
  std::size_t aheadPos = 0;
  std::size_t aheadNeg = 0;
  for (std::size_t k = 0; k < N; ++k) {
    if (k == anchor || std::abs(r_val[k] - r_val[anchor]) > kRTol) {
      continue;
    }
    const double dPhi = phi_val[k] - phi_val[anchor];
    const double dpsi = dPhi - 2. * std::numbers::pi * std::round(dPhi / (2. * std::numbers::pi));
    if (dpsi > 0. && dpsi <= kSenseWindow) {
      ++aheadPos;
    } else if (dpsi < 0. && -dpsi <= kSenseWindow) {
      ++aheadNeg;
    }
  }
  const double dir = (aheadNeg > aheadPos) ? -1. : 1.;

  // Follow the curve from the anchor
  std::vector<bool> used(N, false);
  std::vector<std::size_t> seq;
  seq.reserve(N);
  std::vector<std::size_t> pieceHits; // hits of the current piece of curve
  std::vector<double> pieceAngle;     // angle accumulated along the piece [rad]
  used[anchor] = true;
  seq.push_back(anchor);
  pieceHits.push_back(anchor);
  pieceAngle.push_back(0.);
  std::size_t cur = anchor;

  while (seq.size() < N) {
    // Radius trend of the piece: r = intercept + slope * angle
    double slope = 0.;
    double intercept = 0.;
    const std::size_t nPiece = pieceHits.size();
    if (nPiece >= kMinTrendHits) {
      const std::size_t first = nPiece - std::min(kTrendHits, nPiece);
      const double n = static_cast<double>(nPiece - first);
      double sumA = 0., sumR = 0., sumAA = 0., sumAR = 0.;
      for (std::size_t i = first; i < nPiece; ++i) {
        sumA += pieceAngle[i];
        sumR += r_val[pieceHits[i]];
        sumAA += pieceAngle[i] * pieceAngle[i];
        sumAR += pieceAngle[i] * r_val[pieceHits[i]];
      }
      const double denominator = n * sumAA - sumA * sumA;
      if (denominator > 0.) {
        slope = (n * sumAR - sumA * sumR) / denominator;
      }
      intercept = (sumR - slope * sumA) / n;
    } else {
      for (const std::size_t i : pieceHits) {
        intercept += r_val[i];
      }
      intercept /= static_cast<double>(nPiece);
    }

    // Next hit on the curve: smallest positive angular advance, radius on the trend
    std::size_t next = N;
    double nextAdvance = std::numeric_limits<double>::max();
    for (std::size_t j = 0; j < N; ++j) {
      if (used[j]) {
        continue;
      }
      const double dPhi = phi_val[j] - phi_val[cur];
      const double advance = (dPhi - 2. * std::numbers::pi * std::round(dPhi / (2. * std::numbers::pi))) * dir;
      if (advance <= 0. || advance > kMaxAdvance || advance >= nextAdvance) {
        continue;
      }
      const double rPredicted = intercept + slope * (pieceAngle.back() + advance);
      if (std::abs(r_val[j] - rPredicted) <= kRTol) {
        next = j;
        nextAdvance = advance;
      }
    }

    if (next < N) {
      pieceAngle.push_back(pieceAngle.back() + nextAdvance);
      pieceHits.push_back(next);
    } else {
      // End of the piece: the new piece starts at the unused hit with the smallest positive advance
      for (std::size_t j = 0; j < N; ++j) {
        if (used[j]) {
          continue;
        }
        const double dPhi = phi_val[j] - phi_val[cur];
        double advance = (dPhi - 2. * std::numbers::pi * std::round(dPhi / (2. * std::numbers::pi))) * dir;
        if (advance <= 1e-9) {
          advance += 2. * std::numbers::pi;
        }
        if (advance < nextAdvance) {
          next = j;
          nextAdvance = advance;
        }
      }
      pieceHits.assign(1, next);
      pieceAngle.assign(1, 0.);
    }
    used[next] = true;
    seq.push_back(next);
    cur = next;
  }

  std::vector<std::size_t> ordered;
  ordered.reserve(N);
  for (const std::size_t k : seq) {
    ordered.push_back(hitIndices[k]);
  }
  // First arc: up to the first full turn of the unwrapped angle psi, or to the sawtooth restart
  // of phi_local = |psi| near 0 before a full turn is accumulated
  if (KeepFirstArc) {
    // Gate: no cut if the order is not geometrically ordered (mean |dphi| between consecutive
    // hits above 0.5 rad), since the sawtooth would then be meaningless
    double sumStep = 0.;
    for (std::size_t k = 1; k < N; ++k) {
      const auto before = hits[ordered[k - 1]].getPosition();
      const auto after = hits[ordered[k]].getPosition();
      double dphi = std::atan2(after.y - y0, after.x - x0) - std::atan2(before.y - y0, before.x - x0);
      dphi -= 2. * std::numbers::pi * std::round(dphi / (2. * std::numbers::pi)); // wrap to (-pi, pi]
      sumStep += std::abs(dphi);
    }
    const bool geometricallyOrdered = sumStep / static_cast<double>(N - 1) <= 0.5;

    std::size_t wrap = N;
    double psi = 0., peak = 0.;
    auto previous = hits[ordered[0]].getPosition();
    for (std::size_t k = 1; geometricallyOrdered && k < N; ++k) {
      const auto current = hits[ordered[k]].getPosition();
      double dphi = std::atan2(current.y - y0, current.x - x0) - std::atan2(previous.y - y0, previous.x - x0);
      dphi -= 2. * std::numbers::pi * std::round(dphi / (2. * std::numbers::pi)); // wrap to (-pi, pi]
      psi += dphi;
      previous = current;

      if (std::abs(psi) >= 2. * std::numbers::pi) {
        wrap = k;
        break;
      }

      const double phiLocal = std::abs(psi); // |psi| < 2*pi here
      if (k > 1 && peak - phiLocal > std::numbers::pi && phiLocal < std::numbers::pi / 2.) {
        wrap = k;
        break;
      }
      peak = std::max(peak, phiLocal);
    }

    // Only the first arc if it has at least 3 hits, all the hits otherwise
    if (wrap < N && wrap >= 3) {
      ordered.resize(wrap);
    }
  }

  return ordered;
}

/**
 * @brief Order hits by their distance in z from the start of the trajectory.
 *
 * The hits are sorted by |z - zVertex| (stable sort, so hits at the same distance keep the input
 * order). zVertex is the z of the reference point for prompt tracks. For displaced tracks (the
 * hit closest to the origin lies outside RadiusForDisplacedTracking, if > 0) it is the z end of
 * the track with the larger local radius of curvature, computed from the 5 hits (at most half of
 * the hits) at each end in z: a track losing energy starts where it curls less.
 *
 * This is the z ordering of the first-arc selection of the fitter, without the choice between
 * it and the input order and without the cut to the first arc.
 *
 * @param hitIndices indices of the hits of m_edm4hepTrack to order.
 * @param RadiusForDisplacedTracking radius [cm] of the prompt region; <= 0 treats every track as
 *        prompt.
 * @param KeepFirstArc if true, the order is cut to the first arc: it stops at the first full
 *        turn of psi, the angle around the circle fitted to the given hits accumulated along the
 *        order, or where phi_local = |psi| restarts near 0 (sawtooth) before a full turn; the cut
 *        is applied only if it keeps at least 3 hits, and only if the order is geometrically
 *        ordered (mean |dphi| between consecutive hits at most 0.5 rad).
 * @return the same indices ordered by |z - zVertex|.
 */
std::vector<std::size_t> GenfitTrack::OrderHitsByZ(const std::vector<std::size_t>& hitIndices,
                                                   double RadiusForDisplacedTracking, bool KeepFirstArc) const {

  const auto hits = m_edm4hepTrack.getTrackerHits();
  const std::size_t N = hitIndices.size();
  if (N < 3) {
    return hitIndices;
  }

  std::vector<Point2D_xy> points_xy;
  std::vector<double> z_val;
  points_xy.reserve(N);
  z_val.reserve(N);
  for (const std::size_t idx : hitIndices) {
    const auto pos = hits[idx].getPosition();
    points_xy.emplace_back(pos.x, pos.y);
    z_val.push_back(pos.z);
  }

  // Start of the trajectory along z [mm]: the reference point for prompt tracks, the z end with
  // the larger local radius of curvature for displaced ones
  double zVertex = m_vpReferencePoint.Z() / dd4hep::mm;

  if (RadiusForDisplacedTracking > 0.) {
    std::size_t closest = 0;
    double dMin = std::numeric_limits<double>::max();
    for (std::size_t k = 0; k < N; ++k) {
      const double d = std::hypot(points_xy[k].x, points_xy[k].y, z_val[k]);
      if (d < dMin) {
        dMin = d;
        closest = k;
      }
    }

    if (dMin * dd4hep::mm > RadiusForDisplacedTracking) {
      std::vector<std::size_t> zSorted(N);
      std::iota(zSorted.begin(), zSorted.end(), std::size_t{0});
      std::ranges::stable_sort(zSorted, [&z_val](std::size_t a, std::size_t b) { return z_val[a] < z_val[b]; });

      // Local radius of curvature at the two z ends, from the first/last hits along z
      const std::size_t K = std::min<std::size_t>(5, N / 2);
      double rhoLow = 0.;
      double rhoHigh = 0.;
      if (K >= 3) {
        std::vector<Point2D_xy> ptsLow;
        std::vector<Point2D_xy> ptsHigh;
        ptsLow.reserve(K);
        ptsHigh.reserve(K);
        for (std::size_t k = 0; k < K; ++k) {
          ptsLow.emplace_back(points_xy[zSorted[k]]);
          ptsHigh.emplace_back(points_xy[zSorted[N - 1 - k]]);
        }
        rhoLow = FastCircleFit(ptsLow).rho();
        rhoHigh = FastCircleFit(ptsHigh).rho();
      }

      // The start is the end with the larger radius of curvature
      zVertex = (rhoLow >= rhoHigh) ? z_val[zSorted[0]] : z_val[zSorted[N - 1]];
    }
    (void)closest;
  }

  std::vector<std::size_t> zOrder(N);
  std::iota(zOrder.begin(), zOrder.end(), std::size_t{0});
  std::ranges::stable_sort(zOrder, [&z_val, &zVertex](std::size_t a, std::size_t b) {
    return std::abs(z_val[a] - zVertex) < std::abs(z_val[b] - zVertex);
  });

  std::vector<std::size_t> ordered;
  ordered.reserve(N);
  for (const std::size_t k : zOrder) {
    ordered.push_back(hitIndices[k]);
  }
  // First arc: up to the first full turn of the unwrapped angle psi, or to the sawtooth restart
  // of phi_local = |psi| near 0 before a full turn is accumulated
  if (KeepFirstArc) {
    // Circle fitted to the xy positions of the given hits, for the angle around its center
    const FastCircleFit arcCircle(points_xy);
    const double x0 = arcCircle.x0();
    const double y0 = arcCircle.y0();

    // Gate: no cut if the order is not geometrically ordered (mean |dphi| between consecutive
    // hits above 0.5 rad), since the sawtooth would then be meaningless
    double sumStep = 0.;
    for (std::size_t k = 1; k < N; ++k) {
      const auto before = hits[ordered[k - 1]].getPosition();
      const auto after = hits[ordered[k]].getPosition();
      double dphi = std::atan2(after.y - y0, after.x - x0) - std::atan2(before.y - y0, before.x - x0);
      dphi -= 2. * std::numbers::pi * std::round(dphi / (2. * std::numbers::pi)); // wrap to (-pi, pi]
      sumStep += std::abs(dphi);
    }
    const bool geometricallyOrdered = sumStep / static_cast<double>(N - 1) <= 0.5;

    std::size_t wrap = N;
    double psi = 0., peak = 0.;
    auto previous = hits[ordered[0]].getPosition();
    for (std::size_t k = 1; geometricallyOrdered && k < N; ++k) {
      const auto current = hits[ordered[k]].getPosition();
      double dphi = std::atan2(current.y - y0, current.x - x0) - std::atan2(previous.y - y0, previous.x - x0);
      dphi -= 2. * std::numbers::pi * std::round(dphi / (2. * std::numbers::pi)); // wrap to (-pi, pi]
      psi += dphi;
      previous = current;

      if (std::abs(psi) >= 2. * std::numbers::pi) {
        wrap = k;
        break;
      }

      const double phiLocal = std::abs(psi); // |psi| < 2*pi here
      if (k > 1 && peak - phiLocal > std::numbers::pi && phiLocal < std::numbers::pi / 2.) {
        wrap = k;
        break;
      }
      peak = std::max(peak, phiLocal);
    }

    // Only the first arc if it has at least 3 hits, all the hits otherwise
    if (wrap < N && wrap >= 3) {
      ordered.resize(wrap);
    }
  }

  return ordered;
}

/**
 * @brief Order hits by phi_local, the angle around the xy circle center measured from the anchor.
 *
 * A circle is fitted to the xy positions of the given hits. The anchor, i.e. the start of the
 * trajectory, is the hit closest to the reference point (3D distance). For each rotation sense
 * dir = +-1, phi_local = ((phi - phi_anchor) * dir) mod 2*pi, in [0, 2*pi), where phi is the angle
 * around the circle center; the hits are sorted by increasing phi_local (stable sort, the anchor
 * first). The sense kept is the one along which the radius from the circle center decreases
 * (mean radius of the last third of the sequence minus that of the first third, the smaller
 * wins), as for a track spiraling inward by energy loss.
 *
 * This is the ordering of the phi-local first-arc selection of the fitter without the
 * selection: phi_local is modulo 2*pi, so the hits of all the turns are interleaved by angle,
 * and the sense is chosen on the full sequence instead of on the first-arc chain.
 *
 * The reference point is the origin, or, for a displaced track (the hit closest to the origin lies
 * outside RadiusForDisplacedTracking, if > 0), that closest hit.
 *
 * @param hitIndices indices of the hits of m_edm4hepTrack to order.
 * @param RadiusForDisplacedTracking radius [cm] of the prompt region; <= 0 treats every track as
 *        prompt (reference point at the origin).
 * @param KeepFirstArc if true, the order is cut to the first arc: it stops at the first full
 *        turn of psi, the angle around the circle fitted to the given hits accumulated along the
 *        order, or where phi_local = |psi| restarts near 0 (sawtooth) before a full turn; the cut
 *        is applied only if it keeps at least 3 hits, and only if the order is geometrically
 *        ordered (mean |dphi| between consecutive hits at most 0.5 rad).
 * @return the same indices ordered by increasing phi_local.
 */
std::vector<std::size_t> GenfitTrack::OrderHitsByPhiLocal(const std::vector<std::size_t>& hitIndices,
                                                          double RadiusForDisplacedTracking, bool KeepFirstArc) const {

  const auto hits = m_edm4hepTrack.getTrackerHits();
  const std::size_t N = hitIndices.size();
  if (N < 3) {
    return hitIndices;
  }

  // Reference point [mm]: the origin, or for a displaced track (the hit closest to the origin lies
  // outside RadiusForDisplacedTracking, if > 0) that closest hit
  double refX = 0., refY = 0., refZ = 0.;
  double closestDist2 = std::numeric_limits<double>::max();
  std::size_t closestHit = 0;
  for (std::size_t k = 0; k < N; ++k) {
    const auto p = hits[hitIndices[k]].getPosition();
    const double d2 = p.x * p.x + p.y * p.y + p.z * p.z;
    if (d2 < closestDist2) {
      closestDist2 = d2;
      closestHit = k;
    }
  }
  if (RadiusForDisplacedTracking > 0. && std::sqrt(closestDist2) * dd4hep::mm > RadiusForDisplacedTracking) {
    const auto p = hits[hitIndices[closestHit]].getPosition();
    refX = p.x;
    refY = p.y;
    refZ = p.z;
  }

  std::vector<Point2D_xy> points_xy;
  points_xy.reserve(N);
  for (const std::size_t idx : hitIndices) {
    const auto pos = hits[idx].getPosition();
    points_xy.emplace_back(pos.x, pos.y);
  }

  const FastCircleFit circle(points_xy);
  const double x0 = circle.x0();
  const double y0 = circle.y0();

  // Anchor: the start of the trajectory, i.e. the hit closest to the reference point
  std::size_t anchor = 0;
  double bestDist2 = std::numeric_limits<double>::max();
  for (std::size_t k = 0; k < N; ++k) {
    const auto p = hits[hitIndices[k]].getPosition();
    const double dx = p.x - refX;
    const double dy = p.y - refY;
    const double dz = p.z - refZ;
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 < bestDist2) {
      bestDist2 = d2;
      anchor = k;
    }
  }

  std::vector<double> phi(N), radial(N);
  for (std::size_t k = 0; k < N; ++k) {
    phi[k] = std::atan2(points_xy[k].y - y0, points_xy[k].x - x0);
    radial[k] = std::hypot(points_xy[k].x - x0, points_xy[k].y - y0);
  }

  std::vector<std::size_t> bestOrder;
  double bestTrend = 0.;

  for (const double dir : {1., -1.}) {
    std::vector<double> u(N);
    for (std::size_t k = 0; k < N; ++k) {
      double d = (phi[k] - phi[anchor]) * dir;
      d -= 2. * std::numbers::pi * std::floor(d / (2. * std::numbers::pi));
      u[k] = d;
    }
    u[anchor] = 0.; // the anchor first, also against rounding

    std::vector<std::size_t> order(N);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, [&u](std::size_t a, std::size_t b) { return u[a] < u[b]; });

    // Radial trend: mean radius of the last third minus the first third, negative along the
    // direction of travel of a track that spirals inward
    const std::size_t third = std::max<std::size_t>(1, N / 3);
    double sumFirst = 0., sumLast = 0.;
    for (std::size_t k = 0; k < third; ++k) {
      sumFirst += radial[order[k]];
      sumLast += radial[order[N - 1 - k]];
    }
    const double trend = (sumLast - sumFirst) / third;
    if (bestOrder.empty() || trend < bestTrend) {
      bestOrder = std::move(order);
      bestTrend = trend;
    }
  }

  std::vector<std::size_t> ordered;
  ordered.reserve(N);
  for (const std::size_t k : bestOrder) {
    ordered.push_back(hitIndices[k]);
  }
  // First arc: up to the first full turn of the unwrapped angle psi, or to the sawtooth restart
  // of phi_local = |psi| near 0 before a full turn is accumulated
  if (KeepFirstArc) {
    // Gate: no cut if the order is not geometrically ordered (mean |dphi| between consecutive
    // hits above 0.5 rad), since the sawtooth would then be meaningless
    double sumStep = 0.;
    for (std::size_t k = 1; k < N; ++k) {
      const auto before = hits[ordered[k - 1]].getPosition();
      const auto after = hits[ordered[k]].getPosition();
      double dphi = std::atan2(after.y - y0, after.x - x0) - std::atan2(before.y - y0, before.x - x0);
      dphi -= 2. * std::numbers::pi * std::round(dphi / (2. * std::numbers::pi)); // wrap to (-pi, pi]
      sumStep += std::abs(dphi);
    }
    const bool geometricallyOrdered = sumStep / static_cast<double>(N - 1) <= 0.5;

    std::size_t wrap = N;
    double psi = 0., peak = 0.;
    auto previous = hits[ordered[0]].getPosition();
    for (std::size_t k = 1; geometricallyOrdered && k < N; ++k) {
      const auto current = hits[ordered[k]].getPosition();
      double dphi = std::atan2(current.y - y0, current.x - x0) - std::atan2(previous.y - y0, previous.x - x0);
      dphi -= 2. * std::numbers::pi * std::round(dphi / (2. * std::numbers::pi)); // wrap to (-pi, pi]
      psi += dphi;
      previous = current;

      if (std::abs(psi) >= 2. * std::numbers::pi) {
        wrap = k;
        break;
      }

      const double phiLocal = std::abs(psi); // |psi| < 2*pi here
      if (k > 1 && peak - phiLocal > std::numbers::pi && phiLocal < std::numbers::pi / 2.) {
        wrap = k;
        break;
      }
      peak = std::max(peak, phiLocal);
    }

    // Only the first arc if it has at least 3 hits, all the hits otherwise
    if (wrap < N && wrap >= 3) {
      ordered.resize(wrap);
    }
  }

  return ordered;
}

/**
 * @brief Order hits along the longest monotone phi_local chain from the anchor (z-phi chain).
 *
 * Port of the z-phi first-arc selection of the reference fitter (SelectFirstArcHits and
 * FirstArcPhiChain, k4RecTracker 885f198); despite the name, z is not used. A circle is fitted to
 * the xy positions of the given hits. The anchor, i.e. the start of the trajectory, is the hit
 * closest to the reference point (3D distance). For each rotation sense dir = +-1:
 *   - phi_local = ((phi - phi_anchor) * dir) mod 2*pi, in [0, 2*pi), where phi is the angle
 *     around the circle center, and r is the distance from the circle center;
 *   - the chain is the longest sequence rooted at the anchor with increasing phi_local, steps of
 *     at most MaxPhiStep and |delta r| of at most RadialTolerance between consecutive hits (the
 *     turns of a spiraling track differ in radius by the energy loss per turn, so the radial
 *     continuity keeps the hits of the other turns out). Since phi_local < 2*pi, the chain spans
 *     at most one turn.
 * The sense kept is the one whose chain has the smaller radial trend (mean radius of the last
 * third of the chain minus that of the first third), as for a track spiraling inward by energy
 * loss.
 *
 * The reference point is the origin, or, for a displaced track (the hit closest to the origin lies
 * outside RadiusForDisplacedTracking, if > 0), that closest hit.
 *
 * @param hitIndices indices of the hits of m_edm4hepTrack to order.
 * @param RadiusForDisplacedTracking radius [cm] of the prompt region; <= 0 treats every track as
 *        prompt (reference point at the origin).
 * @param KeepFirstArc if true, only the hits of the chain are returned, in chain order; if the
 *        chain has fewer than 3 hits, all the hits are returned as for KeepFirstArc = false.
 * @param MaxPhiStep maximum phi_local step [rad] between consecutive hits of the chain.
 * @param RadialTolerance maximum |delta r| [mm] between consecutive hits of the chain.
 * @return the chain (KeepFirstArc), or all the given indices ordered by increasing phi_local in
 *         the sense of the chain.
 */
std::vector<std::size_t> GenfitTrack::OrderHitsByZPhiLocal(const std::vector<std::size_t>& hitIndices,
                                                           double RadiusForDisplacedTracking, bool KeepFirstArc,
                                                           double MaxPhiStep, double RadialTolerance) const {

  const auto hits = m_edm4hepTrack.getTrackerHits();
  const std::size_t N = hitIndices.size();
  if (N < 3) {
    return hitIndices;
  }

  // Reference point [mm]: the origin, or for a displaced track (the hit closest to the origin lies
  // outside RadiusForDisplacedTracking, if > 0) that closest hit
  double refX = 0., refY = 0., refZ = 0.;
  double closestDist2 = std::numeric_limits<double>::max();
  std::size_t closestHit = 0;
  for (std::size_t k = 0; k < N; ++k) {
    const auto p = hits[hitIndices[k]].getPosition();
    const double d2 = p.x * p.x + p.y * p.y + p.z * p.z;
    if (d2 < closestDist2) {
      closestDist2 = d2;
      closestHit = k;
    }
  }
  if (RadiusForDisplacedTracking > 0. && std::sqrt(closestDist2) * dd4hep::mm > RadiusForDisplacedTracking) {
    const auto p = hits[hitIndices[closestHit]].getPosition();
    refX = p.x;
    refY = p.y;
    refZ = p.z;
  }

  std::vector<Point2D_xy> points_xy;
  points_xy.reserve(N);
  for (const std::size_t idx : hitIndices) {
    const auto pos = hits[idx].getPosition();
    points_xy.emplace_back(pos.x, pos.y);
  }

  const FastCircleFit circle(points_xy);
  const double x0 = circle.x0();
  const double y0 = circle.y0();

  // Anchor: the start of the trajectory, i.e. the hit closest to the reference point
  std::size_t anchor = 0;
  double bestDist2 = std::numeric_limits<double>::max();
  for (std::size_t k = 0; k < N; ++k) {
    const auto p = hits[hitIndices[k]].getPosition();
    const double dx = p.x - refX;
    const double dy = p.y - refY;
    const double dz = p.z - refZ;
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 < bestDist2) {
      bestDist2 = d2;
      anchor = k;
    }
  }

  std::vector<double> phi(N), radial(N);
  for (std::size_t k = 0; k < N; ++k) {
    phi[k] = std::atan2(points_xy[k].y - y0, points_xy[k].x - x0);
    radial[k] = std::hypot(points_xy[k].x - x0, points_xy[k].y - y0);
  }

  std::vector<std::size_t> bestChain;
  std::vector<std::size_t> bestOrder;
  double bestTrend = 0.;

  for (const double dir : {1., -1.}) {
    std::vector<double> u(N);
    for (std::size_t k = 0; k < N; ++k) {
      double d = (phi[k] - phi[anchor]) * dir;
      d -= 2. * std::numbers::pi * std::floor(d / (2. * std::numbers::pi));
      u[k] = d;
    }
    u[anchor] = 0.; // the anchor first, also against rounding

    std::vector<std::size_t> order(N);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, [&u](std::size_t a, std::size_t b) { return u[a] < u[b]; });

    // Longest chain rooted at the anchor with increasing u, bounded step and radial continuity
    // (longest increasing subsequence with a step constraint, on the u-sorted hits)
    std::vector<int> length(N, 0);
    std::vector<std::size_t> prev(N, N);
    length[anchor] = 1;
    for (std::size_t a = 0; a < N; ++a) {
      const std::size_t i = order[a];
      if (length[i] == 0) {
        continue;
      }
      for (std::size_t b = a + 1; b < N; ++b) {
        const std::size_t j = order[b];
        if (u[j] - u[i] > MaxPhiStep) {
          break; // u is sorted: no later hit can be closer
        }
        if (std::abs(radial[j] - radial[i]) > RadialTolerance) {
          continue;
        }
        if (length[j] < length[i] + 1) {
          length[j] = length[i] + 1;
          prev[j] = i;
        }
      }
    }

    std::size_t end = anchor;
    for (std::size_t k = 0; k < N; ++k) {
      if (length[k] > length[end]) {
        end = k;
      }
    }
    std::vector<std::size_t> chain;
    for (std::size_t k = end; k != N; k = prev[k]) {
      chain.push_back(k);
    }
    std::ranges::reverse(chain);

    // Radial trend: mean radius of the last third minus the first third of the chain, negative
    // along the direction of travel of a track that spirals inward
    const std::size_t n = chain.size();
    const std::size_t third = std::max<std::size_t>(1, n / 3);
    double sumFirst = 0., sumLast = 0.;
    for (std::size_t k = 0; k < third; ++k) {
      sumFirst += radial[chain[k]];
      sumLast += radial[chain[n - 1 - k]];
    }
    const double trend = (sumLast - sumFirst) / third;
    if (bestChain.empty() || trend < bestTrend) {
      bestChain = std::move(chain);
      bestOrder = std::move(order);
      bestTrend = trend;
    }
  }

  // First arc: the chain, if it has at least 3 hits; all the hits ordered by phi_local otherwise
  const std::vector<std::size_t>& kept = (KeepFirstArc && bestChain.size() >= 3) ? bestChain : bestOrder;
  std::vector<std::size_t> ordered;
  ordered.reserve(kept.size());
  for (const std::size_t k : kept) {
    ordered.push_back(hitIndices[k]);
  }

  return ordered;
}

/**
 * @brief Select the inliers of the dominant circle in the xy plane (RANSAC), ordered along it.
 *
 * Recovery selection for impure hit lists (e.g. two particles merged into one track, or turns
 * of a looper that are not separated): the circle fitted to all the hits lands between the
 * particles or turns, while the dominant circle follows one turn of one particle. The candidate
 * circles are the circumcircles of 80 deterministic hit triplets (i, i + n/3, i + 2n/3 in the
 * given order); the one with the most hits within max(toleranceMm, 1% of its radius) wins.
 * The inliers are ordered by their angle around its centre, starting after the largest angular
 * gap (the seam of the turn), so that consecutive hits stay neighbours. Same selection as
 * RestrictToCircleInliers of the reference fitter (k4RecTracker 885f198).
 *
 * @param hitIndices indices of the hits of m_edm4hepTrack to select from.
 * @param toleranceMm minimum distance [mm] from the circle for a hit to count as an inlier.
 * @return the indices of the inliers, ordered along the circle; empty if fewer than 8 hits are
 *         given or fewer than 8 inliers are found.
 */
std::vector<std::size_t> GenfitTrack::SelectCircleInliers(const std::vector<std::size_t>& hitIndices,
                                                          double toleranceMm) const {

  const auto hits = m_edm4hepTrack.getTrackerHits();
  const std::size_t n = hitIndices.size();
  if (n < 8) {
    return {};
  }

  std::vector<Point2D_xy> pts;
  pts.reserve(n);
  for (const std::size_t idx : hitIndices) {
    const auto p = hits[idx].getPosition();
    pts.emplace_back(p.x, p.y);
  }

  // RANSAC: circumcircles of deterministic hit triplets, keep the largest inlier set
  std::size_t bestCount = 0;
  double bestX = 0., bestY = 0.;
  std::vector<std::size_t> bestInliers;

  for (std::size_t k = 0; k < 80; ++k) {
    const std::size_t a = (k * 13) % n;
    const std::size_t b = (a + n / 3) % n;
    const std::size_t c = (b + n / 3) % n;
    const Point2D_xy& p1 = pts[a];
    const Point2D_xy& p2 = pts[b];
    const Point2D_xy& p3 = pts[c];

    const double det = 2. * (p1.x * (p2.y - p3.y) + p2.x * (p3.y - p1.y) + p3.x * (p1.y - p2.y));
    if (std::abs(det) < 1e-9) {
      continue;
    }
    const double s1 = p1.x * p1.x + p1.y * p1.y;
    const double s2 = p2.x * p2.x + p2.y * p2.y;
    const double s3 = p3.x * p3.x + p3.y * p3.y;
    const double cx = (s1 * (p2.y - p3.y) + s2 * (p3.y - p1.y) + s3 * (p1.y - p2.y)) / det;
    const double cy = (s1 * (p3.x - p2.x) + s2 * (p1.x - p3.x) + s3 * (p2.x - p1.x)) / det;
    const double rho = std::hypot(p1.x - cx, p1.y - cy);
    if (!(rho > 0.) || rho > 1e6) {
      continue;
    }

    const double tol = std::max(toleranceMm, 0.01 * rho);
    std::vector<std::size_t> inliers;
    inliers.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
      if (std::abs(std::hypot(pts[i].x - cx, pts[i].y - cy) - rho) <= tol) {
        inliers.push_back(i);
      }
    }
    if (inliers.size() > bestCount) {
      bestCount = inliers.size();
      bestX = cx;
      bestY = cy;
      bestInliers = std::move(inliers);
    }
  }

  if (bestCount < 8) {
    return {};
  }

  // Order the inliers by their angle around the dominant circle, sequence starting after the
  // largest angular gap (the seam of the turn) so that consecutive hits stay neighbours
  std::vector<std::pair<double, std::size_t>> angleIndex;
  angleIndex.reserve(bestCount);
  for (const std::size_t i : bestInliers) {
    angleIndex.emplace_back(std::atan2(pts[i].y - bestY, pts[i].x - bestX), i);
  }
  std::ranges::sort(angleIndex);

  std::size_t seam = 0;
  double gapMax = -1.;
  for (std::size_t k = 0; k < angleIndex.size(); ++k) {
    const double gap = (k + 1 < angleIndex.size()) ? angleIndex[k + 1].first - angleIndex[k].first
                                                   : angleIndex[0].first + 2. * std::numbers::pi - angleIndex[k].first;
    if (gap > gapMax) {
      gapMax = gap;
      seam = k;
    }
  }

  std::vector<std::size_t> ordered;
  ordered.reserve(bestCount);
  for (std::size_t k = 0; k < angleIndex.size(); ++k) {
    ordered.push_back(hitIndices[angleIndex[(seam + 1 + k) % angleIndex.size()].second]);
  }
  return ordered;
}

/**
 * @brief Initialize the GenfitTrack object with configurable initialization strategies.
 *
 * This method initializes the internal state of the `GenfitTrack` object by defining:
 * - the initial position (`m_posInit`)
 * - the initial momentum (`m_momInit`)
 * - the charge hypothesis (`m_chargeHypothesis`)
 * - the initial covariance matrix (`m_covInit`)
 *
 * The initialization procedure depends on the selected strategy and may rely on:
 * - tracker hits,
 * - pre-existing track states,
 * - or user-provided parameters.
 *
 * In all cases, the magnetic field at the reference position is evaluated and used
 * to ensure a consistent initialization of both kinematics and covariance.
 *
 * ---
 * Initialization workflow:
 *
 * 1. Optional hit reduction:
 *    - If `LimitHits` is true, the tracker hits are preprocessed using
 *      `LimitNumberHits(Epsilon, Window)`.
 *    - This step is intended to reduce the number of hits, retaining only those associated with the first loop of
 * looping tracks.
 *
 * 2. Definition of initial track parameters (controlled by InitializationType):
 *
 *    - InitializationType == 0 (default: geometric seed from hits):
 *        - Requires at least two tracker hits.
 *        - The initial position is set to the first hit.
 *        - The initial momentum direction is defined as the normalized vector
 *          from the first to the second hit.
 *        - The charge hypothesis is estimated via `ComputeInitialParameters(Bz)`.
 *        - The covariance matrix is computed using `ComputeInitialCovarianceMatrix`.
 *
 *    - InitializationType == 1 (refined: parameter-based estimation):
 *        - Uses `ComputeInitialParameters(Bz)` to obtain a more accurate estimate
 *          of position and momentum, typically exploiting multiple hits.
 *        - Optionally updates the reference point (`m_vpReferencePoint`):
 *            - if `UseFirstHitAsReference` is true, or
 *            - if displaced tracking is enabled and the first hit lies outside
 *              a sphere of radius `RadiusForDisplacedTracking`.
 *        - The covariance matrix is computed consistently with the estimated parameters.
 *
 *    - InitializationType == 2 (track state based):
 *        - Extracts initialization from an existing `edm4hep::TrackState`.
 *        - The reference point is taken from the track state.
 *        - The momentum is reconstructed from helix parameters:
 *            - transverse momentum is derived from curvature (`omega`) and Bz
 *            - direction is defined using `phi` and `tanLambda`
 *        - The covariance matrix is:
 *            - first reconstructed in helix parameter space
 *            - then transformed to Cartesian coordinates via
 *              `InitialCovarianceMatrixHelixToCartesian`.
 *
 *    - InitializationType == 3 (custom user-defined):
 *        - Uses user-provided `Init_position` and `Init_momentum`.
 *        - Both parameters are mandatory.
 *        - The charge hypothesis is still inferred via `ComputeInitialParameters(Bz)`.
 *        - The covariance matrix is computed accordingly.
 *
 * ---
 *
 * Error handling:
 * - The method throws `std::runtime_error` in the following cases:
 *     - missing required parameters (e.g. TrackStateLocation, Init_position, ...)
 *     - insufficient number of hits for the selected strategy
 *     - requested track state not found
 *     - unknown InitializationType
 *
 * ---
 *
 * @param RadiusForDisplacedTracking If > 0, enables displaced tracking logic:
 *        tracks with first hit outside this radius may use a different reference point.
 * @param UseFirstHitAsReference If true, the first hit is always used as reference point.
 * @param LimitHits If true, reduces the number of hits before initialization.
 * @param InitializationType Strategy selector:
 *        0 = default (first two hits),
 *        1 = refined (computed parameters),
 *        2 = track state (from edm4hep::TrackState),
 *        3 = custom (user-defined).
 * @param TrackStateLocation Required if InitializationType == 2:
 *        0 = edm4hep::TrackState::AtOther
 *        1 = edm4hep::TrackState::AtFirstHit
 *        2 = edm4hep::TrackState::AtLastHit
 *        3 = edm4hep::TrackState::AtCalorimeter
 * @param Init_position Custom initial position (required if InitializationType == 3).
 * @param Init_momentum Custom initial momentum (required if InitializationType == 3).
 * @param Epsilon Parameter for hit reduction (required if LimitHits == true).
 * @param Window Parameter for hit reduction (required if LimitHits == true).
 * @param sigma_d0        Optional standard deviation for d0 (used in covariance construction).
 * @param sigma_phi       Optional standard deviation for phi (used in covariance construction).
 * @param omega_factor    Optional factor for omega (used in covariance construction).
 * @param z0_factor       Optional factor for z0 (used in covariance construction).
 * @param sigma_tanLambda Optional standard deviation for tanLambda (used in covariance construction).
 *
 *
 * @note The optional sigma parameters (sigma_d0, sigma_phi, omega_factor, z0_factor, sigma_tanLambda) are used to
 * construct the initial covariance matrix in the absence of a track state (InitializationType == 0,1,3).
 *
 * They are applied only in:
 * - InitializationType == 0 (default)
 * - InitializationType == 1 (refined initialization)
 * - InitializationType == 3 (custom initialization)
 *
 * If not provided, default physically motivated values are used internally.
 * These parameters are not used in InitializationType == 2, where the
 * covariance is directly taken from the input TrackState and transformed
 * to Cartesian coordinates.
 */
void GenfitTrack::InitializeTrack(double RadiusForDisplacedTracking, bool UseFirstHitAsReference, bool LimitHits,
                                  int InitializationType, std::optional<int> TrackStateLocation,
                                  std::optional<TVector3> Init_position, std::optional<TVector3> Init_momentum,
                                  std::optional<double> Epsilon, std::optional<int> Window,
                                  std::optional<double> sigma_d0, std::optional<double> sigma_phi,
                                  std::optional<double> omega_factor, std::optional<double> z0_factor,
                                  std::optional<double> sigma_tanLambda) {

  // -------------------------
  // Optional hit preprocessing
  // -------------------------
  if (LimitHits) {
    if (Epsilon.has_value() && Window.has_value()) {
      LimitNumberHits(Epsilon.value(), Window.value());
    } else {
      throw std::runtime_error("InitializeTrack: Epsilon and Window are required when LimitHits is true");
    }
  }

  // =========================
  // Initialization strategies
  // =========================

  if (InitializationType == 0) // --- Default: first two hits
  {
    auto hits = m_edm4hepTrack.getTrackerHits();

    if (hits.size() < 2) {
      throw std::runtime_error("InitializeTrack: Not enough hits for InitializationType == 0");
    }

    auto pos1 = hits[0].getPosition();
    auto pos2 = hits[1].getPosition();

    TVector3 p1(pos1.x * dd4hep::mm, pos1.y * dd4hep::mm, pos1.z * dd4hep::mm);
    TVector3 p2(pos2.x * dd4hep::mm, pos2.y * dd4hep::mm, pos2.z * dd4hep::mm);

    // Seed definition
    m_posInit = p1;
    m_momInit = (p2 - p1).Unit();

    double Bz = m_fieldMap->getBz(m_posInit) / (dd4hep::tesla / dd4hep::kilogauss); // From kilogauss to Tesla

    HelperInitialization initInfo = ComputeInitialParameters(Bz);
    m_chargeHypothesis = initInfo.Charge;

    m_covInit = ComputeInitialCovarianceMatrix(Bz, m_chargeHypothesis, sigma_d0.value(), sigma_phi.value(),
                                               omega_factor.value(), z0_factor.value(), sigma_tanLambda.value());
  }

  else if (InitializationType == 1) // --- Refined
  {
    auto hits = m_edm4hepTrack.getTrackerHits();

    if (hits.empty()) {
      throw std::runtime_error("InitializeTrack: No hits available for InitializationType == 1");
    }

    auto firstHit = hits[0].getPosition();

    TVector3 firstHitVec(firstHit.x * dd4hep::mm, firstHit.y * dd4hep::mm, firstHit.z * dd4hep::mm);

    double Bz = m_fieldMap->getBz(firstHitVec) / (dd4hep::tesla / dd4hep::kilogauss); // From kilogauss to Tesla

    // Optional reference point update
    if (UseFirstHitAsReference || (RadiusForDisplacedTracking > 0. && firstHitVec.Mag() > RadiusForDisplacedTracking)) {
      m_vpReferencePoint = firstHitVec;
    }

    HelperInitialization initInfo = ComputeInitialParameters(Bz);

    m_chargeHypothesis = initInfo.Charge;
    m_posInit = initInfo.Position;
    m_momInit = initInfo.Momentum;

    m_covInit = ComputeInitialCovarianceMatrix(Bz, m_chargeHypothesis, sigma_d0.value(), sigma_phi.value(),
                                               omega_factor.value(), z0_factor.value(), sigma_tanLambda.value());
  }

  else if (InitializationType == 2) // --- From TrackState
  {
    if (!TrackStateLocation.has_value()) {
      throw std::runtime_error("InitializeTrack: TrackStateLocation is required for InitializationType == 2");
    }

    auto trackStates = m_originalTrack.getTrackStates();
    bool found = false;

    for (auto ts : trackStates) {
      if (ts.location == TrackStateLocation.value()) {
        found = true;

        m_vpReferencePoint = TVector3(ts.referencePoint.x * dd4hep::mm, ts.referencePoint.y * dd4hep::mm,
                                      ts.referencePoint.z * dd4hep::mm); // in cm

        double Bz =
            m_fieldMap->getBz(m_vpReferencePoint) / (dd4hep::tesla / dd4hep::kilogauss); // From kilogauss to Tesla

        // Reconstruct the PCA described by this exact TrackState
        m_posInit = TVector3(m_vpReferencePoint.X() - ts.D0 * std::sin(ts.phi) * dd4hep::mm,
                             m_vpReferencePoint.Y() + ts.D0 * std::cos(ts.phi) * dd4hep::mm,
                             m_vpReferencePoint.Z() + ts.Z0 * dd4hep::mm);
        m_chargeHypothesis = (Bz / ts.omega >= 0.) ? 1 : -1;

        // Helix -> momentum conversion
        double pT = ConversionUnits::a_lcio * std::abs(Bz) / std::abs(ts.omega);
        double px = pT * std::cos(ts.phi);
        double py = pT * std::sin(ts.phi);
        double pz = pT * ts.tanLambda;

        m_momInit = TVector3(px, py, pz);

        // Build symmetric covariance matrix (helix parameters)
        TMatrixDSym C_helix(5);
        C_helix.Zero();

        int index = 0;
        for (int i = 0; i < 5; ++i) {
          for (int j = 0; j <= i; ++j) {
            C_helix(i, j) = ts.covMatrix[index++];
          }
        }

        for (int i = 0; i < 5; ++i) {
          for (int j = i + 1; j < 5; ++j) {
            C_helix(i, j) = C_helix(j, i);
          }
        }

        m_covInit = InitialCovarianceMatrixHelixToCartesian(C_helix, m_posInit, m_momInit, m_vpReferencePoint,
                                                            m_chargeHypothesis, Bz);
      }
    }

    if (!found) {
      throw std::runtime_error("InitializeTrack: Requested TrackStateLocation not found");
    }
  }

  else if (InitializationType == 3) // --- Custom
  {
    if (!(Init_position.has_value() && Init_momentum.has_value())) {
      throw std::runtime_error(
          "InitializeTrack: Init_position and Init_momentum are required for InitializationType == 3");
    }

    m_posInit = Init_position.value();
    m_momInit = Init_momentum.value();

    double Bz = m_fieldMap->getBz(m_posInit) / (dd4hep::tesla / dd4hep::kilogauss); // From kilogauss to Tesla

    HelperInitialization initInfo = ComputeInitialParameters(Bz);
    m_chargeHypothesis = initInfo.Charge;

    m_covInit = ComputeInitialCovarianceMatrix(Bz, m_chargeHypothesis, sigma_d0.value(), sigma_phi.value(),
                                               omega_factor.value(), z0_factor.value(), sigma_tanLambda.value());
  }

  else {
    throw std::runtime_error("InitializeTrack: Unknown InitializationType");
  }
}

/**
 * @brief Limits the number of tracker hits in the track based on a local extremum
 *        along the y-coordinate after smoothing.
 *
 * This method identifies the first significant local extremum (maximum or minimum)
 * in the y-coordinate of the track hits, after applying a moving average smoothing.
 * It then truncates the track to include only hits up to that extremum.
 *
 * Procedure:
 * 1. Extracts the z and y positions of all tracker hits.
 * 2. Applies a moving average smoothing to the y-coordinates using the specified window.
 * 3. Computes the first derivative of the smoothed y with respect to z.
 * 4. Finds the first index where the derivative changes sign and exceeds the
 *    specified threshold epsilon, indicating a local extremum.
 * 5. If such an extremum is found, rebuilds the track keeping only hits up to that index.
 *
 * @param epsilon       Threshold for detecting significant changes in the derivative.
 * @param smoothWindow  Size of the smoothing window (number of hits) for the moving average.
 */
void GenfitTrack::LimitNumberHits(double epsilon, int smoothWindow) {

  auto hits = m_edm4hepTrack.getTrackerHits();
  int maxHit = hits.size();
  int n = maxHit;

  if (maxHit == 0) {
    throw std::runtime_error("Internal edm4hep::Track is empty.");
  }

  if (n < smoothWindow || n < 3)
    maxHit = -1;
  int W = smoothWindow / 2;

  std::vector<double> z_val;
  std::vector<double> y_val_raw;
  z_val.reserve(hits.size());
  y_val_raw.reserve(hits.size());

  // Extract positions
  for (const auto& hit : hits) {
    auto pos = hit.getPosition();
    z_val.push_back(pos.z);
    y_val_raw.push_back(pos.y);
  }

  // Apply moving average smoothing
  std::vector<double> y_val;
  y_val.reserve(hits.size());
  for (std::size_t i = 0; i < hits.size(); ++i) {
    int start = (i < static_cast<std::size_t>(W)) ? 0 : i - W;
    int end = std::min(i + W + 1, hits.size());

    double sum = 0.0;
    for (int j = start; j < end; ++j)
      sum += y_val_raw[j];
    y_val.push_back(sum / (end - start));
  }

  // Compute first derivative
  std::vector<double> d(n, 0.0);

  double dz0 = z_val[1] - z_val[0];
  d[0] = (dz0 != 0.0) ? (y_val[1] - y_val[0]) / dz0 : 0.0;

  for (std::size_t i = 1; i < static_cast<std::size_t>(W - 1); ++i) {
    double dz = z_val[i + 1] - z_val[i - 1];
    d[i] = (dz != 0.0) ? (y_val[i + 1] - y_val[i - 1]) / dz : 0.0;
  }

  double dzn = z_val[n - 1] - z_val[n - 2];
  d[n - 1] = (dzn != 0.0) ? (y_val[n - 1] - y_val[n - 2]) / dzn : 0.0;

  // Find first significant extremum
  bool MaxFound = false;
  for (int i = 1; i < n - 1; ++i) {
    if ((d[i - 1] > epsilon && d[i] < -epsilon) || (d[i - 1] < -epsilon && d[i] > epsilon)) {
      maxHit = i;
      MaxFound = true;
      break;
    }
  }

  if (!MaxFound)
    maxHit = -1;

  // Rebuild track keeping only hits up to maxHit
  if (maxHit != -1) {
    auto temp_track = m_edm4hepTrack;
    m_edm4hepTrack = edm4hep::MutableTrack();

    int idx_fill_track = 0;
    auto temp_hits = temp_track.getTrackerHits();
    for (const auto& hit : temp_hits) {

      auto pos = hit.getPosition();
      m_lastHitReferencePoint = TVector3(pos.x * dd4hep::mm, pos.y * dd4hep::mm, pos.z * dd4hep::mm);
      m_edm4hepTrack.addToTrackerHits(hit);
      ++idx_fill_track;
      if (idx_fill_track >= maxHit)
        break;
    }
  }
}

/**
 * @brief Computes the initial covariance matrix of the track parameters
 *        in Cartesian coordinates starting from helix parameter uncertainties.
 *
 * This method builds an initial estimate of the track parameter covariance
 * in helix parameter space and propagates it to Cartesian coordinates using
 * a transformation that depends on the magnetic field and the initial state
 * (position and momentum).
 *
 * The procedure is as follows:
 *
 * - Initializes a 5x5 diagonal covariance matrix in helix parameter space
 *   (d0, phi, omega, z0, tanLambda), assuming no initial correlations.
 *
 * - d0 (transverse impact parameter):
 *     Uses sigma_d0 if provided, otherwise a default value of 0.05.
 *     Sets the variance as sigma_d0 squared.
 *
 * - phi (azimuthal angle):
 *     Uses sigma_phi if provided, otherwise a default value of 0.1.
 *     Sets the variance as sigma_phi squared.
 *
 * - omega (curvature):
 *     Computes curvature from the initial momentum magnitude in the transverse plane
 *     and the magnetic field Bz, using a conversion constant.
 *     The uncertainty is scaled by omega_factor (default 0.5).
 *     The variance is (omega_factor * omega)^2.
 *
 * - z0 (longitudinal impact parameter):
 *     Uses the absolute value of the initial z position as a scale.
 *     Scales it using z0_factor (default 0.1).
 *     The variance is (z0_factor * |z_init_z|)^2.
 *
 * - tanLambda (dip angle):
 *     Uses sigma_tanLambda if provided, otherwise a default value of 0.1.
 *     Sets the variance as sigma_tanLambda squared.
 *
 * - Assumes no correlations between helix parameters (diagonal covariance only).
 *
 * - Converts the helix covariance matrix to Cartesian coordinates:
 *     The transformation depends on:
 *       - Initial position
 *       - Initial momentum
 *       - Reference point
 *       - Magnetic field Bz
 *
 * - Returns the covariance matrix in Cartesian state representation.
 *
 * @param Bz Magnetic field component along the z axis.
 * @param Charge Particle charge hypothesis (+1 or -1).
 * @param sigma_d0 Optional uncertainty on d0 [mm] (default 0.05).
 * @param sigma_phi Optional uncertainty on phi [rad] (default 0.1).
 * @param omega_factor Scaling factor for curvature uncertainty (default 0.5).
 * @param z0_factor Scaling factor for z0 uncertainty (default 0.1).
 * @param sigma_tanLambda Optional uncertainty on tanLambda (default 0.1).
 *
 * @return Covariance matrix in Cartesian coordinates (6x6).
 */
TMatrixDSym GenfitTrack::ComputeInitialCovarianceMatrix(double Bz, int Charge, std::optional<double> sigma_d0,
                                                        std::optional<double> sigma_phi,
                                                        std::optional<double> omega_factor,
                                                        std::optional<double> z0_factor,
                                                        std::optional<double> sigma_tanLambda) {
  TMatrixDSym C_helix(5);
  C_helix.Zero();

  // d0 (in mm)
  double sd0 = sigma_d0.value_or(0.05);
  C_helix(0, 0) = sd0 * sd0;

  // phi (in rad)
  double sphi = sigma_phi.value_or(0.1);
  C_helix(1, 1) = sphi * sphi;

  // omega (in 1/mm)
  double pt = m_momInit.Perp();
  double omega = std::abs(ConversionUnits::a_lcio * Bz / pt);
  C_helix(2, 2) = std::pow(omega_factor.value_or(0.5) * omega, 2);

  // z0 relative to the track-parameter reference point, in mm. The scaled term vanishes when the
  // reference point lies on the track (e.g. the first hit), so it is floored to keep the covariance
  // positive definite.
  constexpr double kMinSigmaZ0 = 1e-3; // [mm]
  const double z0_scale = std::abs(m_posInit.Z() - m_vpReferencePoint.Z()) / dd4hep::mm;
  const double sigma_z0 = std::max(z0_factor.value_or(0.1) * z0_scale, kMinSigmaZ0);
  C_helix(3, 3) = sigma_z0 * sigma_z0;

  // tanLambda
  double stl = sigma_tanLambda.value_or(0.1);
  C_helix(4, 4) = stl * stl;

  TMatrixDSym covState =
      InitialCovarianceMatrixHelixToCartesian(C_helix, m_posInit, m_momInit, m_vpReferencePoint, Charge, Bz);

  return covState;
}

/**
 * @brief Computes initial track parameters (position, momentum, charge)
 *        from tracker hits using geometric fits.
 *
 * The method estimates a first approximation of the particle trajectory
 * starting from a collection of tracker hits. It reconstructs the transverse
 * motion via a circular fit in the XY plane and the longitudinal motion
 * via a linear fit in the s–Z plane (s = arc length along the circle).
 *
 * The procedure is as follows:
 *
 * - Extracts 3D hit positions (x, y, z) from the input track.
 *
 * - Projects the hits onto the XY plane and performs a circular fit:
 *     - Uses FastCircleFit to determine the best-fit circle.
 *     - Computes the point of closest approach (PCA) to a reference point.
 *     - Determines the direction of motion from the sign of the net angle turned
 *       around the circle center along the ordered hits (counterclockwise if positive),
 *       and takes the tangent at the PCA in that direction.
 *
 * - Estimates the transverse momentum (pT):
 *     - Uses the relation:
 *           pT = |rho * 0.3 * Bz| / 1000
 *       where rho is the circle radius and Bz is the magnetic field.
 *     - Builds the initial momentum vector in the transverse plane
 *       from the tangent direction.
 *
 * - Reconstructs the longitudinal momentum (pZ):
 *     - Converts each hit into (s, z), where s is the signed arc length in the
 *       XY plane from the PCA to the hit along the direction of motion: the angle
 *       around the circle center accumulated along the ordered hits, times rho.
 *       s keeps growing over several turns of a looper, so the helix is a line in
 *       (s, z) (a fit against the radial distance R would fold at every turn).
 *       The hits must therefore be ordered along the trajectory.
 *     - Performs a linear regression:
 *           z = a * s + b
 *     - Computes:
 *           pZ = a * pT
 *     - Handles degenerate cases (small denominator) by setting pZ = 0.
 *
 * - Determines the z-coordinate at the PCA:
 *     - Uses the intercept b from the linear fit.
 *
 * - Estimates the particle charge:
 *     - Computes the curvature direction from the circle center.
 *     - Computes the Lorentz force direction: p × B.
 *     - Compares the two directions via a dot product:
 *           charge = +1 if aligned, -1 otherwise.
 *
 * - Fills and returns a HelperInitialization structure containing:
 *     - Position  : PCA in 3D (converted to cm)
 *     - Momentum  : (px, py, pz)
 *     - Charge    : +-1
 *
 * @param Bz Magnetic field component along the z-axis.
 *
 * @return HelperInitialization structure with initial track parameters.
 */
GenfitTrack::HelperInitialization GenfitTrack::ComputeInitialParameters(double Bz) {

  Point2D_xy referencePoint_xy(m_vpReferencePoint.X() / dd4hep::mm, m_vpReferencePoint.Y() / dd4hep::mm); // in mm

  auto hits = m_edm4hepTrack.getTrackerHits();
  const size_t N = hits.size();

  if (N < 2) {
    throw std::runtime_error("Not enough hits to compute initial parameters");
  }

  // XY projection for the circle fit, z for the linear fit
  std::vector<Point2D_xy> points_xy;
  points_xy.reserve(N);
  std::vector<double> points_z;
  points_z.reserve(N);

  for (const auto& hit : hits) {
    const auto p = hit.getPosition();
    points_xy.emplace_back(p.x, p.y);
    points_z.push_back(p.z);
  }

  // Circle fit (XY)
  FastCircleFit circle(points_xy);

  Point2D_xy closestPoint = circle.closestPointTo(referencePoint_xy);

  // Direction of motion along the circle: the sign of the net angle turned around the circle
  // center along the ordered hits. Taking it from the whole sequence, and not from the first
  // two hits only, makes it robust against a misplaced hit at the start of the sequence.
  double turnedAngle = 0.;
  for (std::size_t i = 1; i < N; ++i) {
    const double ax = points_xy[i - 1].x - circle.x0(), ay = points_xy[i - 1].y - circle.y0();
    const double bx = points_xy[i].x - circle.x0(), by = points_xy[i].y - circle.y0();
    turnedAngle += std::atan2(ax * by - ay * bx, ax * bx + ay * by);
  }
  const double radialX = closestPoint.x - circle.x0(), radialY = closestPoint.y - circle.y0();
  const double radialNorm = std::sqrt(radialY * radialY + radialX * radialX);
  Point2D_xy tangent_xy{0., 0.};
  if (radialNorm > 0.) {
    // counterclockwise motion for a positive turned angle
    tangent_xy = (turnedAngle > 0.) ? Point2D_xy{-radialY / radialNorm, radialX / radialNorm}
                                    : Point2D_xy{radialY / radialNorm, -radialX / radialNorm};
  }

  double rho = circle.rho();
  double init_pT = std::abs(rho * 0.3 * Bz) / 1000.0; // 1000 is used to convert from m to mm
  TVector3 init_mom(tangent_xy.x * init_pT, tangent_xy.y * init_pT, 0.0);

  //  Z fit (linear s-Z): s is the signed arc length from the PCA to each hit along the direction
  // of motion, so that b is the z at the PCA and a = dz/ds = pZ / pT
  const double motionSign = (turnedAngle > 0.) ? 1. : -1.;
  double sumS = 0.0, sumZ = 0.0, sumSZ = 0.0, sumS2 = 0.0;
  double angleFromPCA = 0.;
  double previousX = radialX, previousY = radialY;
  for (std::size_t i = 0; i < N; ++i) {
    const double currentX = points_xy[i].x - circle.x0(), currentY = points_xy[i].y - circle.y0();
    angleFromPCA +=
        std::atan2(previousX * currentY - previousY * currentX, previousX * currentX + previousY * currentY);
    previousX = currentX;
    previousY = currentY;

    const double S = motionSign * angleFromPCA * std::abs(rho);
    const double Z = points_z[i];

    sumS += S;
    sumZ += Z;
    sumSZ += S * Z;
    sumS2 += S * S;
  }

  double denominator = N * sumS2 - sumS * sumS;

  double a = 0.0;
  double b = 0.0;

  if (std::abs(denominator) > 1e-12 * (N * sumS2)) {
    a = (N * sumSZ - sumS * sumZ) / denominator;
    b = (sumZ - a * sumS) / N;
  } else {
    a = 0.0;
    b = sumZ / N;
  }

  double z_PCA = b;

  init_mom.SetZ(a * init_pT);

  // Charge
  TVector3 pos(closestPoint.x, closestPoint.y, z_PCA);
  TVector3 center(circle.x0(), circle.y0(), 0.0);

  const double rx = center.X() - pos.X();
  const double ry = center.Y() - pos.Y();

  const int sign = (init_mom.X() * ry - init_mom.Y() * rx > 0) ? -1 : 1;

  const int bzSign = (Bz > 0) ? 1 : -1;
  int charge = sign * bzSign;

  // Output
  HelperInitialization helper;
  helper.Position = TVector3(closestPoint.x * dd4hep::mm, closestPoint.y * dd4hep::mm, z_PCA * dd4hep::mm); // in cm

  helper.Momentum = init_mom;
  helper.Charge = charge;

  return helper;
}

/**
 * @brief Builds the genfit::Track from the initialized state and tracker hits.
 *
 * The method performs the following steps:
 *
 * - Sets the signed particle hypothesis (including charge sign handling
 *   for leptons).
 * - Deletes any existing genfit::TrackRep and genfit::Track objects.
 * - Constructs the 6D state vector (x, y, z, px, py, pz) from m_posInit
 *   and m_momInit.
 * - Creates a genfit::RKTrackRep using the signed particle hypothesis.
 * - Instantiates a genfit::Track with the track representation,
 *   state vector, and m_covInit.
 * - Iterates over tracker hits stored in m_edm4hepTrack.
 * - Converts each hit into a Genfit measurement:
 *     - edm4hep::TrackerHitPlane: planar measurement (detID = 0)
 *     - edm4hep::SenseWireHit: wire measurement   (detID = 1)
 * - Wraps each measurement into a genfit::TrackPoint
 *   and inserts it into the genfit::Track.
 * - Terminates execution if an unsupported hit type is found.
 *
 * @param particle_hypotesis PDG code hypothesis (sign adjusted internally).
 * @param debug_lvl Debug verbosity level passed to measurement constructors.
 *
 * @note InitializeTrack() must be called before this method.
 */
void GenfitTrack::CreateGenFitTrack(int particle_hypotesis, int debug_lvl) {

  m_genfitTrack.reset();

  m_signedParticleHypothesis = particle_hypotesis;
  if (particle_hypotesis == 11 || particle_hypotesis == 13) {
    m_signedParticleHypothesis = -m_chargeHypothesis * particle_hypotesis;

  } else {
    m_signedParticleHypothesis = m_chargeHypothesis * particle_hypotesis;
  }

  // Create stateVec
  TVectorD stateVec(6);

  stateVec[0] = m_posInit.X();
  stateVec[1] = m_posInit.Y();
  stateVec[2] = m_posInit.Z();

  stateVec[3] = m_momInit.X();
  stateVec[4] = m_momInit.Y();
  stateVec[5] = m_momInit.Z();

  auto trackRep = std::make_unique<genfit::RKTrackRep>(m_signedParticleHypothesis);
  m_genfitTrack = std::make_unique<genfit::Track>(trackRep.get(), stateVec, m_covInit);
  trackRep.release();

  auto hits_for_genfit = m_edm4hepTrack.getTrackerHits();

  // Check whether the wire tracker has sectors.
  // m_dcDecoder is nullptr when the geometry has no wire tracker; in that case
  // there are no SenseWireHits either, so has_sectors is never actually consumed.
  const bool has_sectors = m_dcDecoder && (m_dcDecoder->fieldDescription().find("sector") != std::string::npos);

  int hit_idx(0);
  int detID(-1);

  // The following code creates genfit::TrackPoints from EDM4hep hits and adds them to the genfit::Track.
  //
  // GENFIT manages ownership of the entire object chain:
  // - A genfit::Track owns its TrackPoints
  // - Deleting a Track automatically deletes all associated TrackPoints
  // - Deleting a TrackPoint also releases the underlying measurement object used to create it
  for (auto hit : hits_for_genfit) {

    if (hit.isA<edm4hep::TrackerHitPlane>()) {
      detID = 0;
      auto planar_hit = hit.as<edm4hep::TrackerHitPlane>();
      GenfitInterface::PlanarMeasurement measurement(planar_hit, detID, ++hit_idx, debug_lvl);
      m_genfitTrack->insertPoint(new genfit::TrackPoint(measurement.getGenFit(), m_genfitTrack.get()));
    } else if (hit.isA<edm4hep::SenseWireHit>()) {
      detID = 1;
      auto wire_hit = hit.as<edm4hep::SenseWireHit>();
      GenfitInterface::WireMeasurement measurement(wire_hit, m_wireInfo, m_dcDecoder, has_sectors, detID, ++hit_idx,
                                                   debug_lvl);
      m_genfitTrack->insertPoint(new genfit::TrackPoint(measurement.getGenFit(), m_genfitTrack.get()));
    } else {
      throw std::runtime_error("InitializeTrack: Unknown hit type encountered - Hit will be skipped.");
    }
  }
}

/**
 * @brief Fit the Genfit track using a chosen track fitting algorithm.
 *
 * This method fits the `GenfitTrack` object using the specified fitting strategy
 * (Deterministic Annealing Filter, standard Kalman, or Kalman with reference track),
 * and updates the associated `edm4hep::Track` track states at key locations:
 * the Interaction Point (IP), the first hit, and the last hit.
 *
 * If DAF is used and `FilterHits` is enabled, track hits are filtered after fitting
 * based on their measurement weights, retaining only accepted hits in `m_fittedHits`.
 *
 * The method also computes helix parameters (d0, z0, phi, omega, tanLambda) for each
 * track state based on the fitted position and momentum, taking into account the
 * assumed charge hypothesis and magnetic field.
 *
 * @param fittedHits Output collection of fitted tracker hits after filtering (it is not updated if no filtering is
 * applied).
 * @param FitterType Fitting strategy to use (https://indico.cern.ch/event/258092/papers/1588579/files/4253-genfit.pdf):
 *        - "DAF"        : Deterministic Annealing Filter
 *        - "KALMAN"     : Standard Kalman filter
 *        - "KALMAN_REF" : Kalman filter with reference track
 * @param debug_lvl   Gaudi-compatible verbosity level for debug output
 *                       - 0 or >= 3 = silent
 *                       - 2 = fit results, track states, and fit failures
 *                       - 1 = level 2 output + detailed fitter information
 * @param Beta_init   Initial annealing parameter (only for DAF, default = 100)
 * @param Beta_final  Final annealing parameter (only for DAF, default = 0.1)
 * @param Beta_steps  Number of annealing steps (only for DAF, default = 10)
 * @param FilterHits  If true and DAF is used, applies hit filtering after fitting (default = true)
 *
 * @return true if the fit was successful, false otherwise.
 *
 * @note If any exception occurs during fitting or state extrapolation, the function
 *       returns false and does not update the track.
 */
bool GenfitTrack::Fit(edm4hep::TrackerHitPlaneCollection& fittedHits, std::string FitterType = "DAF", int debug_lvl = 0,
                      std::optional<double> Beta_init = 100., std::optional<double> Beta_final = 0.1,
                      std::optional<int> Beta_steps = 10, std::optional<bool> FilterHits = true) {

  const bool showFitDiagnostics = (debug_lvl == 1 || debug_lvl == 2);
  const bool showFitterDiagnostics = (debug_lvl == 1);

  edm4hep::Track Track_temp = m_edm4hepTrack;
  for (size_t i = 0; i < Track_temp.trackStates_size(); ++i) {

    Track_temp.getTrackStates(i) = edm4hep::TrackState();
  }

  // The navigator is process-global. GeoNavigatorStateGuard saves a backup of the navigator and
  // restores it when GeoNavigatorStateGuard is destroyed.
  // This step initalizes the navigator with the fit seed (position and momentum).
  GeoNavigatorStateGuard geoStateGuard;
  TGeoNavigator* navigator = gGeoManager->GetCurrentNavigator();
  navigator->ResetState();
  navigator->CdTop();
  navigator->FindNode(m_posInit.X(), m_posInit.Y(), m_posInit.Z()); // seed position, in cm

  // Initialize the genfit fitter
  std::unique_ptr<genfit::AbsKalmanFitter> genfitFitter = nullptr;

  if (FitterType == "DAF") {

    auto daf = std::make_unique<genfit::DAF>(true, 1e-3, 1e-3);
    daf->setAnnealingScheme(Beta_init.value(), Beta_final.value(), Beta_steps.value());
    daf->setProbCut(1e-5);
    daf->setConvergenceDeltaWeight(1e-2);

    genfitFitter = std::move(daf);

  } else if (FitterType == "KALMAN") {

    genfitFitter = std::make_unique<genfit::KalmanFitter>();

  } else if (FitterType == "KALMAN_REF") {

    genfitFitter = std::make_unique<genfit::KalmanFitterRefTrack>();

  } else {

    throw std::invalid_argument("Unknown fit method: " + FitterType);
  }

  genfitFitter->setDebugLvl(showFitterDiagnostics ? 1 : 0);

  // Process track
  genfit::Track genfitTrack = *m_genfitTrack;
  genfit::AbsTrackRep* trackRep = genfitTrack.getTrackRep(0);

  try {

    genfitFitter->processTrackWithRep(&genfitTrack, trackRep);

  } catch (const std::exception& e) {

    if (showFitDiagnostics) {
      std::cerr << "Exception during track fitting: " << e.what() << std::endl;
    }
    m_edm4hepTrack.setChi2(-1);
    m_edm4hepTrack.setNdf(-1);

    m_trackWithFit.setChi2(-1);
    m_trackWithFit.setNdf(-1);

    return false;
  }

  if (genfitFitter->isTrackFitted(&genfitTrack, trackRep)) {

    struct PendingFittedHit {
      TVector3 position;
      TMatrixDSym covariance;
      double du;
      double dv;
      TVector3 u;
      TVector3 v;
    };
    std::vector<PendingFittedHit> pendingFittedHits;

    // Hit Filtering based on measurement weights (if FitterType == "DAF" and FilterHits == true)
    if (FilterHits.value() && FitterType == "DAF") {

      int numPoints = genfitTrack.getNumPoints();
      for (int idx = 0; idx < numPoints; idx++) {

        // Retrieve the genfit::TrackPoint for this index and get its associated fitter information.
        // Each TrackPoint can have one or more assigned measurements:
        // - Planar measurements: typically 1 measurement
        // - Drift chamber hits: typically 2 measurements (left and right positions)
        //
        // The loop iterates over all measurements to check their assigned weights and determine
        // whether the hit should be accepted or discarded.
        auto point_track = genfitTrack.getPoint(idx);
        auto fitterInfo = point_track->getFitterInfo(trackRep);
        genfit::KalmanFitterInfo* kfi = static_cast<genfit::KalmanFitterInfo*>(fitterInfo);

        unsigned int nMeas = kfi->getNumMeasurements();
        bool isAccepted = false;

        for (unsigned int j = 0; j < nMeas; j++) {
          genfit::MeasurementOnPlane* mop = kfi->getMeasurementOnPlane(j);
          double weight = mop->getWeight();

          // Weight threshold: 1e-5
          // - Genfit assigns 1e-10 to measurements it discards.
          // - Exception: when left and right hits are very close (within detector resolution),
          //   both may get weight 0.5. In this case, we resolve the ambiguity by selecting the left hit.
          if (weight > 1e-5) {
            isAccepted = true;
            break;
          }
        }

        if (isAccepted) {
          // Retrieving the fitted state averages the forward and backward Kalman
          // states. This can fail for an otherwise fitted track when one point has
          // an ill-conditioned covariance matrix. Do not let such a point abort the
          // full event; omit it from the filtered-hit output instead.
          genfit::MeasuredStateOnPlane measState;
          try {
            measState = kfi->getFittedState();
          } catch (const std::exception& e) {
            if (showFitDiagnostics) {
              std::cerr << "Exception retrieving fitted hit state: " << e.what() << std::endl;
            }
            continue;
          }

          // Extract the 3D position of the fitted state
          TVector3 pos = measState.getPos();

          // Extract the measurement plane's orientation vectors
          auto planeMeas = measState.getPlane();
          auto U = planeMeas->getU(); // Plane u-direction
          auto V = planeMeas->getV(); // Plane v-direction
          auto O = planeMeas->getO(); // Plane origin

          // Extract covariance matrix in Genfit's 6D (pos+momentum) space
          TMatrixDSym covMatrix_cm_gev = measState.get6DCov();

          // Scale the covariance matrix from cm/GeV to desired mm/GeV
          TMatrixDSym covMatrix = covMatrix_cm_gev;
          for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) {
              double scale = 1.0;
              bool pos_i = (i < 3);
              bool pos_j = (j < 3);
              if (pos_i && pos_j)
                scale = 100.0; // position-position
              else if (pos_i || pos_j)
                scale = 10.0; // position-momentum
              covMatrix(i, j) *= scale;
            }
          }

          // Extract only the 3x3 position covariance submatrix
          TMatrixDSym covXYZ(3);
          for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
              covXYZ(i, j) = covMatrix(i, j);
            }
          }

          // Convert plane axes to TVector3 for error computation
          TVector3 u(U.X(), U.Y(), U.Z());
          TVector3 v(V.X(), V.Y(), V.Z());

          // Convert plane axes to TVectorD for similarity calculation with covariance
          TVectorD uVec(3);
          uVec[0] = U.X();
          uVec[1] = U.Y();
          uVec[2] = U.Z();
          TVectorD vVec(3);
          vVec[0] = V.X();
          vVec[1] = V.Y();
          vVec[2] = V.Z();

          // Compute variances along plane directions using covariance similarity
          double var_u = covXYZ.Similarity(uVec);
          double var_v = covXYZ.Similarity(vVec);

          // Convert variance to standard deviation (errors)
          double err_u = std::sqrt(var_u);
          double err_v = std::sqrt(var_v);

          pendingFittedHits.push_back({pos, covXYZ, err_u, err_v, u, v});
        }
      }
    }

    // getFittedState() averages the forward/backward Kalman states and can throw
    // a std::exception (e.g. an ill-conditioned covariance)
    genfit::MeasuredStateOnPlane fittedState;

    // TrackState at the first hit. The reference point is the corresponding
    // digi-hit position; UpdateTrackState moves the fitted state to the
    // transverse PCA with respect to that pivot.
    edm4hep::TrackState trackStateFirstHit;
    try {
      fittedState = genfitTrack.getFittedState();
      trackStateFirstHit = UpdateTrackState(fittedState, m_firstHitReferencePoint, edm4hep::TrackState::AtFirstHit);
    } catch (const std::exception& e) {
      if (showFitDiagnostics) {
        std::cerr << "Exception creating TrackState at first hit: " << e.what() << std::endl;
      }
      m_edm4hepTrack.setChi2(-1);
      m_edm4hepTrack.setNdf(-1);
      m_trackWithFit.setChi2(-1);
      m_trackWithFit.setNdf(-1);

      return false;
    }

    // TrackState at the last hit, using the last digi-hit position as pivot.
    edm4hep::TrackState trackStateLastHit;
    try {
      fittedState = genfitTrack.getFittedState(genfitTrack.getNumPoints() - 1);
      trackStateLastHit = UpdateTrackState(fittedState, m_lastHitReferencePoint, edm4hep::TrackState::AtLastHit);
    } catch (const std::exception& e) {
      if (showFitDiagnostics) {
        std::cerr << "Exception creating TrackState at last hit: " << e.what() << std::endl;
      }
      m_edm4hepTrack.setChi2(-1);
      m_edm4hepTrack.setNdf(-1);
      m_trackWithFit.setChi2(-1);
      m_trackWithFit.setNdf(-1);

      return false;
    }

    // TrackState at the nominal IP. m_vpReferencePoint is used as pivot point
    genfit::TrackPoint* tp = genfitTrack.getPointWithFitterInfo(0);
    auto* fi = static_cast<genfit::KalmanFitterInfo*>(tp->getFitterInfo(trackRep));
    edm4hep::TrackState trackStateIP;

    try {
      fittedState = fi->getFittedState(true);
      trackStateIP = UpdateTrackState(
          fittedState, m_vpReferencePoint,
          edm4hep::TrackState::AtIP); // N.B. trackState does not carry meaningful information for displaced tracks
    } catch (const std::exception& e) {
      if (showFitDiagnostics) {
        std::cerr << "Exception creating TrackState at IP: " << e.what() << std::endl;
      }

      m_edm4hepTrack.setChi2(-1);
      m_edm4hepTrack.setNdf(-1);
      m_trackWithFit.setChi2(-1);
      m_trackWithFit.setNdf(-1);

      return false;
    }

    // Commit fitted hits only after all operations that can make the fit fail have succeeded.
    for (const auto& pendingHit : pendingFittedHits) {
      auto hit3D = fittedHits.create();
      hit3D.setPosition(edm4hep::Vector3d(pendingHit.position.X() / dd4hep::mm, pendingHit.position.Y() / dd4hep::mm,
                                          pendingHit.position.Z() / dd4hep::mm));
      hit3D.setCovMatrix({
          static_cast<float>(pendingHit.covariance(0, 0)), // xx
          static_cast<float>(pendingHit.covariance(1, 0)), // yx
          static_cast<float>(pendingHit.covariance(1, 1)), // yy
          static_cast<float>(pendingHit.covariance(2, 0)), // zx
          static_cast<float>(pendingHit.covariance(2, 1)), // zy
          static_cast<float>(pendingHit.covariance(2, 2))  // zz
      });
      hit3D.setDu(pendingHit.du);
      hit3D.setDv(pendingHit.dv);
      hit3D.setU({static_cast<float>(pendingHit.u.X()), static_cast<float>(pendingHit.u.Y())});
      hit3D.setV({static_cast<float>(pendingHit.v.X()), static_cast<float>(pendingHit.v.Y())});

      m_trackWithFit.addToTrackerHits(hit3D);
    }

    if (showFitDiagnostics) {

      std::cout << "GenfitTrack    DEBUG : TrackState at IP: " << std::endl;
      std::cout << "GenfitTrack    DEBUG :  D0: " << trackStateIP.D0 << " mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  Z0: " << trackStateIP.Z0 << " mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  phi: " << trackStateIP.phi << " rad" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  omega: " << trackStateIP.omega << " 1/mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  tanLambda: " << trackStateIP.tanLambda << std::endl;
      std::cout << "GenfitTrack    DEBUG :  location: " << trackStateIP.location << std::endl;
      std::cout << "GenfitTrack    DEBUG :  reference point: (" << trackStateIP.referencePoint.x << ", "
                << trackStateIP.referencePoint.y << ", " << trackStateIP.referencePoint.z << ") mm" << std::endl;

      std::cout << "\nGenfitTrack   DEBUG : TrackState at First Hit: " << std::endl;
      std::cout << "GenfitTrack    DEBUG :  D0: " << trackStateFirstHit.D0 << " mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  Z0: " << trackStateFirstHit.Z0 << " mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  phi: " << trackStateFirstHit.phi << " rad" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  omega: " << trackStateFirstHit.omega << " 1/mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  tanLambda: " << trackStateFirstHit.tanLambda << std::endl;
      std::cout << "GenfitTrack    DEBUG :  location: " << trackStateFirstHit.location << std::endl;
      std::cout << "GenfitTrack    DEBUG :  reference point: (" << trackStateFirstHit.referencePoint.x << ", "
                << trackStateFirstHit.referencePoint.y << ", " << trackStateFirstHit.referencePoint.z << ") mm"
                << std::endl;

      std::cout << "\nGenfitTrack   DEBUG : TrackState at Last Hit: " << std::endl;
      std::cout << "GenfitTrack    DEBUG :  D0: " << trackStateLastHit.D0 << " mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  Z0: " << trackStateLastHit.Z0 << " mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  phi: " << trackStateLastHit.phi << " rad" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  omega: " << trackStateLastHit.omega << " 1/mm" << std::endl;
      std::cout << "GenfitTrack    DEBUG :  tanLambda: " << trackStateLastHit.tanLambda << std::endl;
      std::cout << "GenfitTrack    DEBUG :  location: " << trackStateLastHit.location << std::endl;
      std::cout << "GenfitTrack    DEBUG :  reference point: (" << trackStateLastHit.referencePoint.x << ", "
                << trackStateLastHit.referencePoint.y << ", " << trackStateLastHit.referencePoint.z << ") mm\n"
                << std::endl;
    }

    m_edm4hepTrack.addToTrackStates(trackStateIP);
    m_edm4hepTrack.addToTrackStates(trackStateFirstHit);
    m_edm4hepTrack.addToTrackStates(trackStateLastHit);

    m_trackWithFit.addToTrackStates(trackStateIP);
    m_trackWithFit.addToTrackStates(trackStateFirstHit);
    m_trackWithFit.addToTrackStates(trackStateLastHit);

    m_edm4hepTrack.setChi2(genfitTrack.getFitStatus()->getChi2());
    m_edm4hepTrack.setNdf(genfitTrack.getFitStatus()->getNdf());

    m_trackWithFit.setChi2(genfitTrack.getFitStatus()->getChi2());
    m_trackWithFit.setNdf(genfitTrack.getFitStatus()->getNdf());

    return true;

  } else {
    m_edm4hepTrack.setChi2(-1);
    m_edm4hepTrack.setNdf(-1);

    m_trackWithFit.setChi2(-1);
    m_trackWithFit.setNdf(-1);

    return false;
  }
}

/**
 * @brief Fit the track with a fallback chain of hit selections (copy of Fit).
 *
 * The attempts are tried in this order and the first accepted fit is kept:
 *   0. z-based first arc: OrderHitsByZ, cut to the first arc;
 *   1. trajectory-based first arc: OrderHitsByTrajectory, cut to the first arc;
 *   2. phi-based first arc: OrderHitsByPhiLocal, cut to the first arc;
 *   3. z-phi chain: OrderHitsByZPhiLocal, cut to the first arc (the chain);
 *   4. dominant-circle inliers: SelectCircleInliers (3 mm) of the z-based first arc of 0;
 *   5. silicon only: the TrackerHitPlane hits, ordered by OrderByNeighbouringDistance;
 *   6. z-based first arc (as 0) without the GENFIT material effects.
 *
 * Each attempt starts from all the hits of the input track. The hits it selects replace the
 * hits of m_edm4hepTrack, the seed is recomputed on them by InitializeTrack() (LimitHits off,
 * IP reference point reset to its value on entry), the genfit::Track is rebuilt by
 * CreateGenFitTrack() and fitted as in Fit(). An attempt is skipped if it selects fewer than 3
 * hits, if its seed cannot be computed, or if it repeats the hits (and material setting) of an
 * attempt already run (the fit is deterministic, so it would fail again).
 *
 * A fit is accepted if it converges with chi2 > 0, ndf > 0 and chi2/ndf <= MaxChi2Ndf (no cut if
 * MaxChi2Ndf <= 0), and if the track states at the IP, first hit and last hit can be built. The
 * fitted hits and the track states are committed only for the accepted fit, so the rejected
 * attempts leave nothing in fittedHits. The output tracks carry the chi2, ndf and track states
 * of the accepted fit:
 *   - m_edm4hepTrack (GetTrack_edm4hep()): all the hits of the input track, also those not used
 *     by the fit (e.g. the later turns of a looper, or the drift chamber hits of a silicon-only fit);
 *   - m_trackWithFit (GetTrackWithFit_edm4hep()): only the filtered hits of the fit.
 *
 * @param fittedHits Output collection of fitted tracker hits after filtering (DAF and FilterHits only).
 * @param particle_hypotesis PDG code hypothesis passed to CreateGenFitTrack().
 * @param FitterType "DAF", "KALMAN" or "KALMAN_REF" (see Fit()).
 * @param debug_lvl  0 or >= 3 = silent; 2 = attempts, fit results and failures; 1 = level 2 + fitter output.
 * @param Beta_init  Initial annealing parameter (DAF only).
 * @param Beta_final Final annealing parameter (DAF only).
 * @param Beta_steps Number of annealing steps (DAF only).
 * @param FilterHits If true and DAF is used, keep only the hits with a weight > 1e-5.
 * @param MaxChi2Ndf Maximum chi2/ndf of an accepted fit (no cut if <= 0).
 * @param RadiusForDisplacedTracking radius [cm] of the prompt region, used by the orderings and
 *        by InitializeTrack() (see InitializeTrack()).
 * @param UseFirstHitAsReference, InitializationType, TrackStateLocation, Init_position,
 *        Init_momentum, sigma_d0, sigma_phi, omega_factor, z0_factor, sigma_tanLambda
 *        seed configuration, passed to InitializeTrack() (see InitializeTrack()).
 *
 * @return true if one of the attempts was accepted, false otherwise (chi2 = ndf = -1).
 */
bool GenfitTrack::FitFallBack(edm4hep::TrackerHitPlaneCollection& fittedHits, int particle_hypotesis,
                              std::string FitterType, int debug_lvl, std::optional<double> Beta_init,
                              std::optional<double> Beta_final, std::optional<int> Beta_steps,
                              std::optional<bool> FilterHits, double MaxChi2Ndf, double RadiusForDisplacedTracking,
                              bool UseFirstHitAsReference, int InitializationType,
                              std::optional<int> TrackStateLocation, std::optional<TVector3> Init_position,
                              std::optional<TVector3> Init_momentum, std::optional<double> sigma_d0,
                              std::optional<double> sigma_phi, std::optional<double> omega_factor,
                              std::optional<double> z0_factor, std::optional<double> sigma_tanLambda) {

  const bool showFitDiagnostics = (debug_lvl == 1 || debug_lvl == 2);
  const bool showFitterDiagnostics = (debug_lvl == 1);

  // All the hits of the input track: the orderings take indices into the hits of m_edm4hepTrack
  edm4hep::MutableTrack allHitsTrack;
  for (const auto& hit : m_originalTrack.getTrackerHits()) {
    allHitsTrack.addToTrackerHits(hit);
  }
  const std::size_t nAllHits = allHitsTrack.getTrackerHits().size();
  std::vector<std::size_t> allIndices(nAllHits);
  std::iota(allIndices.begin(), allIndices.end(), std::size_t{0});

  // InitializeTrack() may move the IP reference point to the first hit: each attempt starts from this value
  const TVector3 vpReferencePointOnEntry = m_vpReferencePoint;

  // Fallback chain: {description, ordering (0 = z, 1 = trajectory, 2 = phi_local, 3 = silicon only,
  // 4 = dominant-circle inliers of the z-based first arc, 5 = z-phi chain), no material}
  struct FallbackAttempt {
    std::string description;
    int ordering;
    bool noMaterial;
  };
  const std::vector<FallbackAttempt> attempts = {
      {"the z-based first arc", 0, false},                         // 0
      {"the trajectory-based first arc", 1, false},                // 1
      {"the phi-based first arc", 2, false},                       // 2
      {"the z-phi chain", 5, false},                               // 3
      {"the dominant-circle inliers", 4, false},                   // 4
      {"the silicon hits only", 3, false},                         // 5
      {"the z-based first arc without material effects", 0, true}, // 6
  };

  // Hit selections already fitted (with their material setting): a repeated selection is skipped
  std::vector<std::pair<std::vector<std::size_t>, bool>> fittedSelections;

  for (const auto& attempt : attempts) {

    if (showFitDiagnostics) {
      std::cout << "GenfitTrack: fallback fit with " << attempt.description << std::endl;
    }

    // -------------------------
    // Hit selection
    // -------------------------
    m_edm4hepTrack = allHitsTrack;
    std::vector<std::size_t> selected;
    if (attempt.ordering == 0) {
      selected = OrderHitsByZ(allIndices, RadiusForDisplacedTracking, true);
    } else if (attempt.ordering == 1) {
      selected = OrderHitsByTrajectory(allIndices, RadiusForDisplacedTracking, true);
    } else if (attempt.ordering == 2) {
      selected = OrderHitsByPhiLocal(allIndices, RadiusForDisplacedTracking, true);
    } else if (attempt.ordering == 5) {
      selected = OrderHitsByZPhiLocal(allIndices, RadiusForDisplacedTracking, true);
    } else if (attempt.ordering == 4) {
      selected = SelectCircleInliers(OrderHitsByZ(allIndices, RadiusForDisplacedTracking, true), 3.);
    } else {
      const auto hits = allHitsTrack.getTrackerHits();
      std::vector<std::size_t> siliconIndices;
      for (std::size_t i = 0; i < nAllHits; ++i) {
        if (hits[i].isA<edm4hep::TrackerHitPlane>()) {
          siliconIndices.push_back(i);
        }
      }
      selected = OrderByNeighbouringDistance(siliconIndices, RadiusForDisplacedTracking, false);
    }

    if (selected.size() < 3) {
      if (showFitDiagnostics) {
        std::cout << "GenfitTrack: " << selected.size() << " hits selected, attempt skipped" << std::endl;
      }
      continue;
    }

    const std::pair<std::vector<std::size_t>, bool> selection{selected, attempt.noMaterial};
    if (std::find(fittedSelections.begin(), fittedSelections.end(), selection) != fittedSelections.end()) {
      if (showFitDiagnostics) {
        std::cout << "GenfitTrack: same hits as a failed attempt, attempt skipped" << std::endl;
      }
      continue;
    }
    fittedSelections.push_back(selection);

    // Track with the selected hits, in the selected order
    {
      const auto hits = allHitsTrack.getTrackerHits();
      m_edm4hepTrack = edm4hep::MutableTrack();
      for (const std::size_t idx : selected) {
        m_edm4hepTrack.addToTrackerHits(hits[idx]);
      }
      const auto first = hits[selected.front()].getPosition();
      const auto last = hits[selected.back()].getPosition();
      m_firstHitReferencePoint = TVector3(first.x * dd4hep::mm, first.y * dd4hep::mm, first.z * dd4hep::mm);
      m_lastHitReferencePoint = TVector3(last.x * dd4hep::mm, last.y * dd4hep::mm, last.z * dd4hep::mm);
    }

    // -------------------------
    // Seed and genfit::Track
    // -------------------------
    m_vpReferencePoint = vpReferencePointOnEntry;
    try {
      InitializeTrack(RadiusForDisplacedTracking, UseFirstHitAsReference, false, InitializationType, TrackStateLocation,
                      Init_position, Init_momentum, std::nullopt, std::nullopt, sigma_d0, sigma_phi, omega_factor,
                      z0_factor, sigma_tanLambda);
      CreateGenFitTrack(particle_hypotesis, showFitDiagnostics ? 1 : 0);
    } catch (const std::exception& e) {
      if (showFitDiagnostics) {
        std::cerr << "Exception during the seed of the fallback fit: " << e.what() << std::endl;
      }
      continue;
    }

    if (showFitDiagnostics) {
      std::cout << "GenfitTrack: " << selected.size() << " / " << nAllHits << " hits, seed position [mm]: ("
                << m_posInit.X() / dd4hep::mm << ", " << m_posInit.Y() / dd4hep::mm << ", "
                << m_posInit.Z() / dd4hep::mm << "), momentum [GeV/c]: (" << m_momInit.X() << ", " << m_momInit.Y()
                << ", " << m_momInit.Z() << "), charge " << m_chargeHypothesis << std::endl;
    }

    // -------------------------
    // Fit (as in Fit())
    // -------------------------

    // The navigator is process-global. GeoNavigatorStateGuard saves a backup of the navigator and
    // restores it when GeoNavigatorStateGuard is destroyed.
    // This step initalizes the navigator with the fit seed (position and momentum).
    GeoNavigatorStateGuard geoStateGuard;
    TGeoNavigator* navigator = gGeoManager->GetCurrentNavigator();
    navigator->ResetState();
    navigator->CdTop();
    navigator->FindNode(m_posInit.X(), m_posInit.Y(), m_posInit.Z()); // seed position, in cm

    // Material effects off for this attempt, restored when the attempt ends
    struct NoMaterialGuard {
      genfit::MaterialEffects* effects;
      bool active;
      explicit NoMaterialGuard(bool on) : effects(genfit::MaterialEffects::getInstance()), active(on) {
        if (active) {
          effects->setNoEffects(true);
        }
      }
      ~NoMaterialGuard() {
        if (active) {
          effects->setNoEffects(false);
        }
      }
    } noMaterialGuard(attempt.noMaterial);

    // Initialize the genfit fitter
    std::unique_ptr<genfit::AbsKalmanFitter> genfitFitter = nullptr;

    if (FitterType == "DAF") {

      auto daf = std::make_unique<genfit::DAF>(true, 1e-3, 1e-3);
      daf->setAnnealingScheme(Beta_init.value(), Beta_final.value(), Beta_steps.value());
      daf->setProbCut(1e-5);
      daf->setConvergenceDeltaWeight(1e-2);

      genfitFitter = std::move(daf);

    } else if (FitterType == "KALMAN") {

      genfitFitter = std::make_unique<genfit::KalmanFitter>();

    } else if (FitterType == "KALMAN_REF") {

      genfitFitter = std::make_unique<genfit::KalmanFitterRefTrack>();

    } else {

      throw std::invalid_argument("Unknown fit method: " + FitterType);
    }

    genfitFitter->setDebugLvl(showFitterDiagnostics ? 1 : 0);

    // Process track
    genfit::Track genfitTrack = *m_genfitTrack;
    genfit::AbsTrackRep* trackRep = genfitTrack.getTrackRep(0);

    try {

      genfitFitter->processTrackWithRep(&genfitTrack, trackRep);

    } catch (const std::exception& e) {

      if (showFitDiagnostics) {
        std::cerr << "Exception during track fitting: " << e.what() << std::endl;
      }
      continue;
    }

    if (!genfitFitter->isTrackFitted(&genfitTrack, trackRep)) {
      if (showFitDiagnostics) {
        std::cout << "GenfitTrack: fit FAILED" << std::endl;
      }
      continue;
    }

    // Acceptance: a converged fit with a non-positive chi2 or ndf carries no fit-quality
    // information; a fit above MaxChi2Ndf counts as failed
    const double chi2 = genfitTrack.getFitStatus()->getChi2();
    const double ndf = genfitTrack.getFitStatus()->getNdf();
    if (chi2 <= 0. || ndf <= 0. || (MaxChi2Ndf > 0. && chi2 / ndf > MaxChi2Ndf)) {
      if (showFitDiagnostics) {
        std::cout << "GenfitTrack: fit rejected (chi2 = " << chi2 << ", ndf = " << ndf << ")" << std::endl;
      }
      continue;
    }

    struct PendingFittedHit {
      TVector3 position;
      TMatrixDSym covariance;
      double du;
      double dv;
      TVector3 u;
      TVector3 v;
    };
    std::vector<PendingFittedHit> pendingFittedHits;

    // Hit Filtering based on measurement weights (if FitterType == "DAF" and FilterHits == true)
    if (FilterHits.value() && FitterType == "DAF") {

      int numPoints = genfitTrack.getNumPoints();
      for (int idx = 0; idx < numPoints; idx++) {

        // Retrieve the genfit::TrackPoint for this index and get its associated fitter information.
        // Each TrackPoint can have one or more assigned measurements:
        // - Planar measurements: typically 1 measurement
        // - Drift chamber hits: typically 2 measurements (left and right positions)
        //
        // The loop iterates over all measurements to check their assigned weights and determine
        // whether the hit should be accepted or discarded.
        auto point_track = genfitTrack.getPoint(idx);
        auto fitterInfo = point_track->getFitterInfo(trackRep);
        genfit::KalmanFitterInfo* kfi = static_cast<genfit::KalmanFitterInfo*>(fitterInfo);

        unsigned int nMeas = kfi->getNumMeasurements();
        bool isAccepted = false;

        for (unsigned int j = 0; j < nMeas; j++) {
          genfit::MeasurementOnPlane* mop = kfi->getMeasurementOnPlane(j);
          double weight = mop->getWeight();

          // Weight threshold: 1e-5
          // - Genfit assigns 1e-10 to measurements it discards.
          // - Exception: when left and right hits are very close (within detector resolution),
          //   both may get weight 0.5. In this case, we resolve the ambiguity by selecting the left hit.
          if (weight > 1e-5) {
            isAccepted = true;
            break;
          }
        }

        if (isAccepted) {
          // Retrieving the fitted state averages the forward and backward Kalman
          // states. This can fail for an otherwise fitted track when one point has
          // an ill-conditioned covariance matrix. Do not let such a point abort the
          // full event; omit it from the filtered-hit output instead.
          genfit::MeasuredStateOnPlane measState;
          try {
            measState = kfi->getFittedState();
          } catch (const std::exception& e) {
            if (showFitDiagnostics) {
              std::cerr << "Exception retrieving fitted hit state: " << e.what() << std::endl;
            }
            continue;
          }

          // Extract the 3D position of the fitted state
          TVector3 pos = measState.getPos();

          // Extract the measurement plane's orientation vectors
          auto planeMeas = measState.getPlane();
          auto U = planeMeas->getU(); // Plane u-direction
          auto V = planeMeas->getV(); // Plane v-direction

          // Extract covariance matrix in Genfit's 6D (pos+momentum) space
          TMatrixDSym covMatrix_cm_gev = measState.get6DCov();

          // Scale the covariance matrix from cm/GeV to desired mm/GeV
          TMatrixDSym covMatrix = covMatrix_cm_gev;
          for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) {
              double scale = 1.0;
              bool pos_i = (i < 3);
              bool pos_j = (j < 3);
              if (pos_i && pos_j)
                scale = 100.0; // position-position
              else if (pos_i || pos_j)
                scale = 10.0; // position-momentum
              covMatrix(i, j) *= scale;
            }
          }

          // Extract only the 3x3 position covariance submatrix
          TMatrixDSym covXYZ(3);
          for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
              covXYZ(i, j) = covMatrix(i, j);
            }
          }

          // Convert plane axes to TVector3 for error computation
          TVector3 u(U.X(), U.Y(), U.Z());
          TVector3 v(V.X(), V.Y(), V.Z());

          // Convert plane axes to TVectorD for similarity calculation with covariance
          TVectorD uVec(3);
          uVec[0] = U.X();
          uVec[1] = U.Y();
          uVec[2] = U.Z();
          TVectorD vVec(3);
          vVec[0] = V.X();
          vVec[1] = V.Y();
          vVec[2] = V.Z();

          // Compute variances along plane directions using covariance similarity
          double var_u = covXYZ.Similarity(uVec);
          double var_v = covXYZ.Similarity(vVec);

          // Convert variance to standard deviation (errors)
          double err_u = std::sqrt(var_u);
          double err_v = std::sqrt(var_v);

          pendingFittedHits.push_back({pos, covXYZ, err_u, err_v, u, v});
        }
      }
    }

    // getFittedState() averages the forward/backward Kalman states and can throw
    // a std::exception (e.g. an ill-conditioned covariance)
    genfit::MeasuredStateOnPlane fittedState;
    edm4hep::TrackState trackStateFirstHit;
    edm4hep::TrackState trackStateLastHit;
    edm4hep::TrackState trackStateIP;

    try {
      // TrackState at the first hit. The reference point is the corresponding
      // digi-hit position; UpdateTrackState moves the fitted state to the
      // transverse PCA with respect to that pivot.
      fittedState = genfitTrack.getFittedState();
      trackStateFirstHit = UpdateTrackState(fittedState, m_firstHitReferencePoint, edm4hep::TrackState::AtFirstHit);

      // TrackState at the last hit, using the last digi-hit position as pivot.
      fittedState = genfitTrack.getFittedState(genfitTrack.getNumPoints() - 1);
      trackStateLastHit = UpdateTrackState(fittedState, m_lastHitReferencePoint, edm4hep::TrackState::AtLastHit);

      // TrackState at the nominal IP. m_vpReferencePoint is used as pivot point
      genfit::TrackPoint* tp = genfitTrack.getPointWithFitterInfo(0);
      auto* fi = static_cast<genfit::KalmanFitterInfo*>(tp->getFitterInfo(trackRep));
      fittedState = fi->getFittedState(true);
      trackStateIP = UpdateTrackState(
          fittedState, m_vpReferencePoint,
          edm4hep::TrackState::AtIP); // N.B. trackState does not carry meaningful information for displaced tracks
    } catch (const std::exception& e) {
      if (showFitDiagnostics) {
        std::cerr << "Exception creating the TrackStates: " << e.what() << std::endl;
      }
      continue;
    }

    // Commit fitted hits only after all operations that can make the fit fail have succeeded.
    for (const auto& pendingHit : pendingFittedHits) {
      auto hit3D = fittedHits.create();
      hit3D.setPosition(edm4hep::Vector3d(pendingHit.position.X() / dd4hep::mm, pendingHit.position.Y() / dd4hep::mm,
                                          pendingHit.position.Z() / dd4hep::mm));
      hit3D.setCovMatrix({
          static_cast<float>(pendingHit.covariance(0, 0)), // xx
          static_cast<float>(pendingHit.covariance(1, 0)), // yx
          static_cast<float>(pendingHit.covariance(1, 1)), // yy
          static_cast<float>(pendingHit.covariance(2, 0)), // zx
          static_cast<float>(pendingHit.covariance(2, 1)), // zy
          static_cast<float>(pendingHit.covariance(2, 2))  // zz
      });
      hit3D.setDu(pendingHit.du);
      hit3D.setDv(pendingHit.dv);
      hit3D.setU({static_cast<float>(pendingHit.u.X()), static_cast<float>(pendingHit.u.Y())});
      hit3D.setV({static_cast<float>(pendingHit.v.X()), static_cast<float>(pendingHit.v.Y())});

      m_trackWithFit.addToTrackerHits(hit3D);
    }

    if (showFitDiagnostics) {
      std::cout << "GenfitTrack: fit accepted with " << attempt.description << " (chi2 = " << chi2 << ", ndf = " << ndf
                << ")" << std::endl;
      std::cout << "GenfitTrack    DEBUG : TrackState at IP: D0 " << trackStateIP.D0 << " mm, Z0 " << trackStateIP.Z0
                << " mm, phi " << trackStateIP.phi << " rad, omega " << trackStateIP.omega << " 1/mm, tanLambda "
                << trackStateIP.tanLambda << std::endl;
    }

    // The output track keeps all the hits of the input track; only the filtered-hit track is
    // restricted to the hits of the fit
    m_edm4hepTrack = allHitsTrack;
    m_edm4hepTrack.addToTrackStates(trackStateIP);
    m_edm4hepTrack.addToTrackStates(trackStateFirstHit);
    m_edm4hepTrack.addToTrackStates(trackStateLastHit);

    m_trackWithFit.addToTrackStates(trackStateIP);
    m_trackWithFit.addToTrackStates(trackStateFirstHit);
    m_trackWithFit.addToTrackStates(trackStateLastHit);

    m_edm4hepTrack.setChi2(chi2);
    m_edm4hepTrack.setNdf(ndf);

    m_trackWithFit.setChi2(chi2);
    m_trackWithFit.setNdf(ndf);

    return true;
  }

  m_edm4hepTrack = allHitsTrack;
  m_edm4hepTrack.setChi2(-1);
  m_edm4hepTrack.setNdf(-1);

  m_trackWithFit.setChi2(-1);
  m_trackWithFit.setNdf(-1);

  return false;
}

/**
 * @brief Propagation of the covariance matrix from helix-parameter representation to Cartesian coordinate
 * representation
 *
 * @param C_helix Covariance matrix in native EDM4hep helix units: (mm, rad, 1/mm, mm, dimensionless)
 * @param positionCm Nominal Cartesian position in GENFIT cm.
 * @param momentumGeV Nominal Cartesian momentum in GeV.
 * @param referencePointCm Reference point in GENFIT cm.
 * @param charge Charge hypothesis.
 * @param magneticFieldTesla Longitudinal magnetic field in T.
 *
 * @return Covariance matrix in cartesian-basis (cm and GeV units)
 */
TMatrixDSym GenfitTrack::InitialCovarianceMatrixHelixToCartesian(const TMatrixDSym& C_helix, const TVector3& positionCm,
                                                                 const TVector3& momentumGeV,
                                                                 const TVector3& referencePointCm, int charge,
                                                                 double magneticFieldTesla) {

  const double px = momentumGeV.X();
  const double py = momentumGeV.Y();
  const double pz = momentumGeV.Z();
  const double pt = momentumGeV.Perp();
  const double phi = momentumGeV.Phi();
  const double xMm = positionCm.X() / dd4hep::mm;
  const double yMm = positionCm.Y() / dd4hep::mm;
  const double referenceXMm = referencePointCm.X() / dd4hep::mm;
  const double referenceYMm = referencePointCm.Y() / dd4hep::mm;
  const double d0Mm = -(xMm - referenceXMm) * std::sin(phi) + (yMm - referenceYMm) * std::cos(phi);
  const double omegaPerMm =
      (magneticFieldTesla * charge < 0. ? -1. : 1.) * std::abs(ConversionUnits::a_lcio * magneticFieldTesla / pt);

  // --- Jacobian (6x5) ---
  TMatrixD J(6, 5);
  J.Zero();

  // These definitions are taken from
  // https://flc.desy.de/lcnotes/notes/localfsExplorer_read?currentPath=/afs/desy.de/group/flc/lcnotes/LC-DET-2006-004.pdf
  //
  // d0 = -(x_PCA - Xr)*sin(phi0) + (y_PCA - Yr)*cos(phi0)
  // => x_PCA = Xr - d0*sin(phi0), y_PCA = Yr + d0*cos(phi0)   [all in mm]

  J(0, 0) = -sin(phi);        // dx / dd0
  J(0, 1) = -d0Mm * cos(phi); // dx / dphi0
  J(0, 2) = 0.0;              // dx / domega
  J(0, 3) = 0.0;              // dx / dz0
  J(0, 4) = 0.0;              // dx / dtanLambda

  J(1, 0) = cos(phi);         // dy / dd0
  J(1, 1) = -d0Mm * sin(phi); // dy / dphi0
  J(1, 2) = 0.0;              // dy / domega
  J(1, 3) = 0.0;              // dy / dz0
  J(1, 4) = 0.0;              // dy / dtanLambda

  // z = z_PCA = z0 + P^r_z   [mm]
  J(2, 0) = 0.0; // dz / dd0
  J(2, 1) = 0.0; // dz / dphi0
  J(2, 2) = 0.0; // dz / domega
  J(2, 3) = 1.0; // dz / dz0
  J(2, 4) = 0.0; // dz / dtanLambda

  // px = pt * cos(phi)
  J(3, 0) = 0.0;              // dpx / dd0
  J(3, 1) = -py;              // dpx / dphi0
  J(3, 2) = -px / omegaPerMm; // dpx / domega
  J(3, 3) = 0.0;              // dpx / dz0
  J(3, 4) = 0.0;              // dpx / dtanLambda

  // py = pt * sin(phi)
  J(4, 0) = 0.0;              // dpy / dd0
  J(4, 1) = px;               // dpy / dphi0
  J(4, 2) = -py / omegaPerMm; // dpy / domega
  J(4, 3) = 0.0;              // dpy / dz0
  J(4, 4) = 0.0;              // dpy / dtanLambda

  // pz = pt * tanLambda
  J(5, 0) = 0.0;              // dpz / dd0
  J(5, 1) = 0.0;              // dpz / dphi0
  J(5, 2) = -pz / omegaPerMm; // dpz / domega
  J(5, 3) = 0.0;              // dpz / dz0
  J(5, 4) = pt;               // dpz / dtanLambda

  // --- Compute C_cart = J * C_helix * J^T   (positions in mm, momenta in GeV) ---
  TMatrixD Jt(TMatrixD::kTransposed, J);
  TMatrixD tmp = J * C_helix * Jt;

  // Convert position-related blocks back from mm to cm, to match Position_cm's units
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      tmp(i, j) *= dd4hep::mm * dd4hep::mm;
    }
  }
  for (int i = 0; i < 3; ++i) {
    for (int j = 3; j < 6; ++j) {
      tmp(i, j) *= dd4hep::mm;
      tmp(j, i) *= dd4hep::mm;
    }
  }

  TMatrixDSym C_cart(6);
  C_cart.Zero();
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j <= i; ++j) {
      C_cart(i, j) = tmp(i, j);
    }
  }
  for (int i = 0; i < 6; ++i) {
    for (int j = i + 1; j < 6; ++j) {
      C_cart(i, j) = C_cart(j, i);
    }
  }

  return C_cart;
}

/**
 * @brief Propagation of the covariance matrix from cartesian-parameter representation to Helix coordinate
 * representation
 *
 * @param C_cartesian    Covariance Matrix in cartesian-basis (cm and GeV units)
 * @param Position_cm    Inizial Position in cm
 * @param Momentum_gev   Initial Momentum in gev/c
 * @param RefPoint_cm    Reference position (e.g. IP)
 * @param Charge         Charge hypothesis
 * @param Bz             Bz
 *
 * @return Covariance matrix in helix-basis (mm and GeV units)
 */
TMatrixDSym GenfitTrack::CovarianceMatrixCartesianToHelix(const TMatrixDSym& C_cartesian, // 6x6
                                                          TVector3 Position_cm, TVector3 Momentum_gev,
                                                          TVector3 RefPoint_cm, int Charge, double Bz) {

  double px = Momentum_gev.X();
  double py = Momentum_gev.Y();
  double pz = Momentum_gev.Z();

  double x_PCA_mm = Position_cm.X() / dd4hep::mm;
  double y_PCA_mm = Position_cm.Y() / dd4hep::mm;
  double RefX_mm = RefPoint_cm.X() / dd4hep::mm;
  double RefY_mm = RefPoint_cm.Y() / dd4hep::mm;

  double pt = Momentum_gev.Perp();
  double pt2 = std::pow(pt, 2);

  double phi0 = std::atan2(py, px);
  double tanLambda = pz / pt;
  double omega = (Bz * Charge < 0 ? -1.0 : 1.0) * std::abs(ConversionUnits::a_lcio * Bz / pt); // in 1/mm

  // Convert covariance matrix from cm/GeV to mm/GeV
  TMatrixDSym C_cart(C_cartesian);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      C_cart(i, j) *= 1 / (dd4hep::mm * dd4hep::mm);
    }
  }
  for (int i = 0; i < 3; ++i) {
    for (int j = 3; j < 6; ++j) {
      C_cart(i, j) *= 1 / dd4hep::mm;
      C_cart(j, i) *= 1 / dd4hep::mm;
    }
  }

  // --- Jacobian (5x6) ---
  TMatrixD J(5, 6);
  J.Zero();

  // These definitions are taken from
  // https://flc.desy.de/lcnotes/notes/localfsExplorer_read?currentPath=/afs/desy.de/group/flc/lcnotes/LC-DET-2006-004.pdf

  // d0 = -(x - Xr)*sin(phi0) + (y - Yr)*cos(phi0)
  J(0, 0) = -sin(phi0); // dd0 / dx
  J(0, 1) = cos(phi0);  // dd0 / dy
  J(0, 2) = 0.0;        // dd0 / dz

  // chain rule via phi0 = atan2(py, px)
  double dd0_dphi = (RefX_mm - x_PCA_mm) * cos(phi0) + (RefY_mm - y_PCA_mm) * sin(phi0);

  J(0, 3) = dd0_dphi * (-py / pt2); // dd0 / dpx
  J(0, 4) = dd0_dphi * (px / pt2);  // dd0 / dpy
  J(0, 5) = 0.0;                    // dd0 / dpz

  // phi0 = atan2(py, px);
  J(1, 0) = 0.0;       // dphi0 / dx
  J(1, 1) = 0.0;       // dphi0 / dy
  J(1, 2) = 0.0;       // dphi0 / dz
  J(1, 3) = -py / pt2; // dphi0 / dpx
  J(1, 4) = px / pt2;  // dphi0 / dpy
  J(1, 5) = 0.0;       // dphi0 / dpz

  // omega = q * a * Bz / pt, with pt = sqrt(px^2 + py^2)
  J(2, 0) = 0.0;               // domega / dx_PCA
  J(2, 1) = 0.0;               // domega / dy_PCA
  J(2, 2) = 0.0;               // domega / dz_PCA
  J(2, 3) = -omega * px / pt2; // domega / dpx
  J(2, 4) = -omega * py / pt2; // domega / dpy
  J(2, 5) = 0.0;               // domega / dpz

  // z0 = P^0_z - P^r_z
  J(3, 0) = 0.0; // dz0 / dx_PCA
  J(3, 1) = 0.0; // dz0 / dy_PCA
  J(3, 2) = 1.0; // dz0 / dz_PCA
  J(3, 3) = 0.0; // dz0 / dpx
  J(3, 4) = 0.0; // dz0 / dpy
  J(3, 5) = 0.0; // dz0 / dpz

  // tanLambda = pz / pt
  J(4, 0) = 0.0;                   // dtanLambda / dx_PCA
  J(4, 1) = 0.0;                   // dtanLambda / dy_PCA
  J(4, 2) = 0.0;                   // dtanLambda / dz_PCA
  J(4, 3) = -tanLambda * px / pt2; // dtanLambda / dpx
  J(4, 4) = -tanLambda * py / pt2; // dtanLambda / dpy
  J(4, 5) = 1.0 / pt;              // dtanLambda / dpz

  // --- Compute C_helix = J * C_cart * J^T ---
  TMatrixD Jt(TMatrixD::kTransposed, J);
  TMatrixD tmp = J * C_cart * Jt;

  TMatrixDSym C_helix(5);
  C_helix.Zero();
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j <= i; ++j) {
      C_helix(i, j) = tmp(i, j);
    }
  }
  for (int i = 0; i < 5; ++i) {
    for (int j = i + 1; j < 5; ++j) {
      C_helix(i, j) = C_helix(j, i);
    }
  }

  return C_helix;
}

/**
 * @brief Update an edm4hep::TrackState using the fitted Genfit state parameters.
 *
 * This method extracts position, momentum, and covariance information from a
 * `genfit::MeasuredStateOnPlane` object and converts them into the corresponding
 * `edm4hep::TrackState` representation, including helix parameters.
 *
 * The procedure includes:
 *   - Extrapolation to the transverse point of closest approach to the line
 *     parallel to z through the requested reference point
 *   - Extraction of position, momentum, and covariance at that PCA
 *   - Retrieval of the local magnetic field (Bz) at the track position
 *   - Derivation of helix parameters:
 *       - d0          : transverse impact parameter (mm)
 *       - z0          : longitudinal impact parameter (mm)
 *       - phi         : azimuthal angle of momentum (rad)
 *       - omega       : curvature (1/mm), signed according to charge hypothesis
 *       - tanLambda   : dip angle (pz / pt)
 *   - Assignment of the reference point and track state location
 *
 * @param measuredState Genfit measured state containing fitted position and momentum
 * @param referencePointCm Reference point position [cm]
 * @param location Location identifier for the track state (e.g. AtIP, AtFirstHit, AtLastHit)
 *
 * @note The magnetic field is retrieved at the current position and converted to Tesla.
 * @note The curvature sign (omega) depends on the assumed particle charge hypothesis.
 */
edm4hep::TrackState GenfitTrack::UpdateTrackState(genfit::MeasuredStateOnPlane measuredState, TVector3 referencePointCm,
                                                  int location) {

  edm4hep::TrackState Edm4hepTrackState;

  // GENFIT extrapolates the fitted state to its transverse PCA relative to
  // the line parallel to z through referencePointCm. For AtIP, this is the beam
  // axis; for AtFirstHit and AtLastHit, it passes through the corresponding
  // digi-hit position.
  measuredState.extrapolateToLine(referencePointCm, TVector3(0., 0., 1.));

  TVector3 positionCm, momentumGeV;
  TMatrixDSym covarianceCmGeV(6);

  measuredState.getPosMomCov(positionCm, momentumGeV, covarianceCmGeV);

  double xCm = positionCm.X();
  double yCm = positionCm.Y();
  double zCm = positionCm.Z();
  double pzGeV = momentumGeV.Z();
  double ptGeV = momentumGeV.Perp();
  double phi = momentumGeV.Phi();

  double d0Mm =
      (-(xCm - referencePointCm.X()) * std::sin(phi) + (yCm - referencePointCm.Y()) * std::cos(phi)) / dd4hep::mm;
  double z0Mm = (zCm - referencePointCm.Z()) / dd4hep::mm;

  double bzTesla = m_fieldMap->getBz(positionCm) / (dd4hep::tesla / dd4hep::kilogauss);

  double tanLambda = pzGeV / ptGeV;
  double omegaPerMm = std::abs(ConversionUnits::a_lcio * bzTesla / ptGeV);
  if (m_chargeHypothesis < 0)
    omegaPerMm = -omegaPerMm;

  Edm4hepTrackState.D0 = d0Mm;
  Edm4hepTrackState.Z0 = z0Mm;
  Edm4hepTrackState.phi = phi;
  Edm4hepTrackState.omega = omegaPerMm;
  Edm4hepTrackState.tanLambda = tanLambda;
  Edm4hepTrackState.time = 0.;

  Edm4hepTrackState.referencePoint = edm4hep::Vector3f(
      referencePointCm.X() / dd4hep::mm, referencePointCm.Y() / dd4hep::mm, referencePointCm.Z() / dd4hep::mm);
  Edm4hepTrackState.location = location;

  TMatrixDSym covarianceHelix = CovarianceMatrixCartesianToHelix(covarianceCmGeV, positionCm, momentumGeV,
                                                                 referencePointCm, m_chargeHypothesis, bzTesla);

  // Conversion from TMatrixDSym(5x5) to lower-triangular packed format used in edm4hep::TrackState
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j <= i; ++j) {
      Edm4hepTrackState.setCovMatrix(static_cast<float>(covarianceHelix(i, j)), static_cast<edm4hep::TrackParams>(i),
                                     static_cast<edm4hep::TrackParams>(j));
    }
  }

  return Edm4hepTrackState;
}

} // namespace GenfitInterface
