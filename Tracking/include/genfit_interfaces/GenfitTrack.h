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

#ifndef GENFIT_TRACK_H
#define GENFIT_TRACK_H

#include <memory>
#include <ranges>
#include <stdexcept>
#include <string>
#include <vector>

#include <TVector3.h>

#include <AbsBField.h>
#include <AbsFitterInfo.h>
#include <AbsTrackRep.h>
#include <DAF.h>
#include <EventDisplay.h>
#include <FieldManager.h>
#include <GenfitTrack.h>
#include <KalmanFitter.h>
#include <KalmanFitterInfo.h>
#include <KalmanFitterRefTrack.h>
#include <MaterialEffects.h>
#include <RKTrackRep.h>
#include <Track.h>

#include <TGeoNavigator.h>

#include "DD4hep/Detector.h"
#include "DD4hep/Fields.h"
#include "DDRec/Vector3D.h"
#include "DDSegmentation/BitFieldCoder.h"

#include "detectorCommon/WireTracker_info.h"

#include "edm4hep/MutableTrack.h"
#include "edm4hep/TrackCollection.h"

#include "FastCircleSeed.h"
#include "GenfitField.h"
#include "GenfitPlanarMeasurement.h"
#include "GenfitWireMeasurement.h"
#include "utils.h"

/** @class GenfitTrack
 *
 *  Internal helper class that bridges an EDM4hep track with the GENFIT track representation.
 *  This class is responsible for preparing, initializing, and managing the GENFIT track object,
 *  starting from an EDM4hep `edm4hep::Track`, and performing the track fit using the GENFIT library.
 *
 *  The `GenfitTrack` encapsulates the logic required to:
 *    - extract and convert the track parameters (position, momentum, charge)
 *    - create and configure the appropriate `genfit::AbsTrackRep` based on the particle hypothesis
 *    - construct the `genfit::Track` object including measurement hits
 *    - execute the GENFIT fitting procedure
 *
 *  The class maintains access to both the EDM4hep and GENFIT representations of the track, and stores
 *  relevant geometry information such as the wire tracker info description and segmentation decoder.
 *
 *
 *  Author: Andrea De Vita
 *  Date  : 2025-11
 *
 */

namespace GenfitInterface {

class GenfitTrack {
public:
  GenfitTrack(const edm4hep::Track& track, const bool skipTrackOrdering = false,
              const dd4hep::rec::WireTracker_info_struct* wire_info = nullptr,
              const dd4hep::DDSegmentation::BitFieldCoder* decoder = nullptr,
              const GenfitInterface::GenfitField* fieldMap = nullptr);

  ~GenfitTrack();

  void InitializeTrack(double RadiusForDisplacedTracking, bool UseFirstHitAsReference, bool LimitHits,
                       int InitializationType, std::optional<int> TrackStateLocation,
                       std::optional<TVector3> Init_position, std::optional<TVector3> Init_momentum,
                       std::optional<double> Epsilon, std::optional<int> Window, std::optional<double> sigma_d0,
                       std::optional<double> sigma_phi, std::optional<double> sigma_omega,
                       std::optional<double> sigma_z0, std::optional<double> sigma_tanLambda);

  void CreateGenFitTrack(int particle_hypotesis, int debug_lvl);
  bool Fit(edm4hep::TrackerHitPlaneCollection& fittedHits, std::string FitterType, int debug_lvl,
           std::optional<double> Beta_init, std::optional<double> Beta_final, std::optional<int> Beta_steps,
           std::optional<bool> FilterHits);
  bool FitFallBack(edm4hep::TrackerHitPlaneCollection& fittedHits, int particle_hypotesis, std::string FitterType,
                   int debug_lvl, std::optional<double> Beta_init, std::optional<double> Beta_final,
                   std::optional<int> Beta_steps, std::optional<bool> FilterHits, double MaxChi2Ndf,
                   double RadiusForDisplacedTracking, bool UseFirstHitAsReference, int InitializationType,
                   std::optional<int> TrackStateLocation, std::optional<TVector3> Init_position,
                   std::optional<TVector3> Init_momentum, std::optional<double> sigma_d0,
                   std::optional<double> sigma_phi, std::optional<double> omega_factor, std::optional<double> z0_factor,
                   std::optional<double> sigma_tanLambda);

  edm4hep::MutableTrack& GetTrack_edm4hep() { return m_edm4hepTrack; }
  edm4hep::MutableTrack& GetTrackWithFit_edm4hep() { return m_trackWithFit; }

  int GetCharge() { return m_chargeHypothesis; }

  void SetVPPosition(TVector3 referencePoint) { m_vpReferencePoint = referencePoint; }

  static TMatrixDSym InitialCovarianceMatrixHelixToCartesian(const TMatrixDSym& helixCovariance,
                                                             const TVector3& positionCm, const TVector3& momentumGeV,
                                                             const TVector3& referencePointCm, int charge,
                                                             double magneticFieldTesla);

  TMatrixDSym CovarianceMatrixCartesianToHelix(const TMatrixDSym& C_cartesian, // 6x6,
                                               TVector3 Position_cm, TVector3 Momentum_gev, TVector3 RefPoint_cm,
                                               int Charge, double Bz);

  void PrintTrack_init() {

    std::cout << "GENFIT Initial position: (" << m_posInit.X() << ", " << m_posInit.Y() << ", " << m_posInit.Z() << ")"
              << std::endl;
    std::cout << "GENFIT Initial momentum: (" << m_momInit.X() << ", " << m_momInit.Y() << ", " << m_momInit.Z() << ")"
              << std::endl;
  }

  struct HelperInitialization {
    TVector3 Position;     // in cm
    TVector3 Momentum;     // in GeV/c
    TMatrixDSym CovMatrix; // in cm and GeV units
    int Charge;
    int NumHits;
  };

  HelperInitialization GetInitialization() {

    return {m_posInit, m_momInit, m_covInit, m_chargeHypothesis,
            static_cast<int>(m_edm4hepTrack.getTrackerHits().size())};
  }

  // Alternative hit orderings: they take indices into the hits of m_edm4hepTrack (ordered by
  // OrderHits) and return the same indices in a new order (cut to the first arc if KeepFirstArc).
  // They do not change the track and are not used by the fit.
  std::vector<std::size_t> OrderByNeighbouringDistance(const std::vector<std::size_t>& hitIndices,
                                                       double RadiusForDisplacedTracking, bool KeepFirstArc) const;
  std::vector<std::size_t> OrderHitsByTrajectory(const std::vector<std::size_t>& hitIndices,
                                                 double RadiusForDisplacedTracking, bool KeepFirstArc) const;
  std::vector<std::size_t> OrderHitsByZ(const std::vector<std::size_t>& hitIndices, double RadiusForDisplacedTracking,
                                        bool KeepFirstArc) const;
  std::vector<std::size_t> OrderHitsByPhiLocal(const std::vector<std::size_t>& hitIndices,
                                               double RadiusForDisplacedTracking, bool KeepFirstArc) const;
  // z-phi chain of the reference fitter: longest monotone phi_local chain from the anchor with
  // steps <= MaxPhiStep [rad] and |delta r| <= RadialTolerance [mm]
  std::vector<std::size_t> OrderHitsByZPhiLocal(const std::vector<std::size_t>& hitIndices,
                                                double RadiusForDisplacedTracking, bool KeepFirstArc,
                                                double MaxPhiStep = 0.5, double RadialTolerance = 5.) const;
  // Inliers of the dominant xy circle (RANSAC) among the given hits, ordered along the circle
  std::vector<std::size_t> SelectCircleInliers(const std::vector<std::size_t>& hitIndices, double toleranceMm) const;

private:
  edm4hep::Track m_originalTrack;

  void CheckInitialization();
  void OrderHits(const edm4hep::Track& track, bool skipTrackOrdering);
  void LimitNumberHits(double epsilon, int smoothWindow);

  TMatrixDSym ComputeInitialCovarianceMatrix(double Bz, int Charge, std::optional<double> sigma_d0,
                                             std::optional<double> sigma_phi, std::optional<double> sigma_omega,
                                             std::optional<double> sigma_z0, std::optional<double> sigma_tanLambda);

  HelperInitialization ComputeInitialParameters(double Bz);

  edm4hep::TrackState UpdateTrackState(genfit::MeasuredStateOnPlane measuredState, TVector3 referencePointCm,
                                       int location);

  int m_signedParticleHypothesis = 211;
  int m_chargeHypothesis = 1;

  TVector3 m_posInit = TVector3(0., 0., 0.);
  TVector3 m_momInit = TVector3(0., 0., 0.);
  TMatrixDSym m_covInit;

  std::unique_ptr<genfit::Track> m_genfitTrack;

  edm4hep::MutableTrack m_edm4hepTrack;
  edm4hep::MutableTrack m_trackWithFit;

  TVector3 m_vpReferencePoint{0., 0., 0.};
  TVector3 m_firstHitReferencePoint{0., 0., 0.};
  TVector3 m_lastHitReferencePoint{0., 0., 0.};

  const dd4hep::rec::WireTracker_info_struct* m_wireInfo;
  const dd4hep::DDSegmentation::BitFieldCoder* m_dcDecoder;
  const GenfitInterface::GenfitField* m_fieldMap;
};

} // namespace GenfitInterface

#endif // GenfitTrack
