/*
 * Copyright (c) 2014-2024 Key4hep-Project.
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

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <string>
#include <typeinfo>
#include <vector>

#include <TGeoManager.h>
#include <TVector3.h>

#include <Exception.h>
#include <FieldManager.h>
#include <MaterialEffects.h>
#include <TGeoMaterialInterface.h>

#include "Gaudi/Property.h"
#include "k4FWCore/DataHandle.h"
#include "k4FWCore/Transformer.h"

#include "DD4hep/DD4hepUnits.h"
#include "DD4hep/DetElement.h"
#include "DD4hep/DetType.h"
#include "DD4hep/Detector.h"
#include "DD4hep/DetectorSelector.h"
#include "DD4hep/Fields.h"
#include "DD4hep/Readout.h"
#include <DDRec/DetectorData.h>
#include <DDRec/MaterialManager.h>
#include <DDRec/SurfaceManager.h>
#include <DDRec/Vector3D.h>
#include <DDSegmentation/BitFieldCoder.h>

#include "edm4hep/SenseWireHitCollection.h"
#include "edm4hep/TrackCollection.h"
#include "edm4hep/TrackState.h"
#include "edm4hep/TrackerHitPlaneCollection.h"

#include "k4Interface/IGeoSvc.h"
#include "k4Interface/IUniqueIDGenSvc.h"

#include "GenfitField.h"
#include "GenfitMaterialInterface.h"
#include "GenfitTrack.h"

#include "utils.h"

/** @struct GenfitTrackFitter
 *
 *  Gaudi MultiTransformer that refines the parameters of the reconstructed tracks using the GENFIT library.
 *  The fitting process minimizes the track chi2 while accounting for material effects, magnetic field, and detector
 * geometry.
 *
 *  If the fit fails for all hypotheses, the track is not saved to the output collections.
 *
 *  input:
 *    - initial track collection : edm4hep::TrackCollection
 *
 *  output:
 *    - fitted track collection : edm4hep::TrackCollection
 *    - fitted track collection with filtered hits (without L/R ambiguity if drift chamber is present):
 * edm4hep::TrackCollection
 *    - filtered hit collection : edm4hep::TrackerHitPlaneCollection
 *
 *  @author Andrea De Vita
 *  @date   2026-02
 *
 */

struct GenfitTrackFitter final
    : k4FWCore::MultiTransformer<std::tuple<edm4hep::TrackCollection, edm4hep::TrackCollection,
                                            edm4hep::TrackerHitPlaneCollection>(const edm4hep::TrackCollection&)> {
  GenfitTrackFitter(const std::string& name, ISvcLocator* svcLoc)
      : MultiTransformer(name, svcLoc,
                         {

                             KeyValues("InputTracks", {"InputTracks"})

                         },
                         {

                             KeyValues("OutputFittedTracks", {"Fitted_tracks"}),
                             KeyValues("OutputFittedTracksWithFilteredHits", {"Fitted_tracks_with_filtered_hits"}),
                             KeyValues("OutputFittedHits", {"Fitted_hits"})

                         }) {}

  StatusCode initialize() {

    // Initialize printout level for debug information
    m_printoutLevel = msgLevel();

    if (!gGeoManager) {
      error() << "Error: TGeoManager is not initialized!" << endmsg;
      return StatusCode::FAILURE;
    }

    // Initialize the Genfit: FieldManager and MaterialEffects
    const dd4hep::Detector* geo_detector = m_geoSvc->getDetector();
    auto fieldMap = geo_detector->field();
    m_genfitField = std::make_unique<GenfitInterface::GenfitField>(fieldMap);

    m_fieldManager = genfit::FieldManager::getInstance();
    m_fieldManager->init(m_genfitField.get());

    m_geoMaterial = GenfitInterface::GenfitMaterialInterface::getInstance(geo_detector);

    if (m_useBrems) {
      genfit::MaterialEffects::getInstance()->setEnergyLossBrems(true);
      genfit::MaterialEffects::getInstance()->setNoiseBrems(true);
      genfit::MaterialEffects::getInstance()->setMscModel("Highland");
    } else {
      genfit::MaterialEffects::getInstance()->setEnergyLossBrems(false);
      genfit::MaterialEffects::getInstance()->setNoiseBrems(false);
    }

    int debug_lvl_material = 0;
    if (m_printoutLevel == uint(MSG::VERBOSE)) {
      debug_lvl_material = 1;
    }
    genfit::MaterialEffects::getInstance()->setDebugLvl(debug_lvl_material);

    // Retrieve the SurfaceManager, ddd4hep::rec::DCH_info and dd4hep::DDSegmentation::BitFieldCoder
    // These object are necessary to extract the drift chamber hits information, such as positions of the wire
    // extremities
    m_surfMan = m_geoSvc->getDetector()->extension<dd4hep::rec::SurfaceManager>();
    // If the detector doesn't have a drift chamber, this part will be skipped
    try {

      std::string DCH_name(m_WireTracker_name.value());
      dd4hep::DetElement WireTracker_DE = m_geoSvc->getDetector()->detectors().at(DCH_name);
      m_wire_info = WireTracker_DE.extension<dd4hep::rec::WireTracker_info_struct>();
      dd4hep::SensitiveDetector dch_sd = m_geoSvc->getDetector()->sensitiveDetector(DCH_name);
      dd4hep::Readout dch_readout = dch_sd.readout();
      m_dc_decoder = dch_readout.idSpec().decoder();

      std::string desc = m_dc_decoder->fieldDescription();

      std::set<std::string> fields;
      std::stringstream ss(desc);
      std::string token;

      while (std::getline(ss, token, ',')) {
        auto pos = token.find(':');
        if (pos != std::string::npos) {
          fields.insert(token.substr(0, pos));
        }
      }

      if (!(fields.count("superlayer") && fields.count("layer") && (fields.count("nphi") || fields.count("tube")))) {

        warning() << "WireTracker decoder missing required fields: " << desc << endmsg;
        throw std::runtime_error("Invalid WireTracker decoder");
      }

    } catch (const std::exception& e) {

      warning() << "WireTracker_info unexpected error: " << e.what()
                << ". This may indicate missing drift chamber or configuration issues." << endmsg;
    }

    // Decoders of the subdetector (field "system" of the cell ID) of the hits, for the subdetector hit numbers of the
    // fitted tracks: for the wire tracker hits the decoder of its readout, for the other hits the encoding string
    // systemEncoding or, if it is empty, the encoding of the tracker readouts in the geometry (GlobalTrackerReadoutID)
    std::string systemEncoding = m_systemEncoding.value();
    try {
      if (systemEncoding.empty()) {
        systemEncoding = m_geoSvc->getDetector()->constantAsString("GlobalTrackerReadoutID");
      }
      m_si_decoder = std::make_unique<dd4hep::DDSegmentation::BitFieldCoder>(systemEncoding);
      m_indexSystem_si = m_si_decoder->index("system");
      if (m_dc_decoder) {
        m_indexSystem_dch = m_dc_decoder->index("system");
      }
    } catch (const std::exception& e) {
      error() << "Cannot get the field system of the cell IDs of the tracker hits (systemEncoding = '"
              << m_systemEncoding.value()
              << "', otherwise the constant GlobalTrackerReadoutID of the geometry): " << e.what() << endmsg;
      return StatusCode::FAILURE;
    }

    // Calorimeter geometry
    // These parameters are used to propagate tracks to the
    // calorimeter surface (barrel and endcap geometry).
    if (m_runCalorimeterExtrapolation.value()) {

      dd4hep::Detector& detector = dd4hep::Detector::getInstance();

      // Check if there is a calorimeter. For simplicity, we assume that if a barrel calorimeter is present, then the
      // endcap is also present.
      const std::vector<dd4hep::DetElement> barrelECal = dd4hep::DetectorSelector(detector).detectors(
          dd4hep::DetType::CALORIMETER | dd4hep::DetType::BARREL, dd4hep::DetType::AUXILIARY);

      if (barrelECal.empty()) {
        error()
            << "No barrel calorimeter found in detector description but runCalorimeterExtrapolation is set to true. "
               "Set it to false or define the detector types in the DD4hep geometry (dd4hep::DetType::CALORIMETER, ...)"
            << endmsg;
        return StatusCode::FAILURE;
      }

      // If IDEA_o1 we expect that the calorimeter element is not separated in barrel and endcap,
      // but we have a single calorimeter element with both barrel and endcap information.
      const std::vector<dd4hep::DetElement> dualReadoutElements = dd4hep::DetectorSelector(detector).detectors(
          dd4hep::DetType::CALORIMETER | dd4hep::DetType::BARREL | dd4hep::DetType::ENDCAP, dd4hep::DetType::AUXILIARY);

      if (!dualReadoutElements.empty()) {

        const dd4hep::rec::LayeredCalorimeterData* ecalExt = nullptr;
        try {

          ecalExt =
              getExtension(dd4hep::DetType::CALORIMETER | dd4hep::DetType::ELECTROMAGNETIC | dd4hep::DetType::BARREL,
                           dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD);

          if (!ecalExt) {
            error() << "ECal LayeredCalorimeterData is null: cannot retrieve calorimeter geometry." << endmsg;
            return StatusCode::FAILURE;
          }

        } catch (const std::exception& e) {

          error() << "Failed to retrieve ECal LayeredCalorimeterData: " << e.what()
                  << ". Calorimeter geometry for propagation is not available — please implement it or switch off "
                     "the extrapolation."
                  << endmsg;

          return StatusCode::FAILURE;
        }

        // Convert to mm (dd4hep::mm = 0.1)
        m_eCalBarrelInnerR = ecalExt->extent[0] / dd4hep::mm; // barrel rmin
        m_eCalBarrelMaxZ = ecalExt->extent[2] / dd4hep::mm;   // barrel zmax == endcap zmin

        m_eCalEndCapInnerR = ecalExt->extent[4] / dd4hep::mm; // endcap rmin
        m_eCalEndCapOuterR = ecalExt->extent[5] / dd4hep::mm; // endcap rmax
        m_eCalEndCapInnerZ = ecalExt->extent[2] / dd4hep::mm; // endcap zmin
        m_eCalEndCapOuterZ = ecalExt->extent[3] / dd4hep::mm; // endcap zmax

      } else {

        const dd4hep::rec::LayeredCalorimeterData* ecalBarrelExt = nullptr;
        try {
          ecalBarrelExt =
              getExtension(dd4hep::DetType::CALORIMETER | dd4hep::DetType::ELECTROMAGNETIC | dd4hep::DetType::BARREL,
                           dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD);
          if (!ecalBarrelExt) {
            error() << "ECal Barrel LayeredCalorimeterData is null: cannot retrieve calorimeter geometry." << endmsg;
            return StatusCode::FAILURE;
          }

        } catch (const std::exception& e) {

          error() << "Failed to retrieve ECal LayeredCalorimeterData: " << e.what()
                  << ". Calorimeter geometry for propagation is not available — please implement it or switch off "
                     "the extrapolation."
                  << endmsg;

          return StatusCode::FAILURE;
        }

        // Convert to mm (dd4hep::mm = 0.1)
        m_eCalBarrelInnerR = ecalBarrelExt->extent[0] / dd4hep::mm;
        m_eCalBarrelMaxZ = ecalBarrelExt->extent[3] / dd4hep::mm;

        const dd4hep::rec::LayeredCalorimeterData* ecalEndCapExt = nullptr;
        try {
          ecalEndCapExt =
              getExtension(dd4hep::DetType::CALORIMETER | dd4hep::DetType::ELECTROMAGNETIC | dd4hep::DetType::ENDCAP,
                           dd4hep::DetType::AUXILIARY | dd4hep::DetType::FORWARD);

          if (!ecalEndCapExt) {
            error() << "ECal EndCap LayeredCalorimeterData is null: cannot retrieve calorimeter geometry." << endmsg;
            return StatusCode::FAILURE;
          }

        } catch (const std::exception& e) {

          error() << "Failed to retrieve ECal EndCap LayeredCalorimeterData: " << e.what()
                  << ". Calorimeter geometry for propagation is not available — please implement it or switch off "
                     "the extrapolation."
                  << endmsg;

          return StatusCode::FAILURE;
        }

        // Convert to mm (dd4hep::mm = 0.1)
        m_eCalEndCapInnerR = ecalEndCapExt->extent[0] / dd4hep::mm;
        m_eCalEndCapOuterR = ecalEndCapExt->extent[1] / dd4hep::mm;
        m_eCalEndCapInnerZ = ecalEndCapExt->extent[2] / dd4hep::mm;
        m_eCalEndCapOuterZ = ecalEndCapExt->extent[3] / dd4hep::mm;
      }
    }

    return StatusCode::SUCCESS;
  }

  // GenFit and ROOT geometry navigation use process-global mutable state.
  // Do not allow the scheduler to execute this algorithm concurrently for
  // different events.
  // If changing to multi-threaded be careful with side effects when
  // resetting the TGeoManager, that will apply globally. In addition
  // dereferencing gGeoManager->GetListOfNavigators() may crash
  // for any thread that is not the one that initialized the geometry
  bool isReEntrant() const override { return false; }

  std::tuple<edm4hep::TrackCollection, edm4hep::TrackCollection, edm4hep::TrackerHitPlaneCollection>
  operator()(const edm4hep::TrackCollection& tracks_input) const override {

    debug() << "Event number: " << event_counter++ << endmsg;
    num_tracks_event = 0;

    // These collections store the output of the fit
    edm4hep::TrackCollection FittedTracks;
    edm4hep::TrackCollection FittedTracksWithFilteredHits;
    edm4hep::TrackerHitPlaneCollection FittedHits;

    // Loop over the tracks created by the pattern recognition step
    for (const auto& track : tracks_input) {

      num_tracks++;
      num_tracks_event++;

      // Skip unmatched tracks if the option is enabled
      if (m_ListOfTypesToSkip.size() > 0 && std::find(m_ListOfTypesToSkip.begin(), m_ListOfTypesToSkip.end(),
                                                      track.getType()) != m_ListOfTypesToSkip.end()) {
        num_skip += 1;
        debug() << "Skipping track " << num_tracks_event << " with type " << track.getType() << "\n" << endmsg;
        continue;
      }

      // skip tracks with less then 3 hits (seed initialization needs 3 hits)
      if (track.getTrackerHits().size() < 3) {
        num_skip += 1;
        debug() << "Track " << num_tracks_event << ": less than 3 hits, skipping fit.\n" << endmsg;
        continue;
      }

      num_processed_tracks += 1;

      int isSuccess = 0;
      if (m_singleEvaluation) {

        isSuccess = ProcessTrack(track, false, m_particleHypothesis[0], FittedTracks, FittedTracksWithFilteredHits,
                                 FittedHits, m_runCalorimeterExtrapolation.value());

      } else {

        int winning_hypothesis = FindBestHypothesis(track, FittedHits, false);

        if (winning_hypothesis == -1) {
          debug() << "Track " << num_tracks_event << ": fit failed for all hypotheses, trying with less hits."
                  << endmsg;
        } else {

          isSuccess = 1;
          int pdgCode = winning_hypothesis;
          ProcessTrack(track, false, pdgCode, FittedTracks, FittedTracksWithFilteredHits, FittedHits,
                       m_runCalorimeterExtrapolation.value());
        }
      }

      if (!isSuccess) {

        if (m_singleEvaluation) {

          isSuccess = ProcessTrack(track, true, m_particleHypothesis[0], FittedTracks, FittedTracksWithFilteredHits,
                                   FittedHits, m_runCalorimeterExtrapolation.value());

          if (!isSuccess) {

            number_failures += 1;
            debug() << "Track " << num_tracks_event << ": fit failed for single evaluation hypothesis, skipping track."
                    << endmsg;

            continue;
          }

        } else {

          int winning_hypothesis = FindBestHypothesis(track, FittedHits, true);

          if (winning_hypothesis == -1) {

            debug() << "Track " << num_tracks_event << ": fit failed for all hypotheses." << endmsg;
            number_failures += 1;

            continue;

          } else {

            int pdgCode = winning_hypothesis;
            ProcessTrack(track, true, pdgCode, FittedTracks, FittedTracksWithFilteredHits, FittedHits,
                         m_runCalorimeterExtrapolation.value());
          }
        }
      }
    }

    return std::make_tuple(std::move(FittedTracks), std::move(FittedTracksWithFilteredHits), std::move(FittedHits));
  }

  StatusCode finalize() {

    info() << "Run report:" << endmsg;
    info() << "Number of tracks: " << num_tracks << endmsg;
    info() << "Number of successes: " << (num_processed_tracks - number_failures) << "/" << num_processed_tracks
           << endmsg;
    info() << "Number of skipped tracks: " << num_skip << "/" << num_tracks << endmsg;
    info() << "----------------\n" << endmsg;

    return StatusCode::SUCCESS;
  }

public:
  // Debug / monitoring counters (not part of core algorithm logic).
  // These are mainly used to keep track of what happens during processing,
  // e.g. for logging, sanity checks, and performance evaluation.

  mutable int event_counter = 0; // Counts how many events have been processed

  // Num_tracks = num_processed_tracks + num_skip
  mutable int num_tracks = 0;           // Total number of tracks seen (including skipped ones)
  mutable int num_tracks_event = 0;     // Total number of tracks seen in one event (including skipped ones)
  mutable int num_skip = 0;             // Number of tracks skipped (e.g. failing pre-selection)
  mutable int num_processed_tracks = 0; // Number of tracks actually processed (i.e. not skipped)
  mutable int number_failures = 0;      // Number of track fits that failed

private:
  //////////////////////
  // Debug & Printout //
  //////////////////////

  // Debug level for track fitting and initialization printouts
  // 0       : no printouts
  // INFO    : prints the final fit summary
  // DEBUG   : INFO + initial track parameters, measurements, track states, and fit failures
  // VERBOSE : DEBUG + detailed internal fitter information
  uint m_printoutLevel;

  /////////////////////////
  // Geometry & Detector //
  /////////////////////////

  ServiceHandle<IGeoSvc> m_geoSvc{this, "GeoSvc", "GeoSvc", "Detector geometry service"};

  std::unique_ptr<GenfitInterface::GenfitField> m_genfitField;
  genfit::FieldManager* m_fieldManager;

  GenfitInterface::GenfitMaterialInterface* m_geoMaterial;

  dd4hep::rec::SurfaceManager* m_surfMan;
  dd4hep::rec::WireTracker_info_struct* m_wire_info{nullptr};
  dd4hep::DDSegmentation::BitFieldCoder* m_dc_decoder{nullptr};

  Gaudi::Property<std::string> m_systemEncoding{
      this, "systemEncoding", "",
      "Encoding string with the field system of the cell IDs of the hits of the non-wire trackers, used for the "
      "subdetector hit numbers of the tracks; if empty, the constant GlobalTrackerReadoutID of the geometry is used"};
  std::unique_ptr<dd4hep::DDSegmentation::BitFieldCoder> m_si_decoder;
  int m_indexSystem_si{0};
  int m_indexSystem_dch{0};

  Gaudi::Property<std::string> m_WireTracker_name{
      this, "WireTrackerName", "DCH_v2",
      "WireTrackerName in the detector description (used to retrieve Wire Tracker geometry and material information)"};

  // ECAL Geometry Parameters
  double m_eCalBarrelInnerR;
  double m_eCalBarrelMaxZ;
  double m_eCalEndCapInnerR;
  double m_eCalEndCapOuterR;
  double m_eCalEndCapInnerZ;
  double m_eCalEndCapOuterZ;

  /////////////////////
  // Fitter Settings //
  /////////////////////

  Gaudi::Property<bool> m_useBrems{this, "UseBrems", false, "Include Bremsstrahlung energy loss and noise in the fit"};

  Gaudi::Property<std::string> m_Fitter_type{
      this, "FitterType", "DAF",
      "Fitter type to use [https://indico.cern.ch/event/258092/papers/1588579/files/4253-genfit.pdf]: 'DAF', 'KALMAN', "
      "or 'KALMAN_REF'"};
  Gaudi::Property<double> m_Beta_init{this, "BetaInit", 100.,
                                      "Initial annealing parameter (if m_Fitter_type == 'DAF') "
                                      "[https://indico.cern.ch/event/258092/papers/1588579/files/4253-genfit.pdf]"};
  Gaudi::Property<double> m_Beta_final{this, "BetaFinal", 0.05,
                                       "Final annealing parameter (if m_Fitter_type == 'DAF') "
                                       "[https://indico.cern.ch/event/258092/papers/1588579/files/4253-genfit.pdf]"};
  Gaudi::Property<int> m_Beta_steps{this, "BetaSteps", 15,
                                    "Number of steps in the annealing schedule (if m_Fitter_type == 'DAF') "
                                    "[https://indico.cern.ch/event/258092/papers/1588579/files/4253-genfit.pdf]"};

  //////////////////////////
  // Track Initialization //
  //////////////////////////

  Gaudi::Property<std::vector<int>> m_particleHypothesis{
      this,
      "ParticleHypothesisList",
      {211},
      "List of particle hypotheses to consider: {11,13,211,321,2212} -> e, mu, pi, K, p"};

  Gaudi::Property<bool> m_useFirstHitAsReference{
      this, "UseFirstHitAsReference", false,
      "If true, the first hit is used as the reference point for track initialization"};

  Gaudi::Property<int> m_initializationType{
      this, "InitializationType", 1,
      "Method for initializing track parameters before fitting: "
      "0: first two hits (position from first hit, momentum from direction between first and second hit); "
      "1: refined initialization using ComputeInitialParameters(Bz); "
      "2: initialize from a track state (position from reference point, momentum from helix parameters); "
      "3: use user-provided InitPosition and InitMomentum"};

  Gaudi::Property<double> m_sigma_d0{
      this, "Sigma_d0", 0.05,
      "Initial uncertainty on d0 (mm) for the initial covariance matrix when InitializationType = 0,1,3."};
  Gaudi::Property<double> m_sigma_phi{
      this, "Sigma_phi", 0.1,
      "Initial uncertainty on phi (rad) for the initial covariance matrix when InitializationType = 0,1,3."};
  Gaudi::Property<double> m_omega_factor{
      this, "OmegaFactor", 0.5,
      "Scaling factor for omega uncertainty for the initial covariance matrix when InitializationType = 0,1,3."
      "The actual sigma_omega is computed as OmegaFactor * |omega|"};
  Gaudi::Property<double> m_z0_factor{
      this, "Z0Factor", 0.1,
      "Scaling factor for z0 uncertainty for the initial covariance matrix when InitializationType = 0,1,3."
      "The actual sigma_z0 is computed as Z0Factor * |z0 (in mm)|"};
  Gaudi::Property<double> m_sigma_tanLambda{
      this, "Sigma_tanLambda", 0.1,
      "Initial uncertainty on tanLambda for the initial covariance matrix when InitializationType = 0,1,3."};

  Gaudi::Property<int> m_trackStateLocation{this, "TrackStateLocation", edm4hep::TrackState::AtFirstHit,
                                            "TrackState location used for initialization when InitializationType = 2. "
                                            "Defines where the reference point and helix parameters are taken from"};

  Gaudi::Property<std::vector<double>> m_init_position{
      this, "InitPosition", {0., 0., 0.}, "User-defined initial position [in mm] for InitializationType = 3"};

  Gaudi::Property<std::vector<double>> m_init_momentum{
      this, "InitMomentum", {0., 0., 0.}, "User-defined initial momentum [in GeV/c] for InitializationType = 3"};

  Gaudi::Property<double> m_epsilon{
      this, "Epsilon", 1e-4,
      "Threshold to detect sign changes in the first derivative during track initialization. "
      "Used to identify hits from the first round of the looper"};

  Gaudi::Property<int> m_smoothWindow{
      this, "SmoothWindow", 5,
      "Number of hits used for smoothing before computing the first derivative in track initialization"};

  ////////////////////////////////////
  // Track Filtering and Evaluation //
  ////////////////////////////////////

  Gaudi::Property<bool> m_skipTrackOrdering{this, "SkipTrackOrdering", false, "Skip hit ordering before fitting"};

  Gaudi::Property<std::vector<int>> m_ListOfTypesToSkip{
      this, "ListOfTypesToSkip", std::vector<int>(),
      "List of track types to skip during fitting (e.g. unmatched tracks with type = 0)"};

  Gaudi::Property<bool> m_singleEvaluation{
      this, "RunSingleEvaluation", false,
      "If true, only the first particle hypothesis is evaluated. "
      "If false, all hypotheses are scanned and the best fit is chosen based on chi2/ndf"};

  Gaudi::Property<bool> m_filterTrackHits{
      this, "FilterTrackHits", true,
      "Filter track hits after fitting based on their quality (weights assigned by the fitter). "
      "This also resolves the left/right ambiguity in drift chamber hits: only the hit with the higher weight is "
      "considered."};

  Gaudi::Property<bool> m_runCalorimeterExtrapolation{
      this, "RunCalorimeterExtrapolation", true,
      "If true, the track is extrapolated to the calorimeter surfaces (barrel and endcap)"
      "and the corresponding track states are stored in the output track."
      "This is applied only if a non-zero magnetic field (Bz > 0) is found at the last hit position."};

  //////////////////////////
  // Track Classification //
  //////////////////////////

  Gaudi::Property<double> m_RadialThresholdPromptTrack{
      this, "RadialThresholdPromptTrack", 100.,
      "Radius [mm] defining a spherical region centered at {0,0,0}. "
      "Tracks produced within this radius are classified as prompt, while those outside are considered displaced. "
      "This parameter is used to select different track initialization strategies: prompt tracks are initialized using "
      "the PCA of the hits with respect to a reference point (IP or VP), whereas displaced tracks are initialized "
      "using the PCA "
      "of the first hit."};

  /////////////////
  // Fit Helpers //
  /////////////////

  /// Subdetector of a hit: field system of its cell ID, decoded with the decoder of the wire tracker readout for the
  /// wire hits and with systemEncoding (or GlobalTrackerReadoutID) for the others
  int64_t SubdetectorOfHit(const edm4hep::TrackerHit& hit) const {
    if (hit.isA<edm4hep::SenseWireHit>() && m_dc_decoder) {
      return m_dc_decoder->get(hit.getCellID(), m_indexSystem_dch);
    }
    return m_si_decoder->get(hit.getCellID(), m_indexSystem_si);
  }

  /**
   * @brief Numbers of hits per subdetector of a fitted track, with the convention of LCIO (as in MarlinTrk and
   *        k4Reco): index 2 * subdetector - 1 for the hits of the pattern recognition and 2 * subdetector - 2 for
   *        the hits used in the fit, with at least 2 * 20 entries. The subdetector is the field system of the cell
   *        ID (see SubdetectorOfHit).
   *
   * @param patRecTrack Input track of the fit (hits of the pattern recognition)
   * @param fittedTrack Track given to the fit, whose hits correspond to usedInFit
   * @param usedInFit   For each hit of fittedTrack, whether it was used in the fit
   *
   * @return The numbers of hits
   */
  std::vector<int32_t> SubdetectorHitNumbers(const edm4hep::Track& patRecTrack, const edm4hep::Track& fittedTrack,
                                             const std::vector<bool>& usedInFit) const {
    std::vector<int32_t> hitNumbers;
    std::map<int64_t, int32_t> patRec, fit;
    for (const auto& hit : patRecTrack.getTrackerHits()) {
      ++patRec[SubdetectorOfHit(hit)];
    }
    const auto fittedHits = fittedTrack.getTrackerHits();
    for (size_t i = 0; i < fittedHits.size() && i < usedInFit.size(); ++i) {
      if (usedInFit[i]) {
        ++fit[SubdetectorOfHit(fittedHits[i])];
      }
    }
    int64_t maxSubdetector = 20;
    if (!patRec.empty()) {
      maxSubdetector = std::max(maxSubdetector, patRec.rbegin()->first);
    }
    hitNumbers.resize(2 * maxSubdetector);
    for (const auto& [subdetector, n] : patRec) {
      if (subdetector > 0) {
        hitNumbers[2 * subdetector - 1] = n;
      }
    }
    for (const auto& [subdetector, n] : fit) {
      if (subdetector > 0) {
        hitNumbers[2 * subdetector - 2] = n;
      }
    }
    return hitNumbers;
  }

  /**
   * @brief Process and fit a reconstructed track using Genfit, with optional hit filtering
   *        and calorimeter extrapolation.
   *
   * This method takes an input `edm4hep::Track`, initializes a corresponding Genfit track,
   * performs the fit using the chosen fitting algorithm, and stores the resulting fitted
   * track(s) in the provided output collections.
   *
   * The procedure includes:
   *   - Initialization of the Genfit track with configurable seeding options
   *     (initial position, momentum, hit selection, and smoothing parameters)
   *   - Execution of the track fit using the selected fitter
   *   - Extraction of the fitted `edm4hep::Track`
   *   - Optional extrapolation of the track to the calorimeter surfaces if a magnetic field is present
   *   - Optional filtering of hits (e.g. using DAF weights) and storage of filtered tracks and hits
   *
   * Debug information about the initialization (position, momentum, covariance, etc.)
   * is printed depending on the configured verbosity level.
   *
   * @param track Input reconstructed track to be processed and fitted
   * @param LimitHits If true, limits the number of hits used during initialization
   * @param particleHypothesis PDG-based hypothesis used for the track fit (affects mass/charge assumptions)
   * @param FittedTracks Output collection storing the fitted tracks
   * @param FittedTracksWithFilteredHits Output collection storing fitted tracks after hit filtering (if enabled)
   * @param FittedHits Output collection storing the filtered fitted hits (if enabled)
   * @param runCalorimeterExtrapolation If true, performs extrapolation to calorimeter surfaces and stores track states
   *
   * @return true if the track fit was successful, false otherwise
   *
   * @note If the fit fails, the function exits early and no track is added to the output collections.
   * @note Calorimeter extrapolation is applied only if a non-zero magnetic field (Bz > 0) is found
   *       at the last hit position.
   */
  bool ProcessTrack(const edm4hep::Track& track, bool LimitHits, int particleHypothesis,
                    edm4hep::TrackCollection& FittedTracks, edm4hep::TrackCollection& FittedTracksWithFilteredHits,
                    edm4hep::TrackerHitPlaneCollection& FittedHits, bool runCalorimeterExtrapolation) const {

    GenfitInterface::GenfitTrack track_interface(track, m_skipTrackOrdering, m_wire_info, m_dc_decoder,
                                                 m_genfitField.get());

    TVector3 Init_position(m_init_position.value()[0] * dd4hep::mm, m_init_position.value()[1] * dd4hep::mm,
                           m_init_position.value()[2] * dd4hep::mm);

    TVector3 Init_momentum(m_init_momentum.value()[0], m_init_momentum.value()[1], m_init_momentum.value()[2]);

    double RadialThresholdPromptTrack_cm = m_RadialThresholdPromptTrack.value() * dd4hep::mm;

    track_interface.InitializeTrack(RadialThresholdPromptTrack_cm, m_useFirstHitAsReference, LimitHits,
                                    m_initializationType, m_trackStateLocation.value(), Init_position, Init_momentum,
                                    m_epsilon.value(), m_smoothWindow.value(), m_sigma_d0.value(), m_sigma_phi.value(),
                                    m_omega_factor.value(), m_z0_factor.value(), m_sigma_tanLambda.value());

    auto track_init = track_interface.GetInitialization();
    const bool showDebugOutput = m_printoutLevel == uint(MSG::DEBUG) || m_printoutLevel == uint(MSG::VERBOSE);

    debug() << "Track " << num_tracks_event << " with " << track.getTrackerHits().size()
            << " hits: initial seed for track fit:" << endmsg;

    debug() << "  Initial position [mm]: (" << track_init.Position.X() / dd4hep::mm << ", "
            << track_init.Position.Y() / dd4hep::mm << ", " << track_init.Position.Z() / dd4hep::mm << ")" << endmsg;

    debug() << "  Initial momentum [GeV/c]: (" << track_init.Momentum.X() << ", " << track_init.Momentum.Y() << ", "
            << track_init.Momentum.Z() << ")" << endmsg;

    debug() << "  Charge hypothesis: " << track_init.Charge << endmsg;
    debug() << "  Max hit for loopers: " << track_init.NumHits << endmsg;

    if (showDebugOutput) {
      debug() << "  Initial covariance matrix:" << endmsg;
      track_init.CovMatrix.Print();
    }

    debug() << endmsg;

    int debug_track = showDebugOutput ? 1 : 0;

    track_interface.CreateGenFitTrack(particleHypothesis, debug_track);

    bool isFit = track_interface.Fit(FittedHits, m_Fitter_type.value(), m_printoutLevel, m_Beta_init, m_Beta_final,
                                     m_Beta_steps, m_filterTrackHits);

    if (!isFit) {
      debug() << "Track fit FAILED for track " << num_tracks_event << endmsg;
      return false;
    }

    auto edm4hep_track = track_interface.GetTrack_edm4hep();

    // Numbers of hits per subdetector, as in LCIO: hits of the pattern recognition (input track) and hits used in
    // the fit
    const std::vector<int32_t> subdetectorHitNumbers =
        SubdetectorHitNumbers(track, edm4hep_track, track_interface.GetHitsUsedInFit());
    for (const auto num : subdetectorHitNumbers) {
      edm4hep_track.addToSubdetectorHitNumbers(num);
    }

    double Bz = 0.;
    for (auto ts : edm4hep_track.getTrackStates()) {
      if (ts.location == edm4hep::TrackState::AtLastHit) {

        auto ref = ts.referencePoint;
        Bz = m_genfitField->getBz(TVector3(ref.x * dd4hep::mm, ref.y * dd4hep::mm, ref.z * dd4hep::mm)) /
             (dd4hep::tesla / dd4hep::kilogauss); // From kilogauss to Tesla;
      }
    }

    if (runCalorimeterExtrapolation && Bz > 0) {

      FillTrackWithCalorimeterExtrapolation(edm4hep_track, Bz, track_interface.GetCharge(), m_eCalBarrelInnerR,
                                            m_eCalBarrelMaxZ, m_eCalEndCapInnerR, m_eCalEndCapOuterR,
                                            m_eCalEndCapInnerZ);

      if (showDebugOutput) {
        auto trackStates = edm4hep_track.getTrackStates();
        edm4hep::TrackState trackStateCalo;
        for (const auto& ts : trackStates) {
          if (ts.location == edm4hep::TrackState::AtCalorimeter) {
            trackStateCalo = ts;
            break;
          }
        }

        debug() << ": TrackState at Calo: " << endmsg;
        debug() << ":  D0: " << trackStateCalo.D0 << " mm" << endmsg;
        debug() << ":  Z0: " << trackStateCalo.Z0 << " mm" << endmsg;
        debug() << ":  phi: " << trackStateCalo.phi << " rad" << endmsg;
        debug() << ":  omega: " << trackStateCalo.omega << " 1/mm" << endmsg;
        debug() << ":  tanLambda: " << trackStateCalo.tanLambda << endmsg;
        debug() << ":  location: " << trackStateCalo.location << endmsg;
        debug() << ":  reference point: (" << trackStateCalo.referencePoint.x << ", " << trackStateCalo.referencePoint.y
                << ", " << trackStateCalo.referencePoint.z << ") mm\n"
                << endmsg;
      }
    }

    FittedTracks.push_back(edm4hep_track);

    if (m_filterTrackHits) {

      auto edm4hep_track_with_fit = track_interface.GetTrackWithFit_edm4hep();
      for (const auto num : subdetectorHitNumbers) {
        edm4hep_track_with_fit.addToSubdetectorHitNumbers(num);
      }

      if (runCalorimeterExtrapolation && Bz > 0) {

        FillTrackWithCalorimeterExtrapolation(edm4hep_track_with_fit, Bz, track_interface.GetCharge(),
                                              m_eCalBarrelInnerR, m_eCalBarrelMaxZ, m_eCalEndCapInnerR,
                                              m_eCalEndCapOuterR, m_eCalEndCapInnerZ);

        if (showDebugOutput) {
          auto trackStates = edm4hep_track.getTrackStates();
          edm4hep::TrackState trackStateCalo;
          for (const auto& ts : trackStates) {
            if (ts.location == edm4hep::TrackState::AtCalorimeter) {
              trackStateCalo = ts;
              break;
            }
          }
        }
      }

      FittedTracksWithFilteredHits.push_back(edm4hep_track_with_fit);
    }

    return true;
  }

  /**
   * @brief Determine the best particle hypothesis for a track by comparing fit quality.
   *
   * This method tests multiple particle hypotheses (specified via PDG codes) by
   * fitting the input `edm4hep::Track` separately for each hypothesis using Genfit.
   * For each successful fit, the chi2/ndf is evaluated and the hypothesis yielding
   * the lowest value is selected as the best candidate.
   *
   * The procedure includes:
   *   - Initialization of a Genfit track for each particle hypothesis using the same
   *     seeding configuration (initial position, momentum, and hit selection)
   *   - Execution of the track fit for each hypothesis
   *   - Extraction of the fitted `edm4hep::Track` and computation of chi2/ndf
   *   - Selection of the hypothesis with the best (lowest) chi2/ndf
   *
   * Fits that fail or produce invalid chi2/ndf values are ignored.
   *
   * @param track Input reconstructed track to be tested against different hypotheses
   * @param LimitHits If true, limits the number of hits used during initialization
   *
   * @return The PDG code corresponding to the best particle hypothesis.
   *         Returns -1 if no valid fit is found for any hypothesis.
   *
   * @note The comparison is purely based on chi2/ndf and does not include
   *       additional physics constraints or likelihood-based criteria.
   * @note All fits are performed with debug output disabled and without hit filtering.
   */
  int FindBestHypothesis(const edm4hep::Track& track, edm4hep::TrackerHitPlaneCollection& fittedHits,
                         bool LimitHits) const {

    TVector3 Init_position(m_init_position.value()[0] * dd4hep::mm, m_init_position.value()[1] * dd4hep::mm,
                           m_init_position.value()[2] * dd4hep::mm);

    TVector3 Init_momentum(m_init_momentum.value()[0], m_init_momentum.value()[1], m_init_momentum.value()[2]);

    double RadialThresholdPromptTrack_cm = m_RadialThresholdPromptTrack.value() * dd4hep::mm;

    int winning_hypothesis = -1;
    double winning_chi2_ndf = std::numeric_limits<double>::max();

    for (int pdgCode : m_particleHypothesis) {

      GenfitInterface::GenfitTrack track_interface(track, m_skipTrackOrdering, m_wire_info, m_dc_decoder,
                                                   m_genfitField.get());

      track_interface.InitializeTrack(RadialThresholdPromptTrack_cm, m_useFirstHitAsReference, LimitHits,
                                      m_initializationType, m_trackStateLocation.value(), Init_position, Init_momentum,
                                      m_epsilon.value(), m_smoothWindow.value(), m_sigma_d0.value(),
                                      m_sigma_phi.value(), m_omega_factor.value(), m_z0_factor.value(),
                                      m_sigma_tanLambda.value());

      track_interface.CreateGenFitTrack(pdgCode, 0);

      bool isFit =
          track_interface.Fit(fittedHits, m_Fitter_type.value(), 0, m_Beta_init, m_Beta_final, m_Beta_steps, false);

      if (!isFit)
        continue;

      auto edm4hep_track = track_interface.GetTrack_edm4hep();

      float chi2 = edm4hep_track.getChi2();
      int ndf = edm4hep_track.getNdf();

      if (chi2 <= 0 || ndf <= 0)
        continue;

      double chi2_ndf = chi2 / ndf;

      if (chi2_ndf < winning_chi2_ndf) {

        winning_chi2_ndf = chi2_ndf;
        winning_hypothesis = pdgCode;
      }
    }

    return winning_hypothesis;
  }
};

DECLARE_COMPONENT(GenfitTrackFitter)