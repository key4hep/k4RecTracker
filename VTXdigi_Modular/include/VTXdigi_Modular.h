// VTXdigi_Modular/include/VTXdigi_Modular.h
#pragma once

#include "IChargeCollector.h"
#include "VTXdigi_tools.h"
// GAUDI
#include "GAUDI_VERSION.h"
#include "Gaudi/Accumulators/Histogram.h"
#include "Gaudi/Property.h"

// K4FWCORE
#include "k4FWCore/Transformer.h"
#include "k4Interface/IGeoSvc.h"
#include "k4Interface/IUniqueIDGenSvc.h"

// EDM4HEP
#include "edm4hep/EventHeaderCollection.h"
#include "edm4hep/SimTrackerHitCollection.h"
#include "edm4hep/TrackerHitPlaneCollection.h"
#include "edm4hep/TrackerHitSimTrackerHitLinkCollection.h"

// DD4HEP
#include "DDRec/CellIDPositionConverter.h"
#include "DDRec/SurfaceManager.h"
#include <memory>

// ROOT
#include "TRandom3.h"

// C++ STL
#include <array>
#include <cmath>

/** @class VTXdigi_Modular
 *
 * Creates trackerHits from simHits. Produces clusters from simHits, outputs either the cluster centre or all hits in
 * the cluster as digitized hits.
 *
 *  @author Jona Dilg, Armin Ilg
 *  @date   2025-09
 */

/* -- Forward declarations -- */
namespace VTXdigi_tools {
class IChargeCollector;
}

struct VTXdigi_Modular final
    : k4FWCore::MultiTransformer<
          std::tuple<edm4hep::TrackerHitPlaneCollection, edm4hep::TrackerHitSimTrackerHitLinkCollection>(
              const edm4hep::SimTrackerHitCollection&, const edm4hep::EventHeaderCollection&)> {

  VTXdigi_Modular(const std::string& name, ISvcLocator* svcLoc);

  StatusCode initialize() override;
  StatusCode finalize() override;

  std::tuple<edm4hep::TrackerHitPlaneCollection, edm4hep::TrackerHitSimTrackerHitLinkCollection>
  operator()(const edm4hep::SimTrackerHitCollection& simHits,
             const edm4hep::EventHeaderCollection& headers) const override;

  /** @brief Increment histograms. To be called from the charge collector, once per simHit */
  void FillHistograms_fromChargeCollector_perSimHit(const int layer, const dd4hep::rec::Vector3D& pathTravel,
                                                    const float pathLength_Geant4,
                                                    const dd4hep::rec::Vector3D& truthPos_local,
                                                    const TGeoHMatrix& trafoMatrix) const;

  /* -- Accessors for charge collector -- */

  inline std::array<double, 3> ActiveVolumeDimensions() const {
    return {m_pixelPitch[0] * m_pixelCount[0], m_pixelPitch[1] * m_pixelCount[1], m_sensorActiveThickness};
  }

  inline std::array<double, 2> PixelPitch() const { return m_pixelPitch; }

  inline std::array<size_t, 2> PixelCount() const { return m_pixelCount; }

  inline float Threshold() const { return m_threshold; }

  inline float MeanDepositionsPerUm() const { return m_path_meanDepositionsPerUm.value(); }

  /** @brief Geant4 range cut of the simulation (in mm). If the property is not set (kUndefinedRangeCut), warns and
   * returns kDefaultRangeCut_mm (the ddsim default).
   * @note Uses a placeholder default (-1), because k4run sets every property explicitly (also to its default), so
   * IOptionsSvc::isSet() cannot tell whether the user set it. This func warns on every call! */
  double SimulationRangeCut() const;

  /** @brief Deposition charge distribution file (ChargeDistribCsvFile) with ${VAR} expanded. Throws if VAR is not set
   * or empty. */
  inline std::string ChargeDistribCsvFile() const {
    return VTXdigi_tools::ExpandEnvironmentVariables(m_path_chargeDistribCsvFile.value());
  }

  inline std::string CCMap_FileName() const { return m_CCMap_FileName; }

  inline bool CCMap_IgnorePitch() const { return m_CCMap_ignorePitch.value(); }

  inline bool CCMap_ShiftCollectionDepthToCenter() const { return m_CCMap_shiftCollectionDepthToCenter.value(); }

  dd4hep::DDSegmentation::CellID GetCellID(const dd4hep::rec::Vector3D& pos_global) const;

  dd4hep::DDSegmentation::VolumeID GetVolumeID(const dd4hep::DDSegmentation::CellID& cellID) const;

  int GetLayer(const dd4hep::DDSegmentation::VolumeID& volumeID) const;

private:
  /* ---- Initialization & finalization functions ---- */

  void InitServicesAndGeometry();
  void InitLayersAndSensors();
  void InitHistograms();

  void PrintCountersSummary() const;

  /* ---- Core algorithm functions ---- */

  /** @brief Check the event before starting digitization (eg. if there even are any simHits) */
  bool CheckEventSetup(const edm4hep::SimTrackerHitCollection& simHits,
                       const edm4hep::EventHeaderCollection& headers) const;

  /** @brief Check if a simHit is in a layer that is configured for digitization */
  bool CheckSimhitLayer(const edm4hep::SimTrackerHit& simHit) const;

  /** @brief Smear collected charge on each pixel, and remove pixels that do not pass the threshold. */
  void ApplyNoiseAndThreshold(VTXdigi_tools::HitMap& hitMap) const;

  /** @brief Clusterize all pixelHits on a hitMap
   * @note Uses either next-neightbor clustering or no clustering, depending on the value of the Gaudi property
   * "Clusterize" */
  std::vector<VTXdigi_tools::Cluster> Clusterize(const VTXdigi_tools::HitMap& hitMap) const;

  /** @brief Create a digiHit per cluster */
  void CreateDigiHits(edm4hep::TrackerHitPlaneCollection& digiHits,
                      edm4hep::TrackerHitSimTrackerHitLinkCollection& digiHitLinks,
                      const dd4hep::DDSegmentation::VolumeID& volumeID, const TGeoHMatrix& trafoMatrix,
                      const std::vector<VTXdigi_tools::Cluster>& clusters, TRandom3& randomGen) const;

  void FillHistograms_perSimHit(const VTXdigi_tools::SimHitWrapper& hit) const;
  void FillHistograms_perPixel(const dd4hep::DDSegmentation::VolumeID& volumeID, const VTXdigi_tools::Pixel& pix) const;
  /** @brief Fill histograms for a pixel as filled by the charge collector (collected charge & its variance), ie. before
   * charge-sharing fluctuations, charge smearing and threshold are applied */
  void FillHistograms_fromChargeCollector_perPixel(const dd4hep::DDSegmentation::VolumeID& volumeID,
                                                   const VTXdigi_tools::Pixel& pix) const;
  // void FillHistograms_perDigiHit(const std::unordered_set<const VTXdigi_tools::SimHitWrapper*>& simHits, const
  // edm4hep::TrackerHitPlane& digiHit, const TGeoHMatrix& trafoMatrix, const int clusterSize, const int clusterSize_u,
  // const int clusterSize_v) const;
  void FillHistograms_perDigiHit(const VTXdigi_tools::Cluster& cluster, const edm4hep::TrackerHitPlane& digiHit,
                                 const TGeoHMatrix& trafoMatrix) const;
  void FillHistograms_perSensor(const std::vector<VTXdigi_tools::SimHitWrapper>& simHits,
                                const edm4hep::TrackerHitPlaneCollection& digiHits, const size_t firstDigiHitIndex,
                                const TGeoHMatrix& trafoMatrix, const dd4hep::DDSegmentation::VolumeID& volumeID) const;

  /* -- Properties -- */

  const std::string m_undefinedString = "UNDEFINED";

  Gaudi::Property<std::string> m_subDetName{this, "SubDetectorName", m_undefinedString,
                                            "Name of the subdetector (eg. \"Vertex\")"};
  Gaudi::Property<std::string> m_subDetChildName{
      this, "SubDetectorChildName", m_undefinedString,
      "Name of the subdetector child (eg. \"VertexBarrel\"), if applicable. If undefined, the subdetector itself is "
      "assumed to contain layers as children."};

  Gaudi::Property<std::string> m_geoServiceName{this, "GeoSvcName", "GeoSvc", "The name of the GeoSvc instance"};
  Gaudi::Property<std::string> m_encodingStringVariable{
      this, "EncodingStringParameterName", "GlobalTrackerReadoutID",
      "The name of the DD4hep constant that contains the Encoding string for tracking detectors"};
  Gaudi::Property<bool> m_clusterize{this, "Clusterize", true,
                                     "Whether to clusterize hits or not. If false, each pixel hit is output as a "
                                     "separate trackerHit. If true, the cluster centre and total charge are output."};
  Gaudi::Property<bool> m_clusterizeEndPixelsOnly{
      this, "ClusterizeEndPixelsOnly", false,
      "Use only the end pixels of long clusters to compute the cluster position. Reduces the uncertainty due to Landau "
      "fluctuations in the central pixels. Only used if Clusterize is true. Defaults to false."};

  /* -- Properties mainlyrelated to the main event loop -- */
  Gaudi::Property<std::vector<int>> m_layers{
      this, "Layers", {}, "Which layers to run on (0-indexed). If empty, all layers are run."};

  /* -- Properties and members related to the various charge collection algorithms-- */
  Gaudi::Property<std::string> m_chargeCollectionMethod{
      this, "ChargeCollectionMethod", "ChargeCollectionMap",
      "Method used for charge collection: \"ChargeCollectionMap\", \"Debug\" etc."};
  Gaudi::Property<float> m_threshold{this, "Threshold", 0.0f, "Pixel threshold for firing (in e-)."};
  Gaudi::Property<std::vector<float>> m_positionUncertainty{
      this,
      "ClusterPositionUncertainty",
      {},
      "Sensor spatial resolution in u and v direction (in mm). Used for the position uncertainty in digiHits. Uses "
      "pitch/sqrt(12) if empty."};
  Gaudi::Property<float> m_smearing_charge{
      this, "ChargeSmearing", 0.0f,
      "Gaussian smearing to be applied to a pixels collected charge (in e-). Applied after charge collection but "
      "before thresholding. If 0, no noise is applied. Defaults to 0."};
  Gaudi::Property<bool> m_sharingFluctuations{
      this, "SharingFluctuations", true,
      "Each pixel's expected collected charge is replaced by a random draw with the mean and variance accumulated "
      "from all contributing interactions. Applied after charge collection, before charge smearing and threshold. "
      "Per-pixel marginals are exact, correlations between pixels are neglected. If false, charge is shared "
      "algebraically (no fluctuations). Defaults to true."};
  Gaudi::Property<float> m_smearing_threshold{
      this, "ThresholdDispersion", 0.0f,
      "Gaussian smearing to be applied to the threshold. (in e-). Drawn per event per sensor per pixel. If 0, no "
      "dispersion is applied. Defaults to 0."};
  Gaudi::Property<float> m_smearing_time{this, "TimeSmearing", 0.0f,
                                         "Gaussian smearing to be applied to a pixels time (in ns). Applied to the "
                                         "digiHits time stamp. If 0, no time smearing is applied. Defaults to 0."};

  Gaudi::Property<bool> m_debugHistograms{this, "DebugHistograms", false,
                                          "Flag to create and fill debug histograms. Not recommended for "
                                          "multithreading, might lead to crashes. Default is false."};
  Gaudi::Property<int> m_infoPrintInterval{this, "InfoPrintInterval", 100,
                                           "Interval for printing information during processing."};
  Gaudi::Property<bool> m_clusterSizeInDigiHitType{
      this, "ClusterSizeInDigiHitType", true,
      "Write the cluster size to the digiHit's type field, 8 bits each: bits 0-7 = cluster length in u, "
      "bits 8-15 = cluster length in v, bits 16-23 = total cluster size (each saturates at 255). Defaults to true."};

  /* Path computation */
  Gaudi::Property<float> m_path_meanDepositionsPerUm{
      this, "MeanDepositionsPerUm", 1.36f,
      "Mean number of deposition clusters per um of path length in the sensor. Only used if the ChargeCollectionMethod "
      "uses the path computation. Defaults to 1.36, optimised to match the Allpix Squared simulation (PAI enabled) "
      "with precise ddsim settings."};
  static constexpr double kUndefinedRangeCut = -1.;  // placeholder: SimulationRangeCut not set
  static constexpr double kDefaultRangeCut_mm = 0.7; // ddsim default, used if SimulationRangeCut is not set
  Gaudi::Property<double> m_path_simulationRangeCut{
      this, "SimulationRangeCut", kUndefinedRangeCut,
      "Geant4 range cut of the simulation (in mm, ddsim: --physics.rangecut). If not set, 0.7 (ddsim default) is used, "
      "with a warning."};
  Gaudi::Property<std::string> m_path_chargeDistribCsvFile{
      this, "ChargeDistribCsvFile", "${K4RECTRACKER}/VTXdigi_Modular/chargeDepositionDistribution.csv",
      "Deposition charge distribution file path. Expands ${VAR} strings correctly. Should be kept default, pointing "
      "at installed file ${K4RECTRACKER}/VTXdigi_Modular/chargeDepositionDistribution.csv"};

  /* Charge Collection Map (CCMap) */
  Gaudi::Property<std::string> m_CCMap_FileName{this, "ChargeCollectionMap", "",
                                                "File to load the charge collection map from. Must be given if "
                                                "ChargeCollectionMethod is set to \"ChargeCollectionMap\"."};
  Gaudi::Property<bool> m_CCMap_ignorePitch{
      this, "ChargeCollectionMap_IgnorePitch", false,
      "Ignore the sensor pixel pitch values stored in the CCMap file. Useful for slightly "
      "stretching/shrinking the CCMap to fit curved sensors where the sensor length is not an integer multiple of the "
      "pixel pitch. Defaults to false."};
  Gaudi::Property<bool> m_CCMap_shiftCollectionDepthToCenter{
      this, "ChargeCollectionMap_ShiftCollectionDepthToCenter", true,
      "Shift the collection depth of the CCMap to be vertically centered in the sensor (w=0). Because digiHits are "
      "required to lie on the sensitive surface, this ensures that angled tracks do not introduce an offset (to first "
      "order). Defaults to true."};

  /* -- Services, geometry variables -- */

  SmartIF<IGeoSvc> m_geoService;
  SmartIF<IUniqueIDGenSvc> m_uniqueIDService;
  std::unique_ptr<dd4hep::DDSegmentation::BitFieldCoder> m_cellIdDecoder;
  std::unique_ptr<dd4hep::rec::CellIDPositionConverter> m_cellIDPositionConverter;
  const dd4hep::Detector* m_detector = nullptr;
  const dd4hep::rec::SurfaceMap* m_surfaceMap; // map from volumeID to simSurface (dd4hep::rec::ISurface*)
  dd4hep::VolumeManager m_volumeManager;       // volume manager to get the physical cell sensitive volume
  dd4hep::DetElement m_subDetector;            // subdetector DetElement. contains layers as children

  /* -- Member variables -- */

  std::unique_ptr<VTXdigi_tools::IChargeCollector> m_chargeCollector = nullptr;

  std::array<size_t, 2> m_pixelCount = {0, 0};
  std::array<double, 2> m_pixelPitch = {0.0, 0.0};
  double m_sensorActiveThickness = 0.0; // also in mm
  double m_inactiveMaterialAbove = 0.0; // in mm, inactive material above the active volume in sensor normal direction
  double m_inactiveMaterialBelow = 0.0;

  TGeoRotation m_sensorNormalRotation = TGeoRotation(
      "sensorNormalRotation"); // rotation to rotate the sensor local coordinate system. Initialised to unit matrix.

  /* -- Counters -- */

  mutable Gaudi::Accumulators::Counter<> m_counter_eventsRead{this, "Events read"};
  mutable Gaudi::Accumulators::Counter<> m_counter_eventsRejected_noSimHits{this, " - Events rejected (no simHits)"};
  mutable Gaudi::Accumulators::Counter<> m_counter_eventsAccepted{this, " = Events accepted"};

  mutable Gaudi::Accumulators::Counter<> m_counter_simHitsRead{this, "SimTrackerHits read"};
  mutable Gaudi::Accumulators::Counter<> m_counter_simHitsRejected_LayerNotToBeDigitized{
      this, " - SimTrackerHits rejected (layer not to be digitized)"};
  mutable Gaudi::Accumulators::Counter<> m_counter_simHitsAccepted{this, " = SimTrackerHits accepted"};
  mutable Gaudi::Accumulators::Counter<> m_counter_accSimHitsFromPrimary{
      this, "( accepted SimTrackerHits from particles created in generator)"};
  mutable Gaudi::Accumulators::Counter<> m_counter_accSimHitsFromSecondary{
      this, "( accepted SimTrackerHits from particles created in Geant4 simulation)"};
  mutable Gaudi::Accumulators::Counter<> m_counter_accSimHitsFromDelta{this,
                                                                       "( accepted SimTrackerHits from delta rays)"};

  mutable Gaudi::Accumulators::Counter<> m_counter_digiHitsCreated{this, "Digi hits created"};

  /* -- Histograms -- */

  enum {
    hist1d_simHit_pdg,
    hist1d_simHit_mcParticleLevel,
    hist1d_simHit_depositedEnergy,
    hist1d_simHit_depositedCharge,
    hist1d_simHit_particleMomentum_keV,
    hist1d_simHit_particleMomentum_MeV,
    hist1d_simHit_particleMomentum_GeV,
    hist1d_simHit_timeStamp,
    hist1d_simHit_u,
    hist1d_simHit_v,
    hist1d_simHit_w,
    hist1d_simHit_x,
    hist1d_simHit_y,
    hist1d_simHit_z,
    hist1d_simHit_r,
    hist1d_simHit_phi,
    hist1d_simHit_theta,
    hist1d_simHit_incidenceAngle,
    hist1d_simHit_incidenceAngle_u,
    hist1d_simHit_incidenceAngle_v,
    hist1d_simHit_z_causedByPrimary,
    hist1d_simHit_z_causedBySecondary,
    hist1d_simHit_vertex_x,
    hist1d_simHit_vertex_y,
    hist1d_simHit_vertex_z,
    hist1d_simhit_particleMomentumDirection_x,
    hist1d_simhit_particleMomentumDirection_y,
    hist1d_simhit_particleMomentumDirection_z,
    hist1d_simHit_particleMomentumInitialDirection_x,
    hist1d_simHit_particleMomentumInitialDirection_y,
    hist1d_simHit_particleMomentumInitialDirection_z,
    hist1d_digiHit_collectedCharge,
    hist1d_digiHit_collectedCharge_seedPixel,
    hist1d_clusterSize,
    hist1d_clusterSize_u,
    hist1d_clusterSize_v,
    hist1d_clusterSize_causedByPrimary,
    hist1d_clusterSize_causedBySecondary,
    hist1d_residual_u_toPrimaries,
    hist1d_residual_u_toSecondaries,
    hist1d_residual_u_toPrimariesSecondaries,
    hist1d_residual_u_toPrimariesSecondariesDeltas,
    hist1d_residual_u_toPrimariesSecondaries_length1,
    hist1d_residual_u_toPrimariesSecondaries_length2,
    hist1d_residual_u_toPrimariesSecondaries_length3,
    hist1d_residual_u_toPrimariesSecondaries_length4,
    hist1d_residual_u_toPrimariesSecondaries_length5plus,
    hist1d_residual_u_maxEParticleOnSensor,
    hist1d_residual_v_toPrimaries,
    hist1d_residual_v_toSecondaries,
    hist1d_residual_v_toPrimariesSecondaries,
    hist1d_residual_v_toPrimariesSecondariesDeltas,
    hist1d_residual_v_toPrimariesSecondaries_length1,
    hist1d_residual_v_toPrimariesSecondaries_length2,
    hist1d_residual_v_toPrimariesSecondaries_length3,
    hist1d_residual_v_toPrimariesSecondaries_length4,
    hist1d_residual_v_toPrimariesSecondaries_length5plus,
    hist1d_residual_v_maxEParticleOnSensor,
    hist1d_clusterPosUncertainty_u,
    hist1d_clusterPosUncertainty_v,
    hist1d_digiHit_u,
    hist1d_digiHit_v,
    hist1d_digiHit_w,
    hist1d_digiHit_x,
    hist1d_digiHit_y,
    hist1d_digiHit_z,
    hist1d_digiHit_r,
    hist1d_digiHit_phi,
    hist1d_digiHit_theta,
    hist1d_pathTravel_u,
    hist1d_pathTravel_v,
    hist1d_pathTravel_r,
    hist1d_digiHit_timeStamp,
    hist1d_simHitsPerDigiHit,
    hist1d_highestEnergyParticleOnSensor_energy,
    hist1d_pixel_chargeVariance,
    hist1d_pixel_chargeSigma,
    hist1d_pixel_chargeRelativeSigma,
    hist1dArrayLen
  };
  mutable std::unordered_map<
      int, // layer number
      std::array<std::unique_ptr<Gaudi::Accumulators::StaticHistogram<1, Gaudi::Accumulators::atomicity::full, float>>,
                 hist1dArrayLen>>
      m_hist1d;

  enum {
    histProfile1d_digiHit_collectedCharge_vs_global_z,
    histProfile1d_clusterSize_vs_global_z,
    histProfile1d_clusterSize_u_vs_global_z,
    histProfile1d_clusterSize_v_vs_global_z,
    histProfile1dArrayLen
  };
  mutable std::unordered_map<
      int, // layer number
      std::array<
          std::unique_ptr<Gaudi::Accumulators::StaticProfileHistogram<1, Gaudi::Accumulators::atomicity::full, float>>,
          histProfile1dArrayLen>>
      m_histProfile1d;

  enum {
    hist2d_digiHit_collectedCharge_vs_global_z,
    hist2d_hitMap_simHits,
    hist2d_hitMap_simHits_causedByPrimary,
    hist2d_hitMap_simHits_causedBySecondary,
    hist2d_hitMap_pixelHits,
    hist2d_clusterSize_vs_global_z,
    hist2d_clusterSize_u_vs_global_z,
    hist2d_clusterSize_v_vs_global_z,
    hist2d_clusterSize_vs_global_z_causedByPrimary,
    hist2d_clusterSize_vs_global_z_causedBySecondary,
    hist2d_residual_u_toPrimariesSecondaries_vs_global_z,
    hist2d_residual_v_toPrimariesSecondaries_vs_global_z,
    hist2d_residual_u_toPrimariesSecondaries_vs_clusterPosUncertainty,
    hist2d_residual_v_toPrimariesSecondaries_vs_clusterPosUncertainty,
    hist2d_pathTravel_u_vs_global_z,
    hist2d_pathTravel_v_vs_global_z,
    hist2d_pathTravel_w_vs_global_z,
    hist2d_pathTravel_vs_global_z,
    hist2d_simHit_xy,
    hist2d_simHit_xz,
    hist2d_simHit_yz,
    hist2d_pixel_chargeSigma_vs_charge,
    hist2dArrayLen
  };
  mutable std::unordered_map<
      int, // layer number
      std::array<std::unique_ptr<Gaudi::Accumulators::StaticHistogram<2, Gaudi::Accumulators::atomicity::full, float>>,
                 hist2dArrayLen>>
      m_hist2d;

  enum {
    hist1dglobal_pathTravel_r,
    hist1dglobal_pathTravel_r_Geant4,
    hist1dglobal_pathTravel_r_ratio,
    hist1dglobalArrayLen
  };
  std::array<std::unique_ptr<Gaudi::Accumulators::StaticHistogram<1, Gaudi::Accumulators::atomicity::full, float>>,
             hist1dglobalArrayLen>
      m_hist1dglobal;
};
