#include "WireTrackerDigi_v01.h"

// Gaudi
#include <GaudiKernel/MsgStream.h>

// edm4hep
#include "edm4hep/utils/vector_utils.h"

// DD4hep
#include "DD4hep/Detector.h"

// STL
#include <detectorCommon/WireTracker_info.h>
#include <ranges>

namespace {
// A struct for saving the information required for calculating the number of clusters for each
// individual particle in one cell, accounting for different particle types producing different number of clusters
struct ParticleClusterInfo {
  double beta_gamma = 0.0;
  double path_length_mm = 0.0;
};

struct HitInfo {
  const edm4hep::SimTrackerHit* simhit;
  double arrival_time_ns = 0.0;
  edm4hep::Vector3d position_mm;
  double distance_to_wire_mm = 0.0;
};
} // namespace

WireTrackerDigi_v01::WireTrackerDigi_v01(const std::string& name, ISvcLocator* svcLoc)
    : MultiTransformer(name, svcLoc,
                       {KeyValues("InputSimHitCollection", {""}), KeyValues("HeaderName", {"EventHeader"})},
                       {KeyValues("OutputDigihitCollection", {"DCHDigi2Collection"}),
                        KeyValues("OutputLinkCollection", {"DCHDigi2SimLinkCollection"})}) {}

StatusCode WireTrackerDigi_v01::initialize() {

  m_uniqueIDSvc = serviceLocator()->service(m_uidSvcName);
  if (!m_uniqueIDSvc) {
    error() << "Unable to locate UniqueIDGenSvc with name: " << m_uidSvcName << endmsg;
    return StatusCode::FAILURE;
  }

  m_geoSvc = serviceLocator()->service(m_geoSvcName);
  if (!m_geoSvc) {
    error() << "Unable to locate GeoSvc with name: " << m_geoSvcName << endmsg;
    return StatusCode::FAILURE;
  }

  // Retrieve the subdetector
  std::string wt_name(m_wt_name.value());
  if (m_geoSvc->getDetector()->detectors().count(wt_name) == 0) {
    error() << "Detector <<" << wt_name << ">> does not exist." << endmsg;
    return StatusCode::FAILURE;
  }

  // Retrieve the detector element
  dd4hep::DetElement wt_detelem = m_geoSvc->getDetector()->detectors().at(wt_name);
  // Retrieve the WireTracker_info data extension for the drift chamber
  m_wt_info = wt_detelem.extension<dd4hep::rec::WireTracker_info_struct>();
  if (not m_wt_info->IsValid()) {
    error() << "No valid data extension was found for detector <<" << wt_name << ">>." << endmsg;
    return StatusCode::FAILURE;
  }

  // Retrieve the readout associated with the detector element (subdetector)
  dd4hep::SensitiveDetector wt_sd = m_geoSvc->getDetector()->sensitiveDetector(wt_name);
  if (not wt_sd.isValid()) {
    error() << "No valid Sensitive Detector was found for detector <<" << wt_name << ">>." << endmsg;
    return StatusCode::FAILURE;
  }
  // set the cellID decoder
  m_decoder = wt_sd.readout().idSpec().decoder();

  if (!(m_drift_velocity_um_per_ns.value() > 0.0)) {
    m_drift_velocity_um_per_ns.setValue(get_default_drift_velocity_um_per_ns());
    info() << "Drift velocity automatically set to " << m_drift_velocity_um_per_ns.value() << " um/ns for gas type "
           << m_GasType.value() << endmsg;
  } else {
    info() << "Using user-specified drift velocity: " << m_drift_velocity_um_per_ns.value() << " um/ns" << endmsg;
  }

  if (!(m_signal_velocity_mm_per_ns.value() > 0.0)) {
    error() << "Signal velocity must be positive!" << endmsg;
    return StatusCode::FAILURE;
  }

  m_event_counter.reset();
  return StatusCode::SUCCESS;
}

std::tuple<edm4hep::SenseWireHitCollection, edm4hep::TrackerHitSimTrackerHitLinkCollection>
WireTrackerDigi_v01::operator()(const edm4hep::SimTrackerHitCollection& input,
                                const edm4hep::EventHeaderCollection& header) const {

  edm4hep::SenseWireHitCollection output;
  edm4hep::TrackerHitSimTrackerHitLinkCollection links;

  auto engine_seed = m_uniqueIDSvc->getUniqueID(header, this->name());
  TRandom3 random_engine(engine_seed);

  debug() << "Processing event " << m_event_counter.value() << endmsg;
  m_event_counter += 1;
  debug() << "Processing SimTrackerHitCollection with " << input.size() << " hits." << endmsg;

  std::unordered_map<uint64_t, std::vector<edm4hep::SimTrackerHit>> cell_map;
  cell_map.reserve(input.size());
  // Loop over the inputs and save the cellIDs and corresponding hits to a map
  for (const auto& simhit : input) {
    uint64_t cellID = simhit.getCellID();
    cell_map[cellID].push_back(simhit);
  }

  debug() << "Map contains " << cell_map.size() << " unique cellIDs." << endmsg;

  // Loop over the cells and do the digitisation of the simhits in each cell
  for (const auto& [cellID, simhits] : cell_map) {

    // Some geometry values needed for the calculations below
    int superlayer = m_decoder->get(cellID, "superlayer");
    int layer = m_wt_info->CalculateILayerFromCellIDFields(m_decoder->get(cellID, "layer"), superlayer);

    // use m_isSTT to determine cellID components nphi/tube and sector/0
    int nphi = m_isSTT ? m_decoder->get(cellID, "tube") : m_decoder->get(cellID, "nphi");
    int sector = m_isSTT ? m_decoder->get(cellID, "sector") : 0;

    /* THE FOLLOWING CALCULATION OF WIRE ANGLES HAS BEEN COPIED AS IS FROM DCHdigi_v01! */
    // The direction of the sense wires can be calculated as:
    //   RotationZ(WireAzimuthalAngle) * RotationX(stereoangle)
    // One point of the wire is for example the following:
    //   RotationZ(WireAzimuthalAngle) * Position(cell_rave_z0, 0 , 0)
    // variables are defined below
    auto WireAzimuthalAngle = this->m_wt_info->Get_cell_phi_angle(superlayer, layer, sector, nphi);
    float WireStereoAngle = 0;
    {
      auto l = this->m_wt_info->database.at(layer);
      // when building the twisted tube, the twist angle is defined as:
      //     cell_twistangle    = DCH_i->StereoSign(l) * DCH_i->twist_angle
      // which forces the stereoangle of the wire to have the oposite sign
      WireStereoAngle = (-1.) * l.stereo_sw_z0;
    }
    /* END OF COPYING WIRE ANGLE CALCULATION FROM WireTrackerDigi_v01 */

    // Hits will be grouped by time into batches separated by 400 ns (dead time of a cell)
    // Need an additional loop over the simhits to create these hit trains
    // Store relevant information for the hits in this cell in a vector
    std::vector<HitInfo> hit_info_vector;
    hit_info_vector.reserve(simhits.size());

    for (const auto& simhit : simhits) {
      //////////////////////////
      // POSITION INFORMATION //
      //////////////////////////

      // Get hit position to calculate distance to wire
      // Need to convert to Vector3D to use the WireInfo_info methods
      // Use dd4hep:mm as scale to convert into the dd4hep default units (_ddu)
      auto simhit_position_ddu = this->toVector3D(simhit.getPosition()) * dd4hep::mm;

      auto hit_to_wire_vector_ddu =
          m_wt_info->Calculate_hitpos_to_wire_vector(superlayer, layer, sector, nphi, simhit_position_ddu);
      auto hit_projection_on_the_wire_ddu = simhit_position_ddu + hit_to_wire_vector_ddu;
      double distance_to_wire_mm =
          hit_to_wire_vector_ddu.R() / dd4hep::mm; // Explicitly cast to mm, no matter what the default unit is

      ////////////////////////////////////////////
      // POSITION SMEARING AND TIME COMPUTATION //
      ////////////////////////////////////////////
      // xy smearing
      double smearing_xy_mm = random_engine.Gaus(0.0, m_xy_resolution_mm.value());
      double digihit_distance_to_wire_mm = std::max(0.0, distance_to_wire_mm + smearing_xy_mm);
      double drift_time_ns = this->get_drift_time_ns(digihit_distance_to_wire_mm);

      // z smearing
      double smearing_z_ddu = random_engine.Gaus(0.0, m_z_resolution_mm.value() * dd4hep::mm);
      auto wire_direction_ez_ddu = (m_wt_info->Calculate_wire_vector_ez(superlayer, layer, sector, nphi)).Unit();
      hit_projection_on_the_wire_ddu +=
          smearing_z_ddu *
          wire_direction_ez_ddu; // Need to multiply smearing_z_ddu with dd4hep::mm to cast into default units

      // Limit z to values inside the drift chamber.
      // NB: can lead to a peak at z=Lhalf and z=-Lhalf
      hit_projection_on_the_wire_ddu.SetZ(
          std::clamp(hit_projection_on_the_wire_ddu.Z(), -(this->m_wt_info->Lhalf), this->m_wt_info->Lhalf));

      // Convert to edm4hep vector and cast to mm
      edm4hep::Vector3d digihit_position_mm = this->toEDM4hepVector(hit_projection_on_the_wire_ddu) * (1 / dd4hep::mm);

      double distance_to_readout_mm =
          (this->m_wt_info->Lhalf / dd4hep::mm - std::abs(digihit_position_mm.z)) / std::cos(WireStereoAngle);
      double travel_time_ns = this->get_signal_travel_time_ns(distance_to_readout_mm);

      double arrival_time_ns = simhit.getTime() + drift_time_ns + travel_time_ns;

      // Create a HitInfo object and add it to the vector
      HitInfo hit_info;
      hit_info.simhit = &simhit;
      hit_info.arrival_time_ns = arrival_time_ns;
      hit_info.position_mm = digihit_position_mm;
      hit_info.distance_to_wire_mm = digihit_distance_to_wire_mm;
      hit_info_vector.push_back(hit_info);
    }

    // Sort the hit_info vector by time so that we can determine the trains
    std::ranges::sort(hit_info_vector, {}, &HitInfo::arrival_time_ns);

    std::vector<std::vector<HitInfo>> hit_train_vector;
    hit_train_vector.reserve(hit_info_vector.size());
    if (!hit_info_vector.empty()) {
      // Start the first train with the very first hit
      hit_train_vector.push_back({hit_info_vector.front()});

      for (size_t i = 1; i < hit_info_vector.size(); ++i) {
        const auto& current_hit = hit_info_vector[i];
        const auto& last_hit_in_train = hit_train_vector.back().back();

        // Check if the current hit is within the dead time of the last hit in the train
        if (current_hit.arrival_time_ns - last_hit_in_train.arrival_time_ns < m_deadtime_ns.value()) {
          // If yes, add it to the current train
          hit_train_vector.back().push_back(current_hit);
        } else {
          // If no, start a new train
          hit_train_vector.emplace_back(1, current_hit);
        }
      }
    }

    // Now loop over the time trains and create a digihit for each train
    // Each train is a collection of hits where there is no time gap between hits larger than the dead time
    for (const auto& hit_train : hit_train_vector) {
      if (hit_train.empty())
        continue; // Shouldn't really occur, but just to be safe

      // If the DigiHit time would fall outside the readout window, do not create a DigiHit and continue to the next
      // train
      if (hit_train.front().arrival_time_ns < m_ReadoutWindowStartTime_ns.value() ||
          hit_train.front().arrival_time_ns >
              m_ReadoutWindowStartTime_ns.value() + m_ReadoutWindowDuration_ns.value()) {
        continue;
      }

      // Sum of all energy deposits in the train
      double edep_sum_GeV = 0.0;

      // Map to store the information for cluster calculation
      std::unordered_map<podio::ObjectID, ParticleClusterInfo> cluster_info_map;
      cluster_info_map.reserve(hit_train.size());

      // Loop over the hits in the train to do:
      // 1) Sum the energy deposits
      // 2) Collect information for cluster calculation
      for (const auto& hit_info : hit_train) {
        const auto& simhit = hit_info.simhit;

        // Integrate the deposited energy
        edep_sum_GeV += simhit->getEDep();

        /////////////////////////
        // CLUSTER INFORMATION //
        /////////////////////////

        // Each particle will create a different number of clusters (different beta*gamma values)
        // So store the MCparticles in a map for later cluster calculations
        auto mcparticle = simhit->getParticle();
        auto object_id = mcparticle.getObjectID();

        // Check if the particle is already in the map
        auto [it, new_entry] = cluster_info_map.try_emplace(object_id, ParticleClusterInfo{});
        auto& cluster_info = it->second;

        // NB: at the moment, hits from secondary particles (isProducedBySecondary() flag) cannot be treated perfectly
        // accurate, because the beta*gamma of that secondary particle cannot be retrieved This will need to be fixed in
        // WireTrackerDigi_v02, with the full waveform digitisation

        if (new_entry) {
          // As simplfication: just take the betagamma value from the first hit we encounter (unlikely to change much
          // over the course of one cell)
          double mass_GeV = mcparticle.getMass();
          double momentum_GeV = edm4hep::utils::magnitude(mcparticle.getMomentum());
          if (mass_GeV < 1e-9 * dd4hep::GeV) {
            // Must be a hit from a secondary associated to a photon (likely secondary is an electron)
            // Use electron mass as approximation
            mass_GeV = 0.000511;
          }
          cluster_info.beta_gamma =
              std::clamp(momentum_GeV / mass_GeV, 0.5, 20000.0); // Clamp to parametrisation range in delphes
          cluster_info.path_length_mm = simhit->getPathLength();
        } else {
          // If the particle is already present, update the existing entry
          cluster_info.path_length_mm += simhit->getPathLength();
        }

      } // end of loop over hit_info vector in this entry of the hit_train

      /////////////////////////
      // CLUSTER CALCULATION //
      /////////////////////////

      // Total number of clusters in cell built from each particle's contribution
      unsigned int total_nclusters = 0;

      // Calculate the number of clusters for each particle in the cell
      for (const auto& [object_id, particle_info] : cluster_info_map) {
        // Get number of clusters per length from delphes
        // Output from delphes function is in 1/m, so to convert to 1/mm we need to scale accordingly
        double nclusters_per_mm = m_delphesTrkUtil.Nclusters(particle_info.beta_gamma, m_GasType.value()) / 1000.0;
        double nclusters_mean = nclusters_per_mm * particle_info.path_length_mm;

        total_nclusters += sample_zero_truncated_poisson(nclusters_mean, random_engine);
      }

      /////////////////////////////
      // SAVING THE SENSEWIREHIT //
      /////////////////////////////

      // Use the first hit in the train for the time, position, and distance to wire
      const auto& first_hit = hit_train.front();
      auto sense_wire_hit = output.create();
      sense_wire_hit.setCellID(cellID);
      sense_wire_hit.setType(0);
      sense_wire_hit.setQuality(0);
      sense_wire_hit.setTime(first_hit.arrival_time_ns);
      sense_wire_hit.setEDep(edep_sum_GeV);
      sense_wire_hit.setEDepError(0.0);
      sense_wire_hit.setPosition(first_hit.position_mm);
      sense_wire_hit.setPositionAlongWireError(m_z_resolution_mm);
      sense_wire_hit.setWireAzimuthalAngle(WireAzimuthalAngle);
      sense_wire_hit.setWireStereoAngle(WireStereoAngle);
      sense_wire_hit.setDistanceToWire(first_hit.distance_to_wire_mm);
      sense_wire_hit.setDistanceToWireError(m_xy_resolution_mm);

      // Clusters are added to the SenseWireHit as vector member containing the number of electrons in each cluster
      // The length of this vector is the total number of clusters in the cell
      // For now, we do not calculate the size of each cluster, so we just fill it with a dummy value
      for (unsigned int i = 0; i < total_nclusters; ++i) {
        sense_wire_hit.addToNElectrons(-1);
      }

      /////////////////////
      // SAVING THE LINK //
      /////////////////////

      auto link = links.create();
      link.setFrom(sense_wire_hit);
      link.setTo(*(first_hit.simhit));

    } // end of loop over hit_train_vector

  } // end of loop over the cells

  return std::make_tuple(std::move(output), std::move(links));
}

double WireTrackerDigi_v01::get_drift_time_ns(double distance_to_wire_mm) const {
  // Calculate the drift time based on the distance to the wire
  // This is a preliminary implementation that needs to be updated with a realistic model
  // For now, we use a simple linear model with a constant drift velocity

  // Convert distance to wire from mm to um
  double distance_to_wire_um = distance_to_wire_mm * 1000.0;

  // Calculate the drift time in ns
  double drift_time_ns = distance_to_wire_um / m_drift_velocity_um_per_ns.value();
  return drift_time_ns;
}

double WireTrackerDigi_v01::get_signal_travel_time_ns(double distance_to_readout_mm) const {
  // Calculate the time it takes for the signal to travel along the wire to the readout electronics

  // Calculate the signal travel time in ns
  double signal_travel_time_ns = distance_to_readout_mm / m_signal_velocity_mm_per_ns.value();
  return signal_travel_time_ns;
}

double WireTrackerDigi_v01::get_default_drift_velocity_um_per_ns() const {
  // Return the default drift velocity based on the gas type
  // Currently, all gas types return the same value as placeholder
  switch (m_GasType.value()) {
  case 0: // He(90%)-Isobutane(10%)
    return 25.0;
  case 1: // pure He
    warning()
        << "Pure Helium gas selected, but no specific drift velocity implemented. Using default value of 25 um/ns."
        << endmsg;
    return 25.0;
  case 2: // Ar(50%)-Ethane(50%)
    warning() << "Ar-Ethane gas mixture selected, but no specific drift velocity implemented. Using default value of "
                 "25 um/ns."
              << endmsg;
    return 25.0;
  case 3: // pure Ar
    warning() << "Pure Argon gas selected, but no specific drift velocity implemented. Using default value of 25 um/ns."
              << endmsg;
    return 25.0;
  default:
    warning() << "Unknown gas type " << m_GasType.value()
              << ", using default drift velocity for He-Isobutane (25 um/ns)" << endmsg;
    return 25.0;
  }
}
