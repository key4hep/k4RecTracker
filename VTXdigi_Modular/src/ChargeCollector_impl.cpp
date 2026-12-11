// VTXdigi_Modular/src/ChargeCollector_impl.cpp

#include "../src/ChargeCollector_impl.h"
#include "VTXdigi_tools.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <utility>

namespace VTXdigi_tools {
using ::VTXdigi_Modular; // "unqualified name introduction from global namespace" (just so I remember what to call this
                         // in C++ speak)

std::unique_ptr<IChargeCollector> CreateChargeCollector(const VTXdigi_Modular& digitizer,
                                                        const std::string& algorithm) {
  std::unique_ptr<IChargeCollector> chargeCollector;

  if (algorithm == "ChargeCollectionMap") {
    chargeCollector = std::make_unique<ChargeCollector_CCMap>(digitizer);
  } else if (algorithm == "Drift") {
    throw GaudiException("ChargeCollector_Drift not implemented yet.", "VTXdigi_Modular::CreateChargeCollector()",
                         StatusCode::FAILURE);
  } else if (algorithm == "Fast") {
    throw GaudiException("ChargeCollector_Fast not implemented yet.", "VTXdigi_Modular::CreateChargeCollector()",
                         StatusCode::FAILURE);
  } else if (algorithm == "SinglePixel") {
    chargeCollector = std::make_unique<ChargeCollector_SinglePixel>(digitizer);
  } else if (algorithm == "Debug") {
    chargeCollector = std::make_unique<ChargeCollector_Debug>(digitizer);
  } else {
    throw GaudiException("Unknown ChargeCollector type: " + algorithm, "VTXdigi_Modular::CreateChargeCollector()",
                         StatusCode::FAILURE);
  }

  digitizer.info() << " - Created charge collector with algorithm " << algorithm << endmsg;
  return chargeCollector;
}

Path::Path(const SimHitWrapper& simHit, const TGeoHMatrix& trafoMatrix, const VTXdigi_Modular& digitizer,
           double w_offset) {
  const bool printDebug = digitizer.msgLevel() <= MSG::DEBUG;
  const dd4hep::rec::Vector3D simPos = simHit.truthPos();
  charge = simHit.charge();

  const double momentumEps = 1e-10;
  double momentum_global[3] = {static_cast<double>(simHit.hitPtr()->getMomentum().x),
                               static_cast<double>(simHit.hitPtr()->getMomentum().y),
                               static_cast<double>(simHit.hitPtr()->getMomentum().z)};
  if (std::abs(momentum_global[0]) < momentumEps && std::abs(momentum_global[1]) < momentumEps &&
      std::abs(momentum_global[2]) < momentumEps) {
    digitizer.warning() << "SimHit momentum is zero (ie. smaller than " << momentumEps << "). Skipping simHit."
                        << endmsg;
    isValid = false;
    return;
  }

  double momentum_local[3];
  trafoMatrix.MasterToLocalVect(momentum_global, momentum_local);
  const double momentum_local_normSq = momentum_local[0] * momentum_local[0] + momentum_local[1] * momentum_local[1] +
                                       momentum_local[2] * momentum_local[2];

  /* Compute linear approximation of the path */
  lengthG4 = simHit.hitPtr()->getPathLength();

  /* Step 1 - compute entry point & travel vector*/
  if (momentum_local[2] * momentum_local[2] / momentum_local_normSq < kMinPathCosTheta * kMinPathCosTheta) {
    digitizer.debug() << "SimHit momentum is (almost) parallel to the sensor surface (" << momentum_local[0] << ", "
                      << momentum_local[1] << ", " << momentum_local[2] << ")." << endmsg;

    travel = dd4hep::rec::Vector3D(momentum_local[0], momentum_local[1], 0.);
    travel = 2. * lengthG4 * travel.unit(); // double the length to make sure the clipping in step 2 does not cut off
                                            // too much (eg. when the pos is exactly at the sensor edge)
    entry = simPos - 0.5 * travel;
  } else {
    const double scaleFactor_travel = digitizer.ActiveVolumeDimensions().at(2) / std::abs(momentum_local[2]);
    travel = scaleFactor_travel * dd4hep::rec::Vector3D(momentum_local[0], momentum_local[1], momentum_local[2]);

    double shiftDist_w;
    if (travel.z() >= 0.0) {
      shiftDist_w = simPos.z() + 0.5 * digitizer.ActiveVolumeDimensions().at(2);
    } else {
      shiftDist_w = simPos.z() - 0.5 * digitizer.ActiveVolumeDimensions().at(2);
    }
    const double scaleFactor_entry = shiftDist_w / travel.z();
    entry = simPos - scaleFactor_entry * travel;
  }

  /* Step 2 - clip path to sensor edges (in u/v) */
  std::array<double, 2> t = {0., 1.}; // parametrize path as entry + t*travel; t in [0,1]
  t = ComputePathClippingFactors(t, entry.x(), travel.x(), digitizer.ActiveVolumeDimensions().at(0));
  t = ComputePathClippingFactors(t, entry.y(), travel.y(), digitizer.ActiveVolumeDimensions().at(1));
  if (t[0] != 0.0 || t[1] != 1.0) {
    if (0.0 <= t[0] && t[0] < t[1] && t[1] <= 1.0) {
      /* valid clipping */
      if (printDebug)
        digitizer.debug() << "       - Clipping SimHitPath with t [" << t[0] << ", " << t[1]
                          << "]. PathLength changed to " << static_cast<int>((t[1] - t[0]) * travel.r() * mm_to_um)
                          << " um from " << static_cast<int>(travel.r() * mm_to_um) << " um" << endmsg;

      entry = entry + t[0] * travel;
      travel = (t[1] - t[0]) * travel;
    } else {
      /* invalid clipping, shouldn't happen */
      digitizer.warning() << "VTXdigi_tools::ConstructPath() - invalid clipping factors t = [" << t[0] << ", " << t[1]
                          << "]. Path might lie completely outside the sensor." << endmsg;
      digitizer.debug() << " -> entry (" << entry.x() << ", " << entry.y() << ", " << entry.z() << ") mm, exit ("
                        << entry.x() + travel.x() << ", " << entry.y() + travel.y() << ", " << entry.z() + travel.z()
                        << ") mm, sensor dim. (+-" << digitizer.ActiveVolumeDimensions().at(0) / 2 << ", +-"
                        << digitizer.ActiveVolumeDimensions().at(1) / 2 << ") mm" << endmsg;
      digitizer.debug() << " -> Path length " << static_cast<int>(travel.r() * mm_to_um) << " um, in G4 "
                        << static_cast<int>(simHit.hitPtr()->getPathLength() * mm_to_um) << " um" << endmsg;
      isValid = false;
      return;
    }
  }

  /* Step 3 -check that path is not much longer than the length it had in Geant4. Order of steps 2 and 3 is important!
   */
  if (travel.r() > kPathLengthTolerance * lengthG4) {
    if (printDebug)
      digitizer.debug() << "       - Shortening path length from " << static_cast<int>(travel.r() * mm_to_um)
                        << " um to " << static_cast<int>(lengthG4 * mm_to_um)
                        << " um (the respective path length in Geant4)." << endmsg;

    /* make sure the path stays centred around the simTrackerHit position */
    const double t_simPos = ((simPos - entry).dot(travel)) / (travel.r() * travel.r());

    const double t_length_halved =
        0.5 * lengthG4 / travel.r(); // length of the new path in terms of t [0,1] on old path, halved
    const double t_center = std::max(
        t_length_halved, std::min(t_simPos, 1. - t_length_halved)); // center of new path clamped to [t_length_half, 1 -
                                                                    // t_length_half] while not exceeding [0,1]

    const double t_min = t_center - t_length_halved;
    const double t_max = t_center + t_length_halved;

    entry = entry + t_min * travel;
    travel = (t_max - t_min) * travel;
  }

  /* Step 4 - apply w_offset (if any) */
  if (w_offset != 0.0) {
    entry.z() += w_offset;
    // now trim the path to sensor thickness again
    const double thickness = digitizer.ActiveVolumeDimensions().at(2);
    dd4hep::rec::Vector3D exit = entry + travel;
    if (std::abs(entry.z()) > 0.5 * thickness && std::abs(exit.z()) > 0.5 * thickness) {
      // Both entry and exit are outside the sensor. drop this path
      isValid = false;
      return;
    }
    t = {0., 1.};
    t = ComputePathClippingFactors(t, entry.z(), travel.z(), thickness);
    /* No need to do the checks here, valid clipping is ensured */
    if (t[0] != 0.0) {
      entry = entry + t[0] * travel;
      travel = (t[1] - t[0]) * travel;
      charge *= (1.0 - t[0]); // scale charge by the fraction of the path that is still inside the sensor
    } else if (t[1] != 1.0) {
      travel = t[1] * travel;
      charge *= t[1]; // scale charge by the fraction of the path that is still inside the sensor
    }
  }

  if (printDebug)
    digitizer.debug() << "       - Constructed path, length " << travel.r() * mm_to_um << " um (G4-length "
                      << lengthG4 * mm_to_um << " um), entry (" << entry.x() << ", " << entry.y() << ", " << entry.z()
                      << ") mm, exit (" << entry.x() + travel.x() << ", " << entry.y() + travel.y() << ", "
                      << entry.z() + travel.z() << ") mm, " << endmsg;
  isValid = true;
}

std::vector<std::pair<float, dd4hep::rec::Vector3D>>
Path::SampleDepositions(TRandom3& randomGen, const float meanDepositionsPerUm, const TH1D& chargeSamplingHist) const {
  // draw number of depositions from a sub-poissonian distribution
  float width =
      0.51; // width of the sub-poissonian (0.51 resembles what Allpix Squared does very well when PAI is enabled)
  float mean = travel.r() * mm_to_um * meanDepositionsPerUm; // convert from mm to um
  int NDepositions = std::max(1, static_cast<int>(randomGen.Binomial(std::round(mean / width), width)));

  std::vector<std::pair<float, dd4hep::rec::Vector3D>> depositions;
  depositions.reserve(NDepositions);
  float totalDepositedCharge = 0;

  for (int i_dep = 0; i_dep < NDepositions; ++i_dep) {
    int depositionCharge = static_cast<int>(chargeSamplingHist.GetRandom(&randomGen));

    const double t = randomGen.Rndm(); // uniform in (0,1)
    const dd4hep::rec::Vector3D pos = entry + t * travel;

    depositions.push_back(std::make_pair(depositionCharge, pos));
    totalDepositedCharge += depositionCharge;
  }

  // rescale charges to ensure total charge is equal to simHit.charge()
  // will be important when drawing each depositions charge from the straggling distribution
  const float chargeScaler = charge / static_cast<float>(totalDepositedCharge);
  for (auto& dep : depositions) {
    dep.first *= chargeScaler;
  }
  return depositions;
}

std::array<double, 2> ComputePathClippingFactors(std::array<double, 2> t, const double entry_ax, const double travel_ax,
                                                 const double sensorLength_ax) {
  /* only need the components that are parallel to the axis (u/v) that we are clipping */
  const bool positiveDir = travel_ax >= 0.; // false -> path points in negative direction along this axis

  const double minPos = std::min(entry_ax, entry_ax + travel_ax);
  if (minPos < -0.5 * sensorLength_ax) {
    /* path extends out of sensor in negative direction*/

    const double t_clip = (-minPos - 0.5 * sensorLength_ax) / std::abs(travel_ax);
    if (positiveDir) {
      t[0] = std::max(t[0], t_clip);
    } else {
      t[1] = std::min(t[1], 1 - t_clip);
    }
  }

  const double maxPos = std::max(entry_ax, entry_ax + travel_ax);
  if (maxPos > 0.5 * sensorLength_ax) {
    const double t_clip = (maxPos - 0.5 * sensorLength_ax) / std::abs(travel_ax);

    if (positiveDir) {
      t[1] = std::min(t[1], 1 - t_clip);
    } else {
      t[0] = std::max(t[0], t_clip);
    }
  }

  return t;
}

/* -- CCMap approach -- */

ChargeCollectionMap::ChargeCollectionMap(const std::string& ccmapFileName, const VTXdigi_Modular& digitizer)
    : m_shiftCollectionDepthToCenter(digitizer.CCMap_ShiftCollectionDepthToCenter()) {
  const bool printDebug = digitizer.msgLevel() <= MSG::DEBUG;

  if (printDebug)
    digitizer.debug() << " - Constructing CCMap from file \"" << ccmapFileName << "\"." << endmsg;

  /* parse the CCMap in Allpix Squared format
   * See
   * https://indico.cern.ch/event/1489052/contributions/6475539/attachments/3063712/5418424/Allpix_workshop_Lemoine.pdf
   * (slide 10) for more info on fields in the CCMap file */

  if (ccmapFileName.empty())
    throw GaudiException("CCMap file name is empty. A CCMap file must be given to load the map from.",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

  const int headerLines = 5;

  if (printDebug)
    digitizer.debug() << "   - Opening CCMap file \"" << ccmapFileName << "\"." << endmsg;
  std::ifstream ccmapFile(ccmapFileName);
  if (!ccmapFile.is_open())
    throw GaudiException("Could not open CCMap file \"" + ccmapFileName + "\".",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

  std::string line;
  int lineCount = 0;

  /* Parse pixel-pitch, thickness, in-pixel bin count from header (all in 5th line) */
  for (; lineCount < 5; ++lineCount)
    std::getline(ccmapFile, line);
  std::istringstream headerStringStream(line);
  std::string headerEntry;
  std::vector<std::string> headerLineEntries;

  while (std::getline(headerStringStream, headerEntry, ' ')) {
    if (!headerEntry.empty())
      headerLineEntries.push_back(headerEntry);
  }

  if (headerLineEntries.size() != 11)
    throw GaudiException("Invalid number of entries in CCMap file in 5th header line: found " +
                             std::to_string(headerLineEntries.size()) + " entries, expected 11.",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

  for (int j = 0; j < 3; j++) {
    m_voxelCount.at(j) = std::stoi(headerLineEntries.at(7 + j));
  }
  if (printDebug)
    digitizer.debug() << "   - found in-pixel bin count of (" << m_voxelCount.at(0) << ", " << m_voxelCount.at(1)
                      << ", " << m_voxelCount.at(2) << ") from CCMap file header." << endmsg;

  /* compare CCMap parameters (pitch, thickness) to the detector geometry */

  const double eps = 1e-12; // reasonable for number O(0.01) (like sensor thickness in mm) with double precision

  const double ccmapThickness = std::stod(headerLineEntries.at(0)) * um_to_mm;
  if (std::abs(ccmapThickness - digitizer.ActiveVolumeDimensions().at(2)) > eps)
    throw GaudiException("Sensor thickness mismatch between CCMap file and detector geometry: CCMap file specifies " +
                             std::to_string(ccmapThickness) + " mm, but geometry has " +
                             std::to_string(digitizer.ActiveVolumeDimensions().at(2)) + " mm active volume thickness.",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

  const std::array<double, 2> pitch = {std::stod(headerLineEntries.at(1)) * um_to_mm,
                                       std::stod(headerLineEntries.at(2)) * um_to_mm};
  if (std::abs(pitch[0] - digitizer.PixelPitch().at(0)) > eps ||
      std::abs(pitch[1] - digitizer.PixelPitch().at(1)) > eps) {
    if (!digitizer.CCMap_IgnorePitch())
      throw GaudiException("Pixel pitch mismatch between CCMap file and detector geometry: CCMap file specifies (" +
                               std::to_string(pitch[0]) + ", " + std::to_string(pitch[1]) + ") mm, but geometry has (" +
                               std::to_string(digitizer.PixelPitch().at(0)) + ", " +
                               std::to_string(digitizer.PixelPitch().at(1)) + ") mm.",
                           "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

    else
      digitizer.warning() << "Pixel pitch mismatch between CCMap file and detector geometry. CCMap file: " << pitch[0]
                          << "mm, geometry: " << digitizer.PixelPitch().at(0)
                          << "mm. Ignored because ChargeCollectionMap_IgnorePitch is set to true." << endmsg;
  }

  digitizer.debug() << "   - Found matching pixel pitch and sensor thickness in CCMap file." << endmsg;

  /* Get matrix size (5x5, 7x7, ...) from the length of the first line after the header */
  bool foundDataLine = false;
  while (std::getline(ccmapFile, line)) {
    if (line.empty() || line[0] == '#') {
      if (printDebug)
        digitizer.debug() << "VTXdigi_tools::ChargeCollectionMap::ChargeCollectionMap(): Empty or comment line found "
                             "in CCMap file at line "
                          << lineCount + 1 << ". Ignoring" << endmsg;
      continue;
    }

    // count whitespace-separated tokens, robust against repeated spaces, tabs and trailing whitespace / CR
    std::istringstream lineStream(line);
    std::string token;
    int tokenCount = 0;
    while (lineStream >> token)
      ++tokenCount;

    const int entryCount = tokenCount - 3; // first 3 entries are bin indices
    m_matrixSize = static_cast<int>(std::lround(std::sqrt(std::max(entryCount, 0))));
    if (m_matrixSize * m_matrixSize != entryCount)
      throw GaudiException("First data line in CCMap file has " + std::to_string(entryCount) +
                               " matrix entries (after 3 bin indices), which is not a perfect square. File: " +
                               digitizer.CCMap_FileName(),
                           "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

    foundDataLine = true;
    break;
  }
  if (!foundDataLine)
    throw GaudiException("Could not find a data line after header in CCMap file: " + digitizer.CCMap_FileName(),
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

  if (m_matrixSize < 3 || m_matrixSize % 2 == 0)
    throw GaudiException("Matrix size must be an odd integer >= 3, but is " + std::to_string(m_matrixSize) + ".",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);
  m_matrixSize_half = (m_matrixSize - 1) / 2;
  if (printDebug)
    digitizer.debug() << "   - Inferred matrix size of " << m_matrixSize << " from first line." << endmsg;

  /* Set up the matrix vector */
  m_matrices.assign(m_voxelCount.at(0) * m_voxelCount.at(1) * m_voxelCount.at(2) * m_matrixSize * m_matrixSize, 0.f);

  /* set up mapping from Allpix2 CCMap format
   *   (row-major, starts on bottom left)
   * to the format expected by the ChargeCollectionMap class
   *   (row-major, starts on top-left) */
  std::unordered_map<int, int> indexMapping; // i: index in local format; indexMapping[i]: index in Allpix2 format
  for (int i_u = 0; i_u < m_matrixSize; i_u++) {
    for (int i_v = 0; i_v < m_matrixSize; i_v++) {
      const int i_AP2 = i_u + (m_matrixSize - 1 - i_v) * m_matrixSize;
      int i_VTXdigi = i_u + i_v * m_matrixSize;
      indexMapping[i_VTXdigi] = i_AP2;
    }
  }

  /* Now we can finally start parsing the matrix values */
  ccmapFile.clear();
  ccmapFile.seekg(0, std::ios::beg);
  for (int i = 0; i < headerLines; ++i) // advance past header again
    std::getline(ccmapFile, line);

  if (printDebug)
    digitizer.debug() << "   - Parsing CCMap file, filling into CCMap objects." << endmsg;
  std::vector<float> matricesEntrySum_perWBin;
  matricesEntrySum_perWBin.resize(m_voxelCount.at(2), 0.f);
  float matricesEntrySum = 0.f;

  std::vector<bool> matrixIsSet(m_voxelCount.at(0) * m_voxelCount.at(1) * m_voxelCount.at(2), false);

  lineCount = headerLines + 1;
  while (std::getline(ccmapFile, line)) {
    if (line.empty() || line[0] == '#') {
      if (printDebug)
        digitizer.debug() << "VTXdigi_tools::ChargeCollectionMap::ChargeCollectionMap(): Empty or comment line found "
                             "in CCMap file at line "
                          << lineCount + 1 << ". Ignoring" << endmsg;
      continue;
    }

    std::istringstream stringStream(line);
    std::vector<std::string> lineEntries;
    std::string entryString;

    /* read the line & do sanity checks */
    while (std::getline(stringStream, entryString, ' ')) {
      if (!entryString.empty())
        lineEntries.push_back(entryString);
    }

    if (static_cast<int>(lineEntries.size()) != 3 + m_matrixSize * m_matrixSize)
      throw GaudiException("Invalid number of entries in CCMap file at line " + std::to_string(lineCount + 1) +
                               ": found " + std::to_string(lineEntries.size()) + " entries, but expected " +
                               std::to_string(3 + m_matrixSize * m_matrixSize) + " (3 for bin indices, " +
                               std::to_string(m_matrixSize * m_matrixSize) + " for matrix values).",
                           "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

    /* Get voxel indices (first 3 line entries) */
    VoxelIndex voxI({std::stoi(lineEntries[0]) - 1, std::stoi(lineEntries[1]) - 1,
                     std::stoi(lineEntries[2]) - 1}); // Allpix2 input is 1-indexed. Insane, I know.

    if (voxI.at(0) < 0 || voxI.at(0) >= m_voxelCount[0] || voxI.at(1) < 0 || voxI.at(1) >= m_voxelCount[1] ||
        voxI.at(2) < 0 || voxI.at(2) >= m_voxelCount[2])
      throw GaudiException("Invalid in-pixel bin indices in CCMap file at line " + std::to_string(lineCount + 1) +
                               ": got (" + std::to_string(voxI.at(0)) + ", " + std::to_string(voxI.at(1)) + ", " +
                               std::to_string(voxI.at(2)) + "), but expected ranges are [0, " +
                               std::to_string(m_voxelCount[0] - 1) + "], [0, " + std::to_string(m_voxelCount[1] - 1) +
                               "], [0, " + std::to_string(m_voxelCount[2] - 1) + "].",
                           "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

    const int matrixIndex =
        voxI.at(0) + voxI.at(1) * m_voxelCount.at(0) + voxI.at(2) * m_voxelCount.at(0) * m_voxelCount.at(1);
    if (matrixIsSet.at(matrixIndex))
      throw GaudiException("Duplicate matrix for in-pixel bin indices (" + std::to_string(voxI.at(0)) + ", " +
                               std::to_string(voxI.at(1)) + ", " + std::to_string(voxI.at(2)) +
                               ") found in CCMap file at line " + std::to_string(lineCount + 1),
                           "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);
    matrixIsSet.at(matrixIndex) = true;

    /* Parse matrix values & set it */
    std::vector<float> matrixEntries(m_matrixSize * m_matrixSize, 0.);
    float matrixEntrySum = 0.f;
    for (int i = 0; i < m_matrixSize * m_matrixSize; i++) {
      float entry = std::stof(lineEntries[3 + indexMapping[i]]); // NaN check done on sum
      if (entry < kCCMapEntryMinimum)
        entry = 0.f; // avoid very small entries for performace
      matrixEntries[i] = entry;
      matrixEntrySum += entry;
    }
    if (std::isnan(matrixEntrySum))
      throw GaudiException(
          "VTXdigi_tools::ChargeCollectionMap::ChargeCollectionMap(): Charge sharing matrix for in-pixel bin (" +
              std::to_string(voxI.at(0)) + "," + std::to_string(voxI.at(1)) + "," + std::to_string(voxI.at(2)) +
              ") contains NaN values (sum of entries is NaN).",
          "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

    matricesEntrySum += matrixEntrySum;
    matricesEntrySum_perWBin[voxI.at(2)] += matrixEntrySum;
    SetMatrix(voxI, matrixEntries);

    lineCount++;
  } // loop over lines containing a matrix each

  if (matricesEntrySum <= 0.f)
    throw GaudiException("VTXdigi_tools::ChargeCollectionMap::ChargeCollectionMap(): Sum of all entries in CCMap is "
                         "zero or negative. This is not allowed.",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

  /* check that each matrix has been set */
  for (int j_u = 0; j_u < m_voxelCount.at(0); j_u++) {
    for (int j_v = 0; j_v < m_voxelCount.at(1); j_v++) {
      for (int j_w = 0; j_w < m_voxelCount.at(2); j_w++) {
        const int matrixIndex = j_u + j_v * m_voxelCount.at(0) + j_w * m_voxelCount.at(0) * m_voxelCount.at(1);
        if (!matrixIsSet.at(matrixIndex))
          throw GaudiException("Missing matrix for in-pixel bin indices (" + std::to_string(j_u) + ", " +
                                   std::to_string(j_v) + ", " + std::to_string(j_w) +
                                   ") in CCMap file: " + digitizer.CCMap_FileName(),
                               "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);
      }
    }
  }

  const int matrixCount = m_voxelCount.at(0) * m_voxelCount.at(1) * m_voxelCount.at(2);
  digitizer.info() << " - Loaded CCMap from file. Matrices parsed: " << (matrixCount)
                   << ". Charge collected from sensitive volume: "
                   << matricesEntrySum / static_cast<double>(matrixCount) * 100
                   << " percent (rest is lost, eg recombination)." << endmsg;

  /* Calculate the centre of the charge collection depth distribution and check if shifting the CCMap by
   * -meanCollectionDepth is acceptable (ie. does not lose too much charge) The shift is applied in the Path-computation
   * for every simHit */
  double meanCollectionDepth = 0.0;
  for (int j_w = 0; j_w < m_voxelCount.at(2); j_w++) {
    const double binHeight = ccmapThickness / m_voxelCount.at(2);
    const double w_bin_center = j_w * binHeight + 0.5 * binHeight - 0.5 * ccmapThickness;
    meanCollectionDepth += matricesEntrySum_perWBin.at(j_w) * w_bin_center;
  }
  meanCollectionDepth /= matricesEntrySum;

  if (std::abs(meanCollectionDepth) >= 1.e-5) {
    m_chargeCollectionDepthCenter = static_cast<double>(meanCollectionDepth); // initalised to 0.0
  }

  if (m_shiftCollectionDepthToCenter) {
    if (std::abs(meanCollectionDepth) >= 1.e-5) {
      // check how much charge is lost by shifting the CCMap by -meanCollectionDepth
      double collectedCharge = 0.0, collectedCharge_shifted = 0.0;
      for (int j_w = 0; j_w < m_voxelCount.at(2); j_w++) {
        const double binHeight = ccmapThickness / m_voxelCount.at(2);
        const double w_bin_center = j_w * binHeight + 0.5 * binHeight - 0.5 * ccmapThickness;
        collectedCharge += matricesEntrySum_perWBin.at(j_w);
        if (std::abs(w_bin_center - meanCollectionDepth) < ccmapThickness / 2.0)
          collectedCharge_shifted += matricesEntrySum_perWBin.at(j_w);
      }

      // print messages
      const double maxChargeLoss = 0.005; // 0.5% charge loss due to shifting is acceptable
      if (collectedCharge_shifted < collectedCharge * (1.0 - maxChargeLoss)) {
        digitizer.warning() << " - Shifting CCMap vertically by -meanCollectionDepth = " << -meanCollectionDepth
                            << " mm to center the collection region around the sensor's sensitive surface (w=0). This "
                               "will result in a loss of "
                            << (collectedCharge - collectedCharge_shifted) / collectedCharge * 100
                            << " percent of the charge (because the voxels of the CCMap that are shifted outside the "
                               "sensor active volume collect this fraction of the whole CCMap). Anything above 0.5 "
                               "percent is worrisome. Refer to the readme."
                            << endmsg;
      } else {
        digitizer.info() << " - Will apply a vertical shift by meanCollectionDepth = " << meanCollectionDepth
                         << " mm to charges deposited in the CCMap to center the collection region around the sensor's "
                            "sensitive surface (w=0). This will result in a loss of "
                         << (collectedCharge - collectedCharge_shifted) / collectedCharge * 100
                         << " percent of the charge (loss < 0.5 percent is likely fine)" << endmsg;
      }
    } // if collectionDepth != 0
    else {
      digitizer.info()
          << " - No vertical shift will be applied to charges deposited in the CCMap, as meanCollectionDepth = "
          << meanCollectionDepth << " mm is already centred around the sensor's sensitive surface (w=0)." << endmsg;
    }
  } // if (m_shiftCollectionDepthToCenter)
  else {
    digitizer.warning() << " - No vertical shift will be applied to charges deposited in the CCMap, as "
                           "ChargeCollectionMap_ShiftCollectionDepthToCenter is set to false. This will introduce a "
                           "horizontal offset for angled tracks if the charge collection is not symmetric around w=0. "
                           "The charge collection centre in w is "
                        << m_chargeCollectionDepthCenter << " mm." << endmsg;
  }
}

void ChargeCollectionMap::SetMatrix(const VoxelIndex& voxI, const std::vector<float>& weights) {
  if (static_cast<int>(weights.size()) != m_matrixSize * m_matrixSize)
    throw GaudiException("VTXdigi_tools::ChargeCollectionMap::SetMatrix: weights size (" +
                             std::to_string(weights.size()) + ") does not match matrix size (" +
                             std::to_string(m_matrixSize * m_matrixSize) + ")",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

  /* check if matrix is valid */
  float sum = 0.f;
  for (int row = 0; row < m_matrixSize; ++row) {
    for (int col = 0; col < m_matrixSize; ++col) {
      sum += weights.at(row * m_matrixSize + col);
    }
  }
  if (std::isnan(sum))
    throw GaudiException("VTXdigi_tools::ChargeCollectionMap::SetMatrix: Charge sharing matrix for in-pixel bin (" +
                             std::to_string(voxI.at(0)) + "," + std::to_string(voxI.at(1)) + "," +
                             std::to_string(voxI.at(2)) + ") contains NaN values.",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);
  if (sum < 0 || sum > 1.f + 1.e-5f)
    throw GaudiException("VTXdigi_tools::ChargeCollectionMap::SetMatrix: Charge sharing matrix for in-pixel bin (" +
                             std::to_string(voxI.at(0)) + "," + std::to_string(voxI.at(1)) + "," +
                             std::to_string(voxI.at(2)) + ") has a weight sum of " + std::to_string(sum) +
                             ", but needs to lie in [0,1].",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);

  for (int row = 0; row < m_matrixSize; ++row) {
    for (int col = 0; col < m_matrixSize; ++col) {
      /* weights are given in row-major order, starting at top left.
       * We store charge sharing matrices in col-major order, starting at bottom left (lowest bin index) */
      const int index = FindIndex(voxI, col, row);
      m_matrices.at(index) = weights.at((m_matrixSize - 1 - row) * m_matrixSize + col);
    }
  }
}

void ChargeCollectionMap::SetAllMatrices(const std::vector<float>& weights) {
  for (int j_u = 0; j_u < m_voxelCount.at(0); ++j_u) {
    for (int j_v = 0; j_v < m_voxelCount.at(1); ++j_v) {
      for (int j_w = 0; j_w < m_voxelCount.at(2); ++j_w) {
        SetMatrix({j_u, j_v, j_w}, weights);
      }
    }
  }
}

int ChargeCollectionMap::FindIndex(const VoxelIndex& voxI, const int col, const int row) const {
#ifndef NDEBUG
  if (voxI[0] < 0 || voxI[0] >= m_voxelCount[0] || voxI[1] < 0 || voxI[1] >= m_voxelCount[1] || voxI[2] < 0 ||
      voxI[2] >= m_voxelCount[2]) {
    throw GaudiException("VTXdigi_tools::ChargeCollectionMap::FindIndex: in-pix bin out of range",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);
  }
  if (col < 0 || col >= m_matrixSize || row < 0 || row >= m_matrixSize) {
    throw GaudiException("VTXdigi_tools::ChargeCollectionMap::FindIndex: col or row out of range",
                         "VTXdigi_Modular::ChargeCollectionMap::ChargeCollectionMap()", StatusCode::FAILURE);
  }
#endif

  int index_matrix = voxI[0] + m_voxelCount[0] * (voxI[1] + m_voxelCount[1] * voxI[2]);
  int index_element = col * m_matrixSize + row;
  return index_matrix * m_matrixSize * m_matrixSize + index_element;
}

ChargeCollector_CCMap::ChargeCollector_CCMap(const VTXdigi_Modular& digitizer)
    : IChargeCollector(digitizer), m_CCMap(digitizer.CCMap_FileName(), digitizer) {
  // creates the charge collector map in place

  /* Load charge deposition sampling parameters */
  m_meanDepositionsPerUm = digitizer.MeanDepositionsPerUm();

  // shipped with k4RecTracker, VTXDIGI_MODULAR_DATADIR is set at compile time in CMakeLists.txt
  const std::string chargeDepFileName = VTXDIGI_MODULAR_DATADIR "/chargeDepositionDistribution.csv";
  m_digitizer.info() << " - Loading deposition charge histogram from " << chargeDepFileName << endmsg;

  /* parse the csv file: header lines "# key: value", then one line per bin "lower edge,upper edge,depositions" with the
   * edges in eh-pairs. The bins are contiguous, a bin holds the charges lower <= q < upper. */
  std::ifstream chargeDepFile(chargeDepFileName);
  if (!chargeDepFile.is_open())
    throw GaudiException("Could not open deposition charge histogram file " + chargeDepFileName + ", cannot continue.",
                         "VTXdigi_Modular::ChargeCollector_CCMap::ChargeCollector_CCMap()", StatusCode::FAILURE);

  // the whole entry has to be a finite number, anything else is an error in the file
  const auto parseNumber = [&chargeDepFileName](const std::string& entry, const std::string& where) {
    double value = 0.;
    const char* const entryEnd = entry.data() + entry.size();
    const auto [parseEnd, errorCode] = std::from_chars(entry.data(), entryEnd, value);
    if (errorCode != std::errc() || parseEnd != entryEnd || !std::isfinite(value))
      throw GaudiException("Could not read \"" + entry + "\" (" + where + ") in deposition charge histogram file " +
                               chargeDepFileName + " as a finite number, cannot continue.",
                           "VTXdigi_Modular::ChargeCollector_CCMap::ChargeCollector_CCMap()", StatusCode::FAILURE);
    return value;
  };

  std::unordered_map<std::string, std::string> header; // "# key: value" lines
  std::vector<double> binEdges;                        // in eh-pairs, one more than bins
  std::vector<double> binContents;                     // number of depositions per bin
  double totalDepositions = 0.;
  std::string line;
  int lineCount = 0;
  while (std::getline(chargeDepFile, line)) {
    ++lineCount;
    line.erase(line.find_last_not_of(" \t\r") + 1); // trailing whitespace and CR (npos + 1 = 0 clears blank lines)
    if (line.empty())
      continue;

    if (line[0] == '#') {
      std::istringstream headerStream(line.substr(1));
      std::string key, value;
      if (headerStream >> key && key.back() == ':' && std::getline(headerStream >> std::ws, value))
        header[key.substr(0, key.size() - 1)] = value;
      continue;
    }

    std::istringstream lineStream(line);
    std::string entry;
    std::vector<std::string> lineEntries;
    while (std::getline(lineStream, entry, ','))
      lineEntries.push_back(entry);
    const std::string where = "line " + std::to_string(lineCount);
    if (lineEntries.size() != 3)
      throw GaudiException("Found " + std::to_string(lineEntries.size()) + " comma-separated entries in " + where +
                               " of deposition charge histogram file " + chargeDepFileName +
                               ", expected 3 (lower edge, upper edge, depositions). Cannot continue.",
                           "VTXdigi_Modular::ChargeCollector_CCMap::ChargeCollector_CCMap()", StatusCode::FAILURE);

    const double lowerEdge = parseNumber(lineEntries[0], where);
    const double upperEdge = parseNumber(lineEntries[1], where);
    const double depositions = parseNumber(lineEntries[2], where);
    if (binEdges.empty())
      binEdges.push_back(lowerEdge);
    if (lowerEdge != binEdges.back() || upperEdge <= lowerEdge || depositions < 0.)
      throw GaudiException("Invalid bin in " + where + " of deposition charge histogram file " + chargeDepFileName +
                               ": the bins have to be contiguous (lower edge = upper edge of the previous bin), with "
                               "upper edge > lower edge and depositions >= 0. Cannot continue.",
                           "VTXdigi_Modular::ChargeCollector_CCMap::ChargeCollector_CCMap()", StatusCode::FAILURE);
    binEdges.push_back(upperEdge);
    binContents.push_back(depositions);
    totalDepositions += depositions;
  }

  if (binContents.empty())
    throw GaudiException("No bins found in deposition charge histogram file " + chargeDepFileName +
                             ", cannot continue.",
                         "VTXdigi_Modular::ChargeCollector_CCMap::ChargeCollector_CCMap()", StatusCode::FAILURE);

  // the header gives the number of bins and depositions, to catch truncated or edited files
  for (const std::string key : {"bins", "entries"}) {
    if (!header.contains(key))
      throw GaudiException("Header line \"# " + key + ": <value>\" missing in deposition charge histogram file " +
                               chargeDepFileName + ", cannot continue.",
                           "VTXdigi_Modular::ChargeCollector_CCMap::ChargeCollector_CCMap()", StatusCode::FAILURE);
  }
  if (parseNumber(header.at("bins"), "header bins") != static_cast<double>(binContents.size()) ||
      parseNumber(header.at("entries"), "header entries") != totalDepositions)
    throw GaudiException("Deposition charge histogram file " + chargeDepFileName + " has " +
                             std::to_string(binContents.size()) + " bins with " + std::to_string(totalDepositions) +
                             " depositions, but its header gives bins: " + header.at("bins") +
                             ", entries: " + header.at("entries") + ". Cannot continue.",
                         "VTXdigi_Modular::ChargeCollector_CCMap::ChargeCollector_CCMap()", StatusCode::FAILURE);
  m_digitizer.info() << " - Read " << binContents.size() << " bins with " << totalDepositions << " depositions."
                     << endmsg;

  auto hist_chargeDep = std::make_unique<TH1D>("deposition_charge", "deposition charge;charge [eh-pairs];depositions",
                                               static_cast<int>(binContents.size()), binEdges.data());
  hist_chargeDep->SetDirectory(nullptr); // owned by this class, not by the current ROOT directory
  for (std::size_t i = 0; i < binContents.size(); ++i)
    hist_chargeDep->SetBinContent(static_cast<int>(i) + 1, binContents[i]); // bin 0 is the underflow

  // remove deposition charges above the electron production threshold (Geant4 simulates them as secondaries)
  const double rangeCut_mm = digitizer.SimulationRangeCut();
  const double thresholdEnergy_keV = ElectronProductionThreshold_keV(rangeCut_mm);

  // the file only holds deposition charges below the production threshold of the range cut it was simulated with
  const auto fileRangeCut = header.find("range_cut_mm");
  if (fileRangeCut == header.end()) {
    m_digitizer.warning()
        << "No range cut (header line \"# range_cut_mm: <value>\") in deposition charge histogram file "
        << chargeDepFileName << ", cannot check that it covers SimulationRangeCut = " << rangeCut_mm << " mm."
        << endmsg;
  } else {
    const double fileRangeCut_mm = parseNumber(fileRangeCut->second, "header range_cut_mm");
    if (fileRangeCut_mm < rangeCut_mm)
      m_digitizer.warning() << "Deposition charge histogram file " << chargeDepFileName
                            << " was simulated with a range cut of " << fileRangeCut_mm
                            << " mm, smaller than SimulationRangeCut = " << rangeCut_mm
                            << " mm. It lacks deposition charges between the production thresholds of the two ("
                            << ElectronProductionThreshold_keV(fileRangeCut_mm) << " and " << thresholdEnergy_keV
                            << " keV)." << endmsg;
  }

  const double thresholdCharge = thresholdEnergy_keV * kChargePerkeV; // in eh-pairs
  const int lastBin = hist_chargeDep->GetNbinsX();                    // GetRandom() only samples bins 1 to lastBin
  const double allEntries = hist_chargeDep->Integral(1, lastBin);
  double removedEntries = 0.;
  // the bin containing the threshold is kept
  for (int i = hist_chargeDep->FindFixBin(thresholdCharge) + 1; i <= lastBin; ++i) {
    removedEntries += hist_chargeDep->GetBinContent(i);
    hist_chargeDep->SetBinContent(i, 0.);
  }
  if (removedEntries >= allEntries)
    throw GaudiException("No deposition charges below " + std::to_string(thresholdCharge) + " eh-pairs left in " +
                             chargeDepFileName + ", cannot continue.",
                         "VTXdigi_Modular::ChargeCollector_CCMap::ChargeCollector_CCMap()", StatusCode::FAILURE);
  m_digitizer.info() << " - Removed deposition charges above " << thresholdCharge << " eh-pairs ("
                     << thresholdEnergy_keV << " keV, production threshold for SimulationRangeCut " << rangeCut_mm
                     << " mm): " << 100. * removedEntries / allEntries << " % of the depositions." << endmsg;

  hist_chargeDep->ComputeIntegral(); // so that we don't compute the integral later down the line (which would be slow &
                                     // I am not sure about thread safety)
  m_chargeSamplingHist = std::move(hist_chargeDep);

  m_digitizer.info() << " - ChargeCollector_CCMap constructed successfully." << endmsg;
}

void ChargeCollector_CCMap::FillHit(const SimHitWrapper& simHit, HitMap& hitMap, const TGeoHMatrix& trafoMatrix,
                                    TRandom3& randomGen) const {

  // shift path vertically if the CCMap collects charge assymetrically. This is mathematically equivalent to shifting
  // the CCMap.
  Path path(simHit, trafoMatrix, m_digitizer, m_CCMap.VerticalPathShift());
  if (!path.isValid) [[unlikely]]
    return;

  const auto pixelPitch = m_digitizer.PixelPitch();
  const auto pixelCount = m_digitizer.PixelCount();
  const auto thickness = m_digitizer.ActiveVolumeDimensions().at(2);
  const auto ccmapVoxelCount = m_CCMap.GetVoxelCount();
  for (auto& [charge, pos] : path.SampleDepositions(randomGen, m_meanDepositionsPerUm, *m_chargeSamplingHist)) {
    const auto [pixI, voxI] =
        VTXdigi_tools::Trafo_local_pixIVoxI(pos, pixelPitch, pixelCount, thickness, ccmapVoxelCount);
    DistributeVoxelCharge(hitMap, charge, pixI, voxI, simHit);
  }

  m_digitizer.FillHistograms_fromChargeCollector_perSimHit(simHit.layer(), path.travel, path.lengthG4,
                                                           simHit.truthPos(), trafoMatrix);
}

void ChargeCollector_CCMap::DistributeVoxelCharge(HitMap& hitMap, const float charge, const PixelIndex& pixI,
                                                  const VoxelIndex& voxI, const SimHitWrapper& simHit) const {
  /* cache EVERYTHING because this is the hottest loop */
  const int ccmapSize = m_CCMap.GetSize();
  const int i_u_origin = pixI[0] - m_CCMap.GetSizeHalf(); // pix index of leftmost pixel in CCMap matrix
  const int i_v_origin = pixI[1] - m_CCMap.GetSizeHalf();
  const int pixelCount_u = static_cast<int>(m_digitizer.PixelCount().at(0));
  const int pixelCount_v = static_cast<int>(m_digitizer.PixelCount().at(1));

  const int col_min = std::max(0, -i_u_origin);
  const int col_max = std::min(ccmapSize, pixelCount_u - i_u_origin);

  const int row_min = std::max(0, -i_v_origin);
  const int row_max = std::min(ccmapSize, pixelCount_v - i_v_origin);

  for (int col = col_min; col < col_max; ++col) {
    const int i_u = i_u_origin + col;
    // convert from col in [0, matrixSize) to pixel offset in [-matrixSize_half, matrixSize_half]
    // Note that size_half = (size-1)/2
    for (int row = row_min; row < row_max; ++row) {
      const int i_v = i_v_origin + row;
      const float weight = m_CCMap.GetWeight(voxI, col, row);
      const float chargeToAdd = weight * charge;
      hitMap.FillCharge({i_u, i_v}, chargeToAdd, simHit, ChargeSharingVariance(charge, weight));
    }
  }
}

/* -- Single pixel approach -- */

ChargeCollector_SinglePixel::ChargeCollector_SinglePixel(const VTXdigi_Modular& digitizer)
    : IChargeCollector(digitizer) {
  m_digitizer.debug() << "ChargeCollector_SinglePixel constructed." << endmsg;
}

void ChargeCollector_SinglePixel::FillHit(const SimHitWrapper& simHit, HitMap& hitMap, const TGeoHMatrix& trafoMatrix,
                                          TRandom3& randomGen) const {
  (void)trafoMatrix; // Not used in this implementation of ChargeCollector, but we need to keep it as argument to
                     // conform to the interface. Silences the unused parameter warning.
  (void)randomGen;

  const PixelIndex pixI = Trafo_local_pixI(simHit.truthPos(), m_digitizer.PixelPitch(), m_digitizer.PixelCount());
  hitMap.FillCharge(pixI, simHit.charge(), simHit);
}

/* -- Debug approach -- */

ChargeCollector_Debug::ChargeCollector_Debug(const VTXdigi_Modular& digitizer) : IChargeCollector(digitizer) {
  m_digitizer.debug() << "ChargeCollector_Debug constructed." << endmsg;
}

void ChargeCollector_Debug::FillHit(const SimHitWrapper& simHit, HitMap& hitMap, const TGeoHMatrix& trafoMatrix,
                                    TRandom3& randomGen) const {
  (void)trafoMatrix; // Not used in this implementation of ChargeCollector, but we need to keep it as argument to
                     // conform to the interface. Silences the unused parameter warning.
  (void)randomGen;

  const dd4hep::rec::Vector3D pos_local = simHit.truthPos();
  const float charge = simHit.charge();
  const PixelIndex pixI = Trafo_local_pixI(pos_local, m_digitizer.PixelPitch(), m_digitizer.PixelCount());

  hitMap.FillCharge(pixI, 0.5 * charge, simHit, ChargeSharingVariance(charge, 0.5));
  if (pixI[0] + 1 < static_cast<int>(m_digitizer.PixelCount()[0]))
    hitMap.FillCharge({pixI[0] + 1, pixI[1]}, 0.3 * charge, simHit, ChargeSharingVariance(charge, 0.3));
  if (pixI[1] + 1 < static_cast<int>(m_digitizer.PixelCount()[1]))
    hitMap.FillCharge({pixI[0], pixI[1] + 1}, 0.1 * charge, simHit, ChargeSharingVariance(charge, 0.1));
  if (pixI[1] + 2 < static_cast<int>(m_digitizer.PixelCount()[1]))
    hitMap.FillCharge({pixI[0], pixI[1] + 2}, 0.1 * charge, simHit, ChargeSharingVariance(charge, 0.1));

  if (m_digitizer.msgLevel() <= MSG::VERBOSE) {
    m_digitizer.verbose() << "     - Filling pixels for SimHit at local position (" << pos_local.x() << ", "
                          << pos_local.y() << ", " << pos_local.z() << ")" << endmsg;
    m_digitizer.verbose() << "       - and pixel indices                         (" << pixI[0] << ", " << pixI[1] << ")"
                          << endmsg;
    m_digitizer.verbose() << "       - Charge " << simHit.charge()
                          << " e. Total charge collected in hitMap: " << hitMap.GetTotalCharge() << " e." << endmsg;
  }
}

} // namespace VTXdigi_tools
