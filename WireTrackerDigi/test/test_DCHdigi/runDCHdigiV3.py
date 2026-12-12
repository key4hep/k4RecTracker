# Gaudi steering file for the split wire-tracker digitization chain
#
# To execute:
# k4run runDCHdigiV3.py

from Configurables import EventDataSvc, UniqueIDGenSvc, EventCounter
from k4FWCore import ApplicationMgr, IOSvc
from Gaudi.Configuration import INFO, THistSvc

svc = IOSvc("IOSvc")
svc.Input = [ "dch_proton_10GeV.root"]
svc.Output = "dch_proton_10GeV_digi.root"

from Configurables import GeoSvc
geoservice = GeoSvc("GeoSvc")
geoservice.detectors = ['./compact/DCH_standalone_o1_v02.xml']

from Configurables import WireTrackerDigi_v02, DistributeClustersInGas, WaveformFromWireTracker

######################################################
# 1) Gas-cluster generation
######################################################
GasClusters = DistributeClustersInGas("GasClusters")
GasClusters.InputSimHitCollection = ["DCHCollection"]
GasClusters.OutputClusterCollection = ["GasIonizationClusters"]
GasClusters.DetectorName = "DCH_v2"
GasClusters.create_debug_histograms = True
GasClusters.KeepOnlyPrimaryHits = False

# Gas / ionization properties
GasClusters.MeanExcitationEnergy_eV = 48.48
GasClusters.GasDensity_g_cm3 = 3.984e-4
GasClusters.W_eff_eV = 35.0
GasClusters.OutputLevel = INFO

######################################################
# 2) Direct DigiHit production
#    Output: edm4hep::SenseWireHitCollection
######################################################
WireTrackerDigi = WireTrackerDigi_v02("WireTrackerDigi")
WireTrackerDigi.InputClusterCollection=["GasIonizationClusters"]
WireTrackerDigi.OutputDigiHitCollection = ["SenseWire_DigiCollection"]
WireTrackerDigi.DigiSimAssociationCollection = ["SenseWire_DigiSimAssociationCollection"]
WireTrackerDigi.DetectorName="DCH_v2"
WireTrackerDigi.create_debug_histograms=True
# Smearing
WireTrackerDigi.zResolution_mm=1
WireTrackerDigi.xyResolution_mm=0.1
#LUT
WireTrackerDigi.XTFileName = "par.root"
WireTrackerDigi.OutputLevel=INFO

######################################################
# 3) Waveform production
#    Output: left/right edm4hep::RawTimeSeriesCollection
######################################################
Waveform = WaveformFromWireTracker("Waveform")

Waveform.InputClusterCollection = ["GasIonizationClusters"]
Waveform.DigiWaveformLCollection = ["Digitized_WaveformsL"]
Waveform.DigiWaveformRCollection = ["Digitized_WaveformsR"]

Waveform.DetectorName = "DCH_v2"
Waveform.create_debug_histograms = True

# input files for LUT and noise
Waveform.XTFileName = "par.root"

# Avalanche
Waveform.GasGain = 2.0e5
Waveform.PolyaTheta = 0.5

# Analog Waveform
Waveform.PulseStart_ns = 0.0
Waveform.PulseWindow_ns = 200.0
Waveform.PulseBinSize_ns = 1.0
Waveform.PulseAmplitudeScale = 5.e-6
Waveform.PulseRiseTime_ns = 1.0
Waveform.PulseFallTime_ns = 7.0
Waveform.WaveformStartTime_ns = -10.0
Waveform.WaveformTimeWindow_ns = 2000.0
Waveform.WaveformBinSize_ns = 0.5

# Electronics
Waveform.FrontEndGain = 1.0
Waveform.EnableImpedanceMismatch = True
Waveform.MatchingRes_Ohm = 330.0
Waveform.TubeImpedance_Ohm = 50.0
Waveform.EnableElectronicsTF = True
Waveform.ElectronicsTauRise_ns = 3.0
Waveform.ElectronicsTauFall1_ns = 9.0
Waveform.ElectronicsTauFall2_ns = 25.0
Waveform.ElectronicsMixFraction = 0.5
Waveform.ElectronicsKernelLength_ns = 200.0


# Electronic noise configuration
# Supported models: "None", "White", "FFT"
Waveform.NoiseModel = "White"

# Gaussian white noise parameters
Waveform.WhiteNoiseRMS_mV = 1.0

# FFT-based colored noise parameters
Waveform.NoiseFileName = "par.root"
Waveform.NoiseDirName = "fft_noise"
Waveform.NoiseScale = 1.e-3
Waveform.NoiseRemoveDC = True

# Digitization
Waveform.DoWaveformDigitization = True
Waveform.ADCSamplePeriod_ns = 0.5
Waveform.ADCPolarity = 1
Waveform.ADCBits = 12
Waveform.ADCLSB_mV = 1.0
Waveform.ADCBaseline_mV = 50.0

Waveform.OutputLevel = INFO

THistSvc().Output = ["rec DATAFILE='DCHdigi_debug.root' TYP='ROOT' OPT='RECREATE'"]
THistSvc().PrintAll = True
THistSvc().AutoSave = True
THistSvc().AutoFlush = True
THistSvc().OutputLevel = INFO

#Event counter
eventCounter = EventCounter("ProcessEvents", OutputLevel=INFO, Frequency=1)

mgr = ApplicationMgr(
    TopAlg=[GasClusters, WireTrackerDigi, Waveform, eventCounter],
    EvtSel="NONE",
    EvtMax=-1,
    ExtSvc=[
        geoservice,
        EventDataSvc("EventDataSvc"),
        UniqueIDGenSvc("uidSvc")
    ],
    OutputLevel=INFO,
)
