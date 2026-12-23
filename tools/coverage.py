"""How much of Orekit the port covers: `uv run python tools/coverage.py [orekit checkout]`.

Counts Java code lines (no comments, blanks or imports) of the classes whose results the port reproduces. A number after
a class is an estimate, by hand, of the share of it that is ported; the rest counts in full. Update when merging a piece.
"""
import collections, pathlib, re, sys

PORTED = """
time: AbsoluteDate=.4 DateComponents=.5 DateTimeComponents=.4 TimeComponents=.4 TimeOffset=.7 TAIScale TTScale TDBScale TCGScale TCBScale GPSScale GalileoScale BDTScale GMSTScale UTCScale=.7 UT1Scale
  UTCTAIOffset TAIUTCDatFilesLoader ConstantOffsetTimeScale OffsetModel
frames: CIRFProvider TIRFProvider ITRFProvider TEMEProvider TODProvider MODProvider GTODProvider EME2000Provider VEISProvider EclipticProvider EOPHistory=.8 EOPEntry PoleCorrection
  RapidDataAndPredictionColumnsLoader=.6 StaticTransform=.5 KinematicTransform=.5 Transform=.4 LOFType=.8 LOF=.5 HelmertTransformation ITRFVersion ITRFVersionLoader EopC04FilesLoader=.9 TopocentricFrame=.4 TopocentricTransformProvider
utils: IERSConventions=.5 LoveNumbers PVCoordinates=.2 TimeStampedPVCoordinatesHermiteInterpolator OccultationEngine TrackingCoordinates
data: PoissonSeries PoissonSeriesParser SeriesTerm PolynomialNutation PolynomialParser FundamentalNutationArguments BodiesElements DelaunayArguments
bodies: JPLEphemeridesLoader=.7 PosVelChebyshev OneAxisEllipsoid=.3 GeodeticPoint=.3
orbits: CartesianOrbit=.4 KeplerianOrbit=.7 CircularOrbit=.7 EquinoctialOrbit=.7 KeplerianAnomalyUtility KeplerianMotionCartesianUtility
  CircularLatitudeArgumentUtility EquinoctialLongitudeArgumentUtility
propagation/integration: AbstractIntegratedPropagator=.3
propagation/numerical: NumericalPropagator=.5 NumericalTimeDerivativesEquations AbstractStateTransitionMatrixGenerator=.6 StateTransitionMatrixGenerator=.8 IntegrableJacobianColumnGenerator=.7
  NumericalPropagationHarvester=.6 NumericalGradientConverter
propagation: AbstractMatricesHarvester=.5
propagation/covariance: StateCovariance=.6
propagation/analytical: KeplerianPropagator=.5 BrouwerLyddanePropagator=.7 EcksteinHechlerPropagator=.7 AbstractAnalyticalPropagator=.4
propagation/analytical/tle: TLE=.5 TLEPropagator=.6 SGP4 SDP4 DeepSDP4 TLEConstants ParseUtils
attitudes: FrameAlignedProvider=.5 LofOffset=.5 NadirPointing=.5 BodyCenterPointing=.5 GroundPointing=.3
forces/maneuvers: Maneuver=.4 ConstantThrustManeuver=.5 ImpulseManeuver=.5 AbstractImpulseManeuver=.5 ImpulseProvider=.3 Control3DVectorCostType=.7
forces/maneuvers/propulsion: BasicConstantThrustPropulsionModel=.6 AbstractConstantThrustPropulsionModel=.5
forces/maneuvers/trigger: DateBasedManeuverTriggers=.6 AbstractManeuverTriggers=.4 ManeuverTriggersResetter=.3
propagation/events: EventState ElevationDetector=.5 EclipseDetector NodeDetector
forces: ForceModel=.3
forces/gravity: HolmesFeatherstoneAttractionModel=.6 ThirdBodyAttraction=.5 AbstractBodyAttraction=.5 NewtonianAttraction=.3 Relativity=.4 SolidTides SolidTidesField
  OceanTides OceanTidesField
forces/gravity/potential: ICGEMFormatReader FESCnmSnmReader FESCHatEpsilonReader AstronomicalAmplitudeReader OceanTidesWave OceanTidesReader
  OceanLoadDeformationCoefficients PiecewisePart PiecewiseSphericalHarmonics TimeDependentHarmonic SecularTrendSphericalHarmonics ConstantSphericalHarmonics
forces/drag: DragForce=.4 IsotropicDrag=.5 AbstractDragForceModel=.3
forces/radiation: SolarRadiationPressure=.4 IsotropicRadiationSingleCoefficient=.4 AbstractRadiationForceModel=.4 ConicallyShadowedLightFluxModel=.4
models/earth: Geoid=.6 GeoMagneticElements GeoMagneticField GeoMagneticFieldFactory=.3 GeoMagneticModelParser EarthStandardAtmosphereRefraction ITURP834AtmosphericRefraction
models/earth/troposphere: AbstractChaoMappingFunction=.5 AbstractVienna=.5 AzimuthalGradientCoefficients CanonicalSaastamoinenModel=.5 ChaoMappingFunction=.5 GlobalMappingFunctionModel=.5
  MariniMurray=.5 MendesPavlisModel=.5 ModifiedHopfieldModel=.5 ModifiedSaastamoinenModel=.5 NiellMappingFunctionModel=.5 RevisedChaoMappingFunction=.5 TroposphericDelay=.7
  TroposphericModelUtils=.6 ViennaACoefficients ViennaModelCoefficientsLoader ViennaModelType ViennaOne=.5 ViennaThree=.5
models/earth/ionosphere: GlobalIonosphereMapModel=.6 KlobucharIonoModel=.5 SingleLayerModelMappingFunction=.5
models/earth/ionosphere/nequick: CCIRLoader FourierTimeSeries=.5 ModipGrid=.6 NeQuickGalileo=.5 NeQuickItu=.5 NeQuickModel=.5 NeQuickParameters=.5 Ray=.5 Segment=.5
models/earth/weather: AbstractGlobalPressureTemperature=.5 CellInterpolator EvaluatedGridEntry GlobalPressureTemperature2=.5 GlobalPressureTemperature2w=.5 GlobalPressureTemperature3=.5
  GlobalPressureTemperature=.6 GptNParser GridEntry Grid SeasonalModel SeasonalModelType
models/earth/displacement: OceanLoadingCoefficientsBlqParser OceanLoadingCoefficients OceanLoading TidalDisplacement Tide
models/earth/atmosphere: NRLMSISE00=.6 HarrisPriester=.5 AbstractSunInfluencedAtmosphere=.5 AbstractJacchiaBowmanModel=.5 DTM2000=.5 JB2006=.5 JB2008=.5 SimpleExponentialAtmosphere=.5
models/earth/atmosphere/data: DtcDataLoader SOLFSMYDataLoader JB2008SpaceEnvironmentData=.8 CssiSpaceWeatherData CssiSpaceWeatherDataLoader AbstractSolarActivityData=.5
files/sp3: SP3=.4 SP3Parser=.8 SP3Header=.2 SP3Coordinate SP3Ephemeris SP3Segment SP3CoordinateHermiteInterpolator SP3Utils
files/ccsds/ndm/odm/oem: Oem=.4 OemParser=.8 OemWriter=.8 OemData=.6 OemMetadata=.6 OemMetadataKey=.7 OemSegment=.6 OemSatelliteEphemeris=.5
files/ilrs: CPF=.4 CPFParser=.7 CPFHeader=.2
files/stk: STKEphemerisFile=.5 STKEphemerisFileParser=.8
files/general: EphemerisSegmentPropagator=.5
propagation/analytical/gnss: GNSSPropagator=.6 ClockCorrectionsProvider SBASPropagator=.6
propagation/analytical/gnss/data: AbstractEphemerisMessage=.6 AbstractNavigationMessage=.6 BeidouAlmanac=.5 BeidouCivilianNavigationMessage=.5 BeidouCivilianType
  BeidouLegacyNavigationMessage=.5 BeidouSatelliteType CivilianNavigationMessage=.5 GalileoNavigationMessage=.5 GLONASSEphemeris=.6 GLONASSFdmaNavigationMessage=.5
  GNSSClockElements=.6 GNSSConstants GNSSOrbitalElements=.4 GPSAlmanac=.5 GPSCivilianNavigationMessage=.5 GPSLegacyNavigationMessage=.5 LegacyNavigationMessage=.5
  NavICL1NvNavigationMessage=.5 NavICLegacyNavigationMessage=.5 QZSSCivilianNavigationMessage=.5 QZSSLegacyNavigationMessage=.5 SBASNavigationMessage=.5 SBASOrbitalElements=.6
propagation/numerical: GLONASSNumericalPropagator=.7
files/rinex/navigation: RinexNavigationParser=.6 RinexNavigation=.3 RinexNavigationHeader=.2 SbasId=.5
files/rinex/navigation/parsers/ephemeris: AbstractEphemerisParser AbstractNavigationParser BeidouCnv123Parser BeidouD1D2Parser CivilianLevel1NavigationParser
  CivilianLevel2NavigationParser GalileoParser GlonassFdmaParser GPSCnavParser GPSLnavParser LegacyNavigationParser NavICL1NvParser NavICLnavParser QzssCnavParser QzssLnavParser SbasParser
gnss: YUMAParser=.9 SEMParser=.9 PredefinedObservationType
gnss/antenna: AntexLoader Antenna FrequencyPattern OneDVariation TwoDVariation PhaseCenterVariationFunction ReceiverAntenna SatelliteAntenna SatelliteType
files/rinex: HatanakaCompressFilter AppliedDCBS AppliedPCVS
files/rinex/observation: RinexObservationParser RinexObservation=.4 RinexObservationHeader=.4 ObservationData ObservationDataSet ObservationLabel PhaseShiftCorrection ScaleFactorCorrection
  GlonassSatelliteChannel
files/rinex/clock: RinexClockParser=.9 RinexClock=.5 RinexClockHeader=.4 ClockDataLine ClockDataType ClockLabel Receiver ReferenceClock
files/rinex/utils: ParsingUtils=.8
files/sinex: SinexParser=.8 Sinex=.7 AbstractSinexParser=.7 SinexParseInfo=.8 SinexBiasParser SinexBiasParseInfo SinexBias BiasDescription BiasDescriptionPredicate BiasSolutionPredicate
  EopPredicate PsdPredicate SingleLineBlockPredicate StationPredicate Station=.7 ParseInfo=.7 LineParser BlockParser VersionParser FooterParser IgnoredBlockParser IgnoredBlockContentPredicate
  AntennaKey DifferentialSignalBias ObservableSpecificSignalBias SatelliteDifferentialSignalBias SatelliteObservableSpecificSignalBias StationDifferentialSignalBias
  StationObservableSpecificSignalBias SinexEopEntry=.7
estimation/measurements/gnss: AbstractDualFrequencyCombination GeometryFreeCombination IonosphereFreeCombination MelbourneWubbenaCombination NarrowLaneCombination WideLaneCombination
  CombinedObservationData CombinedObservationDataSet=.5 CombinationType
time: GNSSDate=.7 GLONASSDate=.7 GLONASSScale
control/heuristics/lambert: LambertSolver=.9 HouseholderParameters LambertPathType LambertSolution LambertBoundaryConditions LambertBoundaryVelocities
"""

root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path.home() / "Documents/orekit") / "src/main/java/org/orekit"


def code(path):
    text = re.sub(r"/\*.*?\*/", "", path.read_text(errors="replace"), flags=re.S)
    return sum(1 for l in map(str.strip, text.splitlines()) if l and not l.startswith(("//", "import ", "package ")))


size = {str(p.relative_to(root))[:-5]: code(p) for p in root.rglob("*.java")}
done = {}
for package, classes in re.findall(r"^(\S+):((?:.|\n(?!\S+:))*)", PORTED, flags=re.M):
    for item in classes.split():
        name, _, share = item.partition("=")
        key = f"{package}/{name}"
        if key not in size: sys.exit(f"no such class: {key}")
        done[key] = size[key] * float(share or 1)

total, ported = collections.Counter(), collections.Counter()
for key, n in size.items():
    if "/" not in key: continue
    kind = "/".join(key.split("/")[:-1][:2])
    total[kind] += n
    ported[kind] += done.get(key, 0)
for kind, n in sorted(total.items(), key=lambda x: -ported[x[0]]):
    if ported[kind]: print(f"{ported[kind]:8.0f} of {n:6} lines  {ported[kind] / n:4.0%}  {kind}")
field = sum(n for k, n in size.items() if k.split("/")[-1].startswith("Field"))
everything, have = sum(size.values()), sum(done.values())
print(f"\n{have:.0f} of {everything} lines of Orekit: {have / everything:.1%}")
print(f"without the {field} lines of Field* classes, which repeat the others with derivatives: {have / (everything - field):.1%}")
