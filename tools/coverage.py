"""How much of Orekit the port covers: `uv run python tools/coverage.py [orekit checkout]`.

Counts Java code lines (no comments, blanks or imports) of the classes whose results the port reproduces. A number after
a class is an estimate, by hand, of the share of it that is ported; the rest counts in full. Update when merging a piece.
For the packages in "Java code without results" of docs/PORTING.md it is the share of lines that the comparisons run there.
"""
import collections, pathlib, re, sys

PORTED = """
time: AbstractTimeInterpolator=.8 TimeStampedDoubleHermiteInterpolator AbsoluteDate=.4 DateComponents=.5 DateTimeComponents=.4 TimeComponents=.4 TimeOffset=.7 TAIScale TTScale TDBScale TCGScale TCBScale GPSScale GalileoScale BDTScale GMSTScale UTCScale=.7 UT1Scale
  UTCTAIOffset TAIUTCDatFilesLoader ConstantOffsetTimeScale OffsetModel UTCTAIHistoryFilesLoader UTCTAIBulletinAFilesLoader AGILeapSecondFilesLoader UtcTaiOffsetLoader LazyLoadedTimeScales=.8 CcsdsSegmentedTimeCode CcsdsUnsegmentedTimeCode AbstractCcsdsTimeCode
frames: CIRFProvider TIRFProvider ITRFProvider TEMEProvider TODProvider MODProvider GTODProvider EME2000Provider VEISProvider EclipticProvider EOPHistory=.8 EOPEntry PoleCorrection
  RapidDataAndPredictionColumnsLoader=.7 LazyLoadedEop=.9 LazyLoadedFrames=.8 StaticTransform=.6 KinematicTransform=.6 Transform=.9 OriginTransformProvider=.9 LOFType LOF=.9 HelmertTransformation ITRFVersion ITRFVersionLoader EopC04FilesLoader=.9 BulletinAFilesLoader BulletinBFilesLoader EopXmlLoader EopCsvFilesLoader EOPOrigin TopocentricFrame=.9 TopocentricTransformProvider=.9
  Frame=.8 OrphanFrame UpdatableFrame FixedTransformProvider=.9 AngularTransformProvider=.9 CachedTransformProvider=.7 PeerCache=.9 LocalOrbitalFrame TwoBodiesBaryFrame TwoBodiesBaryTransformProvider=.9 VersionedITRF VersionedITRFProvider=.9 TransformProvider=.5 TransformProviderUtils=.5 Predefined=.6 AbstractFrames=.5 FactoryManagedFrame
  FieldStaticTransform=.9 FieldKinematicTransform=.9 FieldTransform=.9 FieldTransformGenerator
  L1TransformProvider=.9 L2TransformProvider=.9 CR3BPRotatingTransformProvider=.9 CR3BPRotatingFrame LocalMagneticFieldFrame=.8 InterpolatingTransformProvider=.9 ShiftingTransformProvider=.9 TransformGenerator L1Frame L2Frame
utils: MultipleShooting AbstractMultipleShooting=.95 LagrangianPoints FrameAdapter InterpolationTableLoader IERSConventions=.85 LoveNumbers PVCoordinates=.55 TimeStampedPVCoordinatesHermiteInterpolator=.8 TimeStampedAngularCoordinatesHermiteInterpolator=.85 AbsolutePVCoordinatesHermiteInterpolator=.75 SortedListTrimmer=.9 OccultationEngine TrackingCoordinates AngularCoordinates=.8 WaypointPVBuilder=.8 AggregatedPVCoordinatesProvider=.55 SecularAndHarmonic=.95 GenericTimeStampedCache=.85 MultipleShooter AbsolutePVCoordinates=.5
data: PoissonSeries PoissonSeriesParser SeriesTerm PolynomialNutation PolynomialParser FundamentalNutationArguments BodiesElements DelaunayArguments UnixCompressFilter GzipFilter FiltersManager DirectoryCrawler ZipJarCrawler=.7 AbstractListCrawler=.9 FilesListCrawler DataProvidersManager=.9 TruncatingFilter DataContext=.5 LazyLoadedDataContext CompositeDataContext ExceptionalDataContext
bodies: JPLEphemeridesLoader=.95 LazyLoadedCelestialBodies=.8 PosVelChebyshev OneAxisEllipsoid=.8 GeodeticPoint=.7 FieldGeodeticPoint=.9 PredefinedIAUPoles=.9 IAUPole JPLCelestialBody=.9 JPLInertialTransformProvider=.9 JPLRotatingTransformProvider=.9
  CR3BPSystem CR3BPFactory Ellipsoid=.9 Ellipse FieldEllipse Loxodrome LoxodromeArc AnalyticalLunarPositionProvider=.5 AbstractAnalyticalPositionProvider=.5 AnalyticalSolarPositionProvider=.5 JPLLibration
orbits: Orbit=.9 CartesianOrbit=.95 KeplerianOrbit=.95 CircularOrbit=.95 EquinoctialOrbit=.95 OrbitHermiteInterpolator=.9 KeplerianAnomalyUtility KeplerianMotionCartesianUtility
  CircularLatitudeArgumentUtility=.95 EquinoctialLongitudeArgumentUtility=.95 WalkerConstellation=.85 WalkerConstellationSlot=.9
models/earth/tessellation: AlongTrackAiming ConstantAzimuthAiming Direction DivertedSingularityAiming EllipsoidTessellator HalfTrackSampler HalfTrackSpanHandler InsidePointFinder Mesh Tile TileAiming
orbits/cr3bp: CR3BPDifferentialCorrection=.85 HaloOrbit=.4 LibrationOrbit LibrationOrbitFamily LibrationOrbitType LyapunovOrbit=.25 RichardsonExpansion=.95
propagation/numerical/cr3bp: CR3BPConstants CR3BPForceModel CR3BPMultipleShooter=.9 STMEquations
propagation/integration: AbstractIntegratedPropagator=.95 IntegratedEphemeris=.95 CombinedDerivatives
utils: TimeSpanMap=.95
utils/drivers: BaseParameterDriver=.95 ParameterDriver=.95 DateDriver ParameterDriversList BaseParameterDriversSequence BaseParameterDriversSequenceBuilder ParameterDriversSequence ParameterDriversSequenceBuilder BaseParameterDriversProvider=.8 ParameterDriversProvider
utils/units: Unit=.85 Lexer=.95 Parser PowerTerm PrefixedUnit Prefix Token TokenType UnitsCache UnitsConverter=.85
propagation/numerical: NumericalPropagator=.95 NumericalTimeDerivativesEquations=.95 SwitchEventHandler=.95 AbstractStateTransitionMatrixGenerator=.9 StateTransitionMatrixGenerator ExtendedStateTransitionMatrixGenerator EpochDerivativesEquations=.95 IntegrableJacobianColumnGenerator
  NumericalPropagationHarvester NumericalGradientConverter
propagation: AbstractMatricesHarvester FieldAbstractPropagator=.9 FieldBoundedPropagator FieldAdditionalDataProvider FieldAbstractStateModifier=.8 SpacecraftStateInterpolator=.8 FieldSpacecraftState=.95 FieldSpacecraftStateInterpolator=.85
propagation/covariance: StateCovariance FieldStateCovariance=.95 AbstractStateCovarianceInterpolator=.9 StateCovarianceBlender StateCovarianceKeplerianHermiteInterpolator=.85 LinearKeplerianCovarianceMapper LinearKeplerianCovarianceHandler=.55 StateCovarianceMatrixProvider=.95
propagation/analytical: Ephemeris=.7 AggregateBoundedPropagator=.8 AdapterPropagator=.85 J2DifferentialEffect=.8 KeplerianPropagator=.95 BrouwerLyddanePropagator=.9 EcksteinHechlerPropagator=.9 AbstractAnalyticalPropagator=.95 AbstractAnalyticalMatricesHarvester=.95 AbstractAnalyticalGradientConverter BrouwerLyddaneGradientConverter BrouwerLyddaneHarvester EcksteinHechlerGradientConverter EcksteinHechlerHarvester KeplerianGradientConverter KeplerianHarvester FieldBrouwerLyddanePropagator=.85 FieldEcksteinHechlerPropagator=.85 FieldKeplerianPropagator=.85 FieldEphemeris=.75 FieldAbstractAnalyticalPropagator=.95
propagation/analytical/tle: TLE=.85 TLEPropagator=.95 SGP4=.95 SDP4 DeepSDP4=.95 TLEConstants ParseUtils=.95 TLEHarvester TLEGradientConverter FieldSGP4 FieldSDP4 FieldDeepSDP4=.95 FieldTLEPropagator=.95 FieldTLE=.85
attitudes: AttitudeInterpolator=.85 FrameAlignedProvider=.85 LofOffset NadirPointing BodyCenterPointing GroundPointing=.9 TargetPointing=.8 YawCompensation YawSteering SpinStabilized FixedRate=.9
  CelestialBodyPointed AlignedAndConstrained=.95 PredefinedTarget GroundPointTarget LofOffsetPointing TorqueFree=.95 Inertia=.6 InertiaAxis TabulatedProvider=.95 TabulatedLofOffset=.9 AttitudeProviderModifier=.9
  AggregateBoundedAttitudeProvider=.75 AttitudesSequence=.9 AttitudesSwitcher=.9 AbstractSwitchingAttitudeProvider=.9 FixedFrameBuilder
attitudes/transitions/models: AbstractFixedDurationTransitionModel=.95 FixedDurationTransitionModel TanyginTransitionModel=.9
estimation/measurements: MultiplexedMeasurement=.8 Range=.8 RangeRate=.8 AngularAzEl=.8 AngularRaDec=.8 AngularMeasurement=.5 AbstractRangeRelatedMeasurement=.4 GroundStation=.7 EarthBasedStation=.7 PositionMeasurement=.7 PVMeasurement=.8 TurnAroundRange=.8 BistaticRange=.8 BistaticRangeRate=.8 TDOA=.8 FDOA=.8 InterSatellitesRange=.8 AbstractParticipant=.9 Observer=.4 ObservableSatellite=.8 ObserverSatellite=.4
estimation/measurements/model: OneLeggedRangeRateModel=.8 TwoLeggedRangeRateModel=.8 TopocentricAzElModel=.8 RaDecModel=.8 AbstractAngularMeasurementModel=.8
estimation/measurements/generation: Generator=.9 AbstractScheduler=.8 ContinuousScheduler EventBasedScheduler=.9 MultiplexedMeasurementBuilder=.9 SignSemantic GatheringSubscriber AbstractMeasurementBuilder=.7 AbstractSignalBasedBuilder=.5 AbstractBireceiverBuilder=.7 AbstractBistaticBuilder=.7
  AngularAzElBuilder=.8 AngularRaDecBuilder=.8 BistaticRangeBuilder=.8 BistaticRangeRateBuilder=.8 FDOABuilder=.8 InterSatellitesOneWayRangeRateBuilder=.8 InterSatellitesPhaseBuilder=.8 InterSatellitesRangeBuilder=.8 OneWayGNSSPhaseBuilder=.8 OneWayGNSSRangeBuilder=.8
  OneWayGNSSRangeRateBuilder=.8 PositionBuilder=.8 PVBuilder=.8 RangeBuilder=.8 RangeRateBuilder=.8 TDOABuilder=.8 TurnAroundRangeBuilder=.8
time: FixedStepSelector BurstSelector
signal: AbstractSignalTravelTime=.9 AdjustableEmitterSignalTimer=.9 AdjustableReceiverSignalTimer=.9 DifferencesOfSignalArrival SignalEmissionCondition SignalReceptionCondition SignalTravelTimeModel=.9 TwoLeggedSignalTimer
  FieldAbstractSignalTravelTime=.8 FieldAdjustableEmitterSignalTimer=.9 FieldAdjustableReceiverSignalTimer=.85 FieldSignalEmissionCondition=.1 FieldSignalReceptionCondition=.1
propagation: PropagatorsParallelizer=.9 AbstractPropagator=.95 AdditionalDataProvider AbstractStateModifier=.8 SpacecraftState=.8
propagation/sampling: MultisatStepNormalizer=.9 MultiSatStepHandler=.5 StepHandlerMultiplexer OrekitStepNormalizer=.95 PropagationStepRecorder=.8
estimation/leastsquares: BatchLSEstimator=.6 AbstractBatchLSModel=.8 BatchLSModel=.8 DSSTBatchLSModel=.9 MeasurementHandler=.7
estimation/measurements/modifiers: Bias OutlierFilter DynamicOutlierFilter BaseRangeTroposphericDelayModifier=.8 RangeTroposphericDelayModifier BaseRangeRateTroposphericDelayModifier=.8 RangeRateTroposphericDelayModifier AngularRadioRefractionModifier RangeModifierUtil=.8 RangeRateModifierUtil=.8
  AberrationModifier=.7 MeasurementNoise ParallacticRefractionModifier AbstractRelativisticClockModifier AbstractRelativisticClockOnBoardRangeRateModifier AbstractRelativisticJ2ClockModifier AbstractShapiroBaseModifier AbstractShapiroPhaseModifier
  AbstractShapiroRangeModifier AngularIonosphericDelayModifier BaseOneWayGNSSRangeIonosphericDelayModifier=.8 BaseRangeIonosphericDelayModifier=.8 BaseRangeRateIonosphericDelayModifier=.8 BistaticModifierUtil=.8
  BistaticRangeIonosphericDelayModifier BistaticRangeRateIonosphericDelayModifier BistaticRangeRateTroposphericDelayModifier BistaticRangeTroposphericDelayModifier ModifierGradientConverter=.8
  OnBoardAntennaInterSatellitesPhaseModifier OnBoardAntennaInterSatellitesRangeModifier OnBoardAntennaOneWayGNSSPhaseModifier OnBoardAntennaOneWayGNSSRangeModifier OnBoardAntennaTurnAroundRangeModifier
  OneWayGNSSRangeIonosphericDelayModifier OneWayGNSSRangeModifierUtil=.8 PhaseCentersGroundReceiverBaseModifier PhaseCentersInterSatellitesBaseModifier PhaseCentersOffsetComputer
  PhaseCentersOneWayGNSSBaseModifier PhaseCentersPhaseModifier PhaseCentersRangeModifier PhaseIonosphericDelayModifier=.8 PhaseTroposphericDelayModifier=.8 RangeIonosphericDelayModifier
  RangeRateIonosphericDelayModifier RelativisticClockInterSatellitesOneWayRangeRateModifier RelativisticClockInterSatellitesPhaseModifier RelativisticClockInterSatellitesRangeModifier
  RelativisticClockOneWayGNSSPhaseModifier RelativisticClockOneWayGNSSRangeModifier RelativisticClockOneWayGNSSRangeRateModifier RelativisticClockPhaseModifier RelativisticClockRangeModifier
  RelativisticClockRangeRateModifier RelativisticJ2ClockInterSatellitesPhaseModifier RelativisticJ2ClockInterSatellitesRangeModifier RelativisticJ2ClockOneWayGNSSPhaseModifier
  RelativisticJ2ClockOneWayGNSSRangeModifier RelativisticJ2ClockPhaseModifier RelativisticJ2ClockRangeModifier ShapiroBistaticRangeModifier ShapiroInterSatellitePhaseModifier
  ShapiroInterSatelliteRangeModifier ShapiroModel=.7 ShapiroOneWayGNSSPhaseModifier ShapiroOneWayGNSSRangeModifier ShapiroPhaseModifier ShapiroRangeModifier TDOAIonosphericDelayModifier=.8
  TDOAModifierUtil=.8 TDOATroposphericDelayModifier=.8 TurnAroundRangeIonosphericDelayModifier=.8 TurnAroundRangeTroposphericDelayModifier=.8
estimation/sequential: KalmanEstimator=.8 UnscentedKalmanEstimator=.8 UnscentedKalmanEstimatorBuilder=.6 UnscentedKalmanModel=.8 AbstractKalmanEstimator=.6 KalmanModel=.8 AbstractKalmanEstimationCommon=.6 KalmanEstimatorUtil=.6 KalmanEstimatorBuilder=.6 ConstantProcessNoise UnivariateProcessNoise SemiAnalyticalKalmanEstimator SemiAnalyticalKalmanEstimatorBuilder=.6 SemiAnalyticalKalmanModel=.7 SemiAnalyticalUnscentedKalmanEstimator SemiAnalyticalUnscentedKalmanEstimatorBuilder=.6 SemiAnalyticalUnscentedKalmanModel=.7 SemiAnalyticalMeasurementHandler MeasurementDecorator RtsSmoother=.8 PhysicalEstimatedState
ssa/collision/shorttermencounter/probability/twod: Alfano2005 AbstractAlfriend1999 Alfriend1999 Alfriend1999Max Chan1997 Laas2015 Patera2005 ShortTermEncounter2DDefinition=.9 FieldShortTermEncounter2DDefinition=.95 ShortTermEncounter2DPOCMethodType
  AbstractShortTermEncounter2DPOCMethod=.9 AbstractShortTermEncounter1DNumerical2DPOCMethod=.9
frames/encounter: DefaultEncounterLOF ValsecchiEncounterFrame EncounterLOF=.9 EncounterLOFType
ssa/metrics: ProbabilityOfCollision FieldProbabilityOfCollision
estimation/iod: IodGibbs=.8 IodHerrickGibbs=.6 IodLaplace=.8 IodGauss=.8 IodGooding=.7 ConstantRangeGuess GaussRangeGuess GoodingDefaultRangeGuess ProjectionRangeGuess CommonPerpendicularRangeGuess SmallValueRangeGuess
propagation/semianalytical/dsst: DSSTPropagator=.9 DSSTHarvester DSSTStateTransitionMatrixGenerator=.95 DSSTIntegrableJacobianColumnGenerator DSSTGradientConverter
propagation/semianalytical/dsst/forces: DSSTZonal DSSTZonalContext DSSTTesseral DSSTTesseralContext DSSTThirdBody=.95 DSSTThirdBodyDynamicContext=.95 DSSTThirdBodyStaticContext DSSTGravityContext
  AbstractGaussianContribution AbstractGaussianContributionContext DSSTAtmosphericDrag=.85 DSSTSolarRadiationPressure=.8
  DSSTJ2SquaredClosedForm DSSTJ2SquaredClosedFormContext ZeisModel DSSTNewtonianAttraction DSSTNewtonianAttractionContext ForceModelContext
propagation/semianalytical/dsst/utilities: AuxiliaryElements=.9 CjSjCoefficient CoefficientsFactory=.9 GHmsjPolynomials GHIJjsPolynomials LnsCoefficients ShortPeriodicsInterpolatedCoefficient=.95 AbstractInterpolationGrid FixedNumberInterpolationGrid GammaMnsFunction JacobiPolynomials=.95 NewcombOperators UpperBounds=.95
propagation/semianalytical/dsst/utilities/hansen: HansenTesseralLinear HansenThirdBodyLinear=.95 HansenUtilities HansenZonalLinear
propagation/analytical/tle/generation: FixedPointTleGenerationAlgorithm TleGenerationUtil TleGenerationAlgorithm=.95
propagation/conversion/osc2mean: TLETheory=.65 DSSTTheory FixedPointConverter=.9 LeastSquaresConverter=.8 BrouwerLyddaneTheory EcksteinHechlerTheory
propagation/conversion: NumericalPropagatorBuilder=.85 AbstractPropagatorConverter=.95 FiniteDifferencePropagatorConverter=.95 JacobianPropagatorConverter=.9 AbstractPropagatorBuilder=.9 AbstractAnalyticalPropagatorBuilder=.85
  KeplerianPropagatorBuilder BrouwerLyddanePropagatorBuilder EcksteinHechlerPropagatorBuilder TLEPropagatorBuilder DSSTPropagatorBuilder=.9 AbstractIntegratedPropagatorBuilder EphemerisPropagatorBuilder=.7 AbstractIntegratorBuilder
  AbstractFixedSingleStepIntegratorBuilder AbstractVariableStepIntegratorBuilder ExplicitRungeKuttaIntegratorBuilder=.5 EulerIntegratorBuilder MidpointIntegratorBuilder ClassicalRungeKuttaIntegratorBuilder GillIntegratorBuilder
  ThreeEighthesIntegratorBuilder LutherIntegratorBuilder HighamHall54IntegratorBuilder=.6 DormandPrince54IntegratorBuilder=.6 DormandPrince853IntegratorBuilder GraggBulirschStoerIntegratorBuilder=.6 AdamsBashforthIntegratorBuilder=.55 AdamsMoultonIntegratorBuilder=.65
orbits: AbstractOrbitalStateFactory=.95 AbstractOrbitFactory CartesianOrbitFactory KeplerianOrbitFactory CircularOrbitFactory EquinoctialOrbitFactory
propagation: CartesianToleranceProvider=.85 ToleranceProvider=.95
propagation/numerical: GLONASSNumericalPropagatorBuilder=.85
propagation/analytical/gnss: SBASPropagatorBuilder GLONASSAnalyticalPropagatorBuilder
forces/maneuvers: Maneuver=.9 ConstantThrustManeuver=.35 ImpulseManeuver=.95 AbstractImpulseManeuver ImpulseProvider FieldImpulseProvider=.2 FieldImpulseManeuver=.7 Control3DVectorCostType SmallManeuverAnalyticalModel=.9
forces/maneuvers/jacobians: TriggerDate=.95 MassDepletionDelay MedianDate Duration
forces/maneuvers/propulsion: BasicConstantThrustPropulsionModel=.7 AbstractConstantThrustPropulsionModel=.55 PolynomialThrustSegment ProfileThrustPropulsionModel=.65 ScaledConstantThrustPropulsionModel=.7 SphericalConstantThrustPropulsionModel=.65
  ThrustPropulsionModel=.7
forces/empirical: AbstractParametricAcceleration HarmonicAccelerationModel ParametricAcceleration PolynomialAccelerationModel TimeSpanParametricAcceleration=.95
forces/maneuvers/trigger: DateBasedManeuverTriggers=.75 AbstractManeuverTriggers=.8 IntervalEventTrigger ManeuverTriggerDetector StartStopEventsTrigger=.9 TimeIntervalsManeuverTrigger=.9
propagation/events: EventState FieldAbstractDetector=.85 FieldAbstractGeographicalDetector FieldAbstractTopocentricDetector=.8 FieldAltitudeDetector=.7 FieldAngularSeparationDetector=.75 FieldApsideDetector=.4 FieldBetaAngleDetector=.6 FieldBooleanDetector=.9 FieldCylindricalShadowEclipseDetector=.8 FieldDateDetector=.8 FieldDetectorModifier=.9 FieldEclipseDetector=.7 FieldElevationDetector=.75 FieldElevationExtremumDetector=.8 FieldEnablingPredicate=.1 FieldEventDetectionSettings=.65 FieldEventDetector=.95 FieldEventEnablingPredicateFilter=.95 FieldEventShifter=.85 FieldEventSlopeFilter=.9 FieldEventState=.95 FieldEventsLogger=.9 FieldExtremumAngularSeparationDetector=.65 FieldExtremumApproachDetector=.7 FieldGroundAtNightDetector=.8 FieldLatitudeCrossingDetector=.65 FieldLatitudeExtremumDetector=.8 FieldLatitudeRangeCrossingDetector=.65 FieldLongitudeCrossingDetector=.75 FieldLongitudeExtremumDetector=.8 FieldLongitudeRangeCrossingDetector=.65 FieldNegateDetector=.85 FieldNodeDetector=.25 FieldParameterDrivenDateIntervalDetector=.6 FieldPlaneCrossingDetector=.65 FieldRelativeDistanceDetector=.9 FieldSingleDateDetector=.6 FieldTimeIntervalDetector=.8
  EventsLogger=.9 ExtremumAngularSeparationDetector=.6 AbstractDetector=.9 AbstractGeographicalDetector AbstractTopocentricDetector=.8 AlignmentDetector=.75 AltitudeDetector=.9 AngularSeparationDetector=.8
  AngularSeparationFromSatelliteDetector=.8 ApsideDetector=.4 BetaAngleDetector=.65 BooleanDetector=.9 CylindricalShadowEclipseDetector=.9 DateDetector=.9 DetectorModifier=.9 EclipseDetector=.8
  ElevationDetector=.9 ElevationExtremumDetector EnablingPredicate=.1 EventDetectionSettings=.75 EventEnablingPredicateFilter=.95 EventShifter=.95 EventSlopeFilter=.9 ExtremumApproachDetector=.9
  FilterType=.9 GroundAtNightDetector=.9 GroundFieldOfViewDetector=.8 InterSatDirectViewDetector=.8 LatitudeCrossingDetector=.9 LatitudeExtremumDetector=.8 LatitudeRangeCrossingDetector=.85
  LongitudeCrossingDetector=.95 LongitudeExtremumDetector=.8 LongitudeRangeCrossingDetector=.8 NegateDetector NodeDetector=.95 PlaneCrossingDetector=.75 PositionAngleDetector=.9
  RelativeDistanceDetector=.9 SingleDateDetector=.75 TimeIntervalDetector=.9 Transformer VisibilityTrigger FieldOfViewDetector=.75 MagneticFieldDetector=.75 GeographicZoneDetector=.8 FootprintOverlapDetector=.95 ParameterDrivenDateIntervalDetector
propagation/events/functions: AbstractElevationCrossingFunction AbstractGeodeticEventFunction AbstractGeodeticExtremumEventFunction AbstractTopocentricEventFunction AltitudeEventFunction
  ApsideEventFunction BooleanEventFunction ElevationExtremumEventFunction ElevationValueCrossingFunction EventFunctionModifier=.85 GroundAtNightEventFunction LatitudeExtremumEventFunction
  LatitudeValueCrossingFunction LongitudeExtremumEventFunction LongitudeValueCrossingFunction=.85 MaskedElevationEventFunction NegateEventFunction NodeEventFunction
  PenumbraEventFunction PlaneCrossingFunction=.75 ShiftedEventFunction=.9 SingleDateEventFunction=.75 TimeIntervalEventFunction UmbraEventFunction
propagation/events/intervals: FieldAdaptableInterval FieldPeriodBasedAdaptableInterval PeriodBasedAdaptableInterval AdaptableInterval=.8 ApsideDetectionAdaptableIntervalFactory DateDetectionAdaptableIntervalFactory=.9 ElevationDetectionAdaptableIntervalFactory
propagation/sampling:  FieldOrekitStepHandler FieldOrekitStepNormalizer=.9 FieldPropagationStepRecorder=.8 FieldStepHandlerMultiplexer=.9
propagation/events/handlers: FieldEventHandler=.65 FieldContinueOnEvent=.65 FieldStopOnEvent=.65 FieldStopOnIncreasing=.65 FieldStopOnDecreasing=.65 EventMultipleHandler=.45 RecordAndContinue=.75 ContinueOnEvent StopOnDecreasing StopOnEvent StopOnIncreasing
geometry/fov: AbstractFieldOfView=.5 CircularFieldOfView=.9 PolygonalFieldOfView SmoothFieldOfView=.9 EllipticalFieldOfView=.9 DoubleDihedraFieldOfView
forces: ForceModel BoxAndSolarArraySpacecraft=.95 Panel FixedPanel PointingPanel=.95 SlewingPanel
forces/gravity: HolmesFeatherstoneAttractionModel=.95 ThirdBodyAttraction ThirdBodyAttractionEpoch AbstractBodyAttraction=.9 NewtonianAttraction Relativity LenseThirringRelativity DeSitterRelativity=.8 J2OnlyPerturbation=.75 SolidTides=.7 SolidTidesField=.95
  OceanTides=.6 OceanTidesField=.9 SingleBodyAbsoluteAttraction SingleBodyRelativeAttraction
forces/gravity/potential: ICGEMFormatReader SHMFormatReader Normalizer=.55 Unnormalizer=.8 GRGSFormatReader EGMFormatReader SHAFormatReader=.9 FESCnmSnmReader FESCHatEpsilonReader AstronomicalAmplitudeReader=.9 OceanTidesWave OceanTidesReader LazyLoadedGravityFields=.9 PotentialCoefficientsReader=.85
  OceanLoadDeformationCoefficients=.8 PiecewisePart PiecewiseSphericalHarmonics=.8 TimeDependentHarmonic SecularTrendSphericalHarmonics=.9 ConstantSphericalHarmonics=.9
forces/drag: DragForce IsotropicDrag=.9 IsotropicDragBuilder AbstractDragForceModel=.95 TimeSpanDragForce=.95
forces/radiation: SolarRadiationPressure=.95 IsotropicRadiationSingleCoefficient AbstractRadiationForceModel=.75 ConicallyShadowedLightFluxModel=.95 CylindricallyShadowedLightFluxModel=.9 AbstractSolarLightFluxModel
  AbstractLightFluxModel=.75 RadiationPressureModel=.9 KnockeRediffusedForceModel=.95 ECOM2 IsotropicRadiationClassicalConvention IsotropicRadiationCNES95Convention
forces/inertia: InertialForces=.9
models/earth: LazyLoadedGeoMagneticFields Geoid=.9 GeoMagneticElements GeoMagneticField GeoMagneticFieldFactory=.3 GeoMagneticModelParser EarthStandardAtmosphereRefraction ITURP834AtmosphericRefraction ReferenceEllipsoid=.6
models/earth/troposphere/iturp834: AbstractGrid ConstantGrid FieldGridCell GridCell Gravity ITURP834MappingFunction ITURP834PathDelay ITURP834WeatherParametersProvider SeasonalGrid
models/earth/troposphere: AskneNordiusModel FixedTroposphericDelay AbstractChaoMappingFunction AbstractVienna AzimuthalGradientCoefficients CanonicalSaastamoinenModel ChaoMappingFunction GlobalMappingFunctionModel FieldTroposphericDelay FieldAzimuthalGradientCoefficients FieldViennaACoefficients
  MariniMurray MendesPavlisModel ModifiedHopfieldModel ModifiedSaastamoinenModel NiellMappingFunctionModel RevisedChaoMappingFunction TroposphericDelay=.7
  TroposphericModelUtils=.9 ViennaACoefficients ViennaModelCoefficientsLoader ViennaModelType ViennaOne ViennaThree EstimatedModel TimeSpanEstimatedModel=.9 ConstantViennaAProvider ConstantAzimuthalGradientProvider ConstantTroposphericModel DummyMappingFunction
  AzimuthalGradientProvider TroposphereMappingFunction TroposphericModel ViennaAProvider
models/earth/ionosphere: SsrVtecIonosphericModel KlobucharIonoCoefficientsLoader=.8 GlobalIonosphereMapModel=.9 AbstractIonosphericModel EstimatedIonosphericModel IonosphericModel KlobucharIonoModel SingleLayerModelMappingFunction IonosphericMappingFunction
models/earth/ionosphere/nequick: CCIRLoader FourierTimeSeries ModipGrid NeQuickGalileo NeQuickItu NeQuickModel NeQuickParameters Ray Segment FieldFourierTimeSeries FieldNeQuickParameters FieldRay FieldSegment
models/earth/weather/water: CIPM2007 NbsNrcSteamTable Wang1988 WaterVaporPressureProvider
models/earth/weather: ConstantPressureTemperatureHumidityProvider FieldCellInterpolator FieldEvaluatedGridEntry FieldPressureTemperature FieldPressureTemperatureHumidity
  HeightDependentPressureTemperatureHumidityConverter PressureTemperature PressureTemperatureHumidity PressureTemperatureHumidityProvider AbstractGlobalPressureTemperature CellInterpolator EvaluatedGridEntry GlobalPressureTemperature2 GlobalPressureTemperature2w GlobalPressureTemperature3
  GlobalPressureTemperature=.6 GptNParser GridEntry Grid SeasonalModel SeasonalModelType
models/earth/displacement: OceanLoadingCoefficientsBlqParser OceanLoadingCoefficients OceanLoading TidalDisplacement Tide PostSeismicDeformation PsdCorrection TectonicsDisplacement
models/earth/atmosphere: NRLMSISE00=.9 HarrisPriester AbstractSunInfluencedAtmosphere AbstractJacchiaBowmanModel DTM2000 JB2006 JB2008 SimpleExponentialAtmosphere
models/earth/atmosphere/data: DtcDataLoader SOLFSMYDataLoader JB2008SpaceEnvironmentData=.8 CssiSpaceWeatherData CssiSpaceWeatherDataLoader AbstractSolarActivityData=.5 MarshallSolarActivityFutureEstimation MarshallSolarActivityFutureEstimationLoader
files/sp3: SP3Writer SP3=.4 SP3Parser=.8 SP3Header=.4 SP3Coordinate SP3Ephemeris SP3Segment SP3CoordinateHermiteInterpolator SP3Utils
files/ccsds/ndm/odm/oem: Oem=.4 OemParser=.9 OemWriter=.8 OemData=.6 OemMetadata=.8 OemMetadataKey=.7 OemSegment=.8 OemSatelliteEphemeris=.7 StreamingOemWriter EphemerisOemWriter
files/ccsds/definitions: BodyFacade=.8 CelestialBodyFrame=.9 CenterName=.9 FrameFacade=.9 ModifiedFrame OrekitCcsdsFrameMapper OrbitRelativeFrame=.9 SpacecraftBodyFrame=.6 TimeConverter TimeSystem Units=.8 YesNoUnknown=.7
  PocMethodFacade=.4 PocMethodType=.5 OnOff=.5
files/ccsds/section: CommentsContainer=.7 Header=.6 HeaderKey=.7 HeaderProcessingState=.8 KvnStructureKey=.7 KvnStructureProcessingState=.8 Metadata=.5 MetadataKey=.7 Section=.5 Segment=.5
  XmlStructureKey=.7 XmlStructureProcessingState=.8 AbstractWriter=.6
files/ccsds/utils: ContextBinding=.9
files/ccsds/utils/generation: AbstractGenerator=.8 AbstractMessageWriter=.7 KvnGenerator=.8 XmlGenerator=.8
files/ccsds/utils/lexical: KvnLexicalAnalyzer=.8 LexicalAnalyzerSelector=.7 MessageVersionXmlTokenBuilder=.8 ParseToken=.6 RegularXmlTokenBuilder=.8 UserDefinedXmlTokenBuilder=.8
  XmlLexicalAnalyzer=.7
files/ccsds/utils/parsing: AbstractConstituentParser=.5 AbstractMessageParser=.7 ErrorState=.7
files/ccsds/ndm: CommonPhysicalProperties=.4 Ndm=.6 NdmParser=.7 NdmStructureKey=.7 NdmWriter=.7
files/ccsds/ndm/adm: AdmCommonMetadataKey=.7 AdmCommonMetadataWriter=.7 AdmMetadata=.6 AdmMetadataKey=.7 AdmParser=.6 AttitudeEndpoints=.8 AttitudeType=.8 PrecessionFinder SpinFinder
  RotationXmlTokenBuilder=.8
files/ccsds/ndm/adm/aem: AemData=.6 Aem=.4 AemMetadata=.6 AemMetadataKey=.7 AemParser=.9 AemSegment=.8 AemWriter=.6 AttitudeEntry=.7 AttitudeEntryKey=.7 AttitudeWriter
  XmlSubStructureKey=.7 StreamingAemWriter
files/ccsds/ndm/adm/acm: AcmData=.4 AcmDataSubStructureKey=.5 AcmElements Acm=.4 AcmMetadata=.5 AcmMetadataKey=.7 AcmParser=.6 AcmSatelliteEphemeris=.5 AttitudeCovarianceHistory=.5
  AttitudeCovarianceHistoryMetadata=.6 AttitudeCovarianceHistoryMetadataKey=.7 AttitudeCovariance=.6 AttitudeCovarianceType AttitudeDetermination=.6 AttitudeDeterminationKey=.7
  AttitudeDeterminationSensor=.6 AttitudeDeterminationSensorKey=.7 AttitudeElementsType=.8 AttitudeManeuver=.6 AttitudeManeuverKey=.7 AttitudePhysicalProperties=.6
  AttitudePhysicalPropertiesKey=.7 AttitudeStateHistory=.6 AttitudeStateHistoryMetadata=.6 AttitudeStateHistoryMetadataKey=.7 AttitudeState=.6 RateElementsType=.8 AcmMetadataWriter=.8 AcmWriter=.8 AttitudeCovarianceHistoryWriter=.8 AttitudeDeterminationWriter=.8 AttitudeManeuverWriter=.8 AttitudePhysicalPropertiesWriter=.8 AttitudeStateHistoryWriter=.8
files/ccsds/ndm/adm/apm: AngularVelocity=.6 AngularVelocityKey=.7 ApmData=.8 ApmDataSubStructureKey=.7 Apm=.6 ApmParser=.9 ApmQuaternion=.6 ApmQuaternionKey=.7 Euler=.6 EulerKey=.7
  Inertia=.6 InertiaKey=.7 Maneuver=.6 ManeuverKey=.7 SpinStabilized=.6 SpinStabilizedKey=.7 AngularVelocityWriter=.8 ApmQuaternionWriter=.8 ApmWriter=.8 EulerWriter=.8 InertiaWriter=.8 ManeuverWriter=.8 SpinStabilizedWriter=.8
files/ccsds/ndm/cdm: AdditionalCovarianceMetadata=.6 AdditionalCovarianceMetadataKey=.7 AdditionalParameters=.6 AdditionalParametersKey=.7 AdditionalParametersWriter=.8 CdmData=.6
  CdmHeader=.6 CdmHeaderKey=.7 CdmHeaderProcessingState=.8 Cdm=.4 CdmMessageWriter=.7 CdmMetadata=.6 CdmMetadataKey=.7 CdmMetadataWriter=.8 CdmParser=.9 CdmRelativeMetadata=.6
  CdmRelativeMetadataKey=.7 CdmWriter=.7 Maneuvrable=.6 ODParameters=.6 ODParametersKey=.7 ODParametersWriter=.8 RTNCovariance=.5 RTNCovarianceKey=.7 RTNCovarianceWriter=.8
  SigmaEigenvectorsCovariance=.6 SigmaEigenvectorsCovarianceKey=.7 StateVector=.6 StateVectorKey=.7 StateVectorWriter=.8 XmlSubStructureKey=.7 XYZCovariance=.5 XYZCovarianceKey=.7
files/ccsds/ndm/odm: CartesianCovariance=.7 CartesianCovarianceKey=.7 CartesianCovarianceWriter=.8 CommonMetadataKey=.7 CommonMetadataWriter=.8 KeplerianElements=.6 KeplerianElementsKey=.7
  OdmCommonMetadata=.6 OdmMetadata=.6 OdmMetadataKey=.7 OdmParser=.6 SpacecraftParameters=.6 SpacecraftParametersKey=.7 SpacecraftParametersWriter=.8 StateVector=.6 StateVectorKey=.7
  StateVectorWriter=.8 UserDefined=.6 UserDefinedWriter=.8
files/ccsds/ndm/odm/opm: Maneuver=.6 ManeuverKey=.7 ManeuverWriter=.8 OpmData=.6 Opm=.8 OpmParser=.9 OpmWriter=.7 OsculationgKeplerianElementsWriter=.8 XmlSubStructureKey=.7
files/ccsds/ndm/odm/omm: MeanKeplerianElementsWriter=.8 OmmData=.6 Omm=.8 OmmMetadata=.6 OmmMetadataKey=.7 OmmMetadataWriter=.8 OmmParser=.9 OmmTle=.6 OmmTleKey=.7 OmmTleWriter=.8
  OmmWriter=.7 XmlSubStructureKey=.7
files/ccsds/ndm/odm/ocm: ManeuverFieldType=.6 OcmData=.4 OcmDataSubStructureKey=.5 Ocm=.3 OcmMetadata=.5 OcmMetadataKey=.7 OcmParser=.6 OrbitCovariance=.6 OrbitCovarianceHistory=.5
  OrbitCovarianceHistoryMetadata=.6 OrbitCovarianceHistoryMetadataKey=.7 OrbitElementsType=.9 OcmSatelliteEphemeris=.8 OrbitManeuver=.4 OrbitManeuverHistory=.5 OrbitManeuverHistoryMetadata=.6
  OrbitManeuverHistoryMetadataKey=.7 OrbitDetermination=.6 OrbitDeterminationKey=.7 OrbitPhysicalProperties=.6 OrbitPhysicalPropertiesKey=.7 Perturbations=.6 PerturbationsKey=.7 Ordering=.5 TrajectoryState=.8 TrajectoryStateHistory=.9 TrajectoryStateHistoryMetadata=.6 TrajectoryStateHistoryMetadataKey=.7 OcmMetadataWriter=.8 OcmWriter=.8 OrbitCovarianceHistoryWriter=.8 OrbitDeterminationWriter=.8 OrbitManeuverHistoryWriter=.8 OrbitPhysicalPropertiesWriter=.8 PerturbationsWriter=.8 TrajectoryStateHistoryWriter=.8 StreamingOcmWriter EphemerisOcmWriter
files/ccsds/ndm/tdm: IdentityConverter=.5 Observation=.6 ObservationsBlock=.6 ObservationsBlockWriter=.7 ObservationType=.6 TdmDataKey=.7 Tdm=.4 TdmMetadata=.5 TdmMetadataKey=.7
  TdmMetadataWriter=.8 TdmParser=.9 TdmWriter=.7
files/ilrs: CPF=.6 CPFParser=.9 CPFHeader=.4 CRD=.9 CRDConfiguration=.7 CRDHeader=.8 CRDParser=.9 CPFWriter StreamingCpfWriter
files/iirv: IIRVBuilder=.6 IIRVEphemerisFile=.9 IIRVFileWriter IIRVMessage=.7 IIRVParser IIRVSegment=.8 IIRVVector=.8 StreamingIIRVFileWriter
files/iirv/terms: CheckSumTerm CoordinateSystemTerm CrossSectionalAreaTerm DataSourceTerm DayOfYearTerm DragCoefficientTerm IIRVTermUtils MassTerm MessageClassTerm MessageEndConstantTerm MessageIDTerm
  MessageSourceTerm MessageStartConstantTerm MessageTypeTerm OriginatorRoutingIndicatorTerm OriginIdentificationTerm PositionVectorComponentTerm RoutingIndicatorTerm SequenceNumberTerm
  SolarReflectivityCoefficientTerm SpareConstantTerm SupportIdCodeTerm TransferTypeConstantTerm VectorEpochTerm VectorTypeTerm VehicleIdCodeTerm VelocityVectorComponentTerm
files/iirv/terms/base: DoubleValuedIIRVTerm IIRVVectorTerm=.8 LongValuedIIRVTerm StringValuedIIRVTerm ConstantValuedIIRVTerm
files/spice/binary/daf/generic: DAF DAFArray DAFArraySummary DAFConstants DAFFileRecord DAFNameRecord DAFParser DAFSummaryRecord DAFWriter
files/sinex/orbex: Data Description EphemerisDataPredicate FileDescriptionPredicate OrbexHeaderParser Orbex OrbexParseInfo OrbexParser SatIdAndDescriptionPredicate
files/stk: STKEphemerisFile=.8 STKEphemerisFileParser
files/general: EphemerisSegmentPropagator=.8
propagation/analytical/intelsat: IntelsatElevenElements IntelsatElevenElementsPropagator=.9 FieldIntelsatElevenElements FieldIntelsatElevenElementsPropagator=.9
propagation/conversion/averaging: BrouwerLyddaneOrbitalState=.9 EcksteinHechlerOrbitalState=.9 SGP4OrbitalState=.9 DSST6X0OrbitalState=.95
propagation/conversion/averaging/converters: OsculatingToBrouwerLyddaneConverter=.9 OsculatingToEcksteinHechlerConverter=.9 OsculatingToSGP4Converter=.7 OsculatingToDSST6X0Converter=.85
propagation/analytical/gnss: GNSSPropagatorBuilder=.9 GLONASSAnalyticalPropagator=.9 GNSSPropagator=.9 ClockCorrectionsProvider SBASPropagator=.9 GnssHarvester GnssGradientConverter FieldGnssPropagator=.8
propagation/analytical/gnss/data: AbstractEphemerisMessage=.6 AbstractNavigationMessage=.6 BeidouAlmanac=.5 BeidouCivilianNavigationMessage=.5 BeidouCivilianType
  BeidouLegacyNavigationMessage=.5 BeidouSatelliteType CivilianNavigationMessage=.5 GalileoNavigationMessage=.5 GLONASSAlmanac=.9 GLONASSEphemeris=.6 GLONASSFdmaNavigationMessage=.5
  GNSSClockElements=.6 GNSSConstants GNSSOrbitalElements=.5 GPSAlmanac=.5 GPSCivilianNavigationMessage=.5 GPSLegacyNavigationMessage=.5 LegacyNavigationMessage=.5
  NavICL1NvNavigationMessage=.5 NavICLegacyNavigationMessage=.5 QZSSCivilianNavigationMessage=.5 QZSSLegacyNavigationMessage=.5 SBASNavigationMessage=.5 SBASOrbitalElements=.6 NonKeplerianDriversFactory FieldGnssOrbitalElements=.3 GNSSOrbitalElementsFactory=.9
  GPSAlmanacFactory=.4 GalileoAlmanacFactory=.4 BeidouAlmanacFactory=.4 QZSSAlmanacFactory=.4 NavICAlmanacFactory=.4 GPSLegacyNavigationMessageFactory=.4 QZSSLegacyNavigationMessageFactory=.4 BeidouLegacyNavigationMessageFactory=.4 NavICLegacyNavigationMessageFactory=.4 GPSCivilianNavigationMessageFactory=.4 QZSSCivilianNavigationMessageFactory=.4 BeidouCivilianNavigationMessageFactory=.4 GalileoNavigationMessageFactory=.4 NavICL1NvNavigationMessageFactory=.4
propagation/numerical: GLONASSNumericalPropagator=.9
files/rinex/navigation: RinexNavigationParser RinexNavigation=.6 RinexNavigationHeader=.7 SbasId RinexNavigationWriter EarthOrientationParameterMessage=.7 IonosphereAij=.8 IonosphereBDGIMMessage=.7
  IonosphereBaseMessage=.7 IonosphereGlonassCdmsMessage=.7 IonosphereKlobucharMessage=.7 IonosphereNavICKlobucharMessage=.7 IonosphereNavICNeQuickNMessage=.7 IonosphereNequickGMessage=.7 IonosphericCorrection=.7
  IonosphericCorrectionType KlobucharIonosphericCorrection=.7 NavigationLabel NeQuickGIonosphericCorrection=.7 RecordType RegionCode RegionalAij=.7 SystemTimeOffsetMessage=.7 TimeSystemCorrection=.7 TypeSvMessage UtcId
files/rinex/navigation/parsers: EarthOrientationParameterParser ParseInfo=.8 RecordLineParser SystemTimeOffsetParser
files/rinex/navigation/parsers/ionosphere: BdgimParser GlonassCdmsGParser KlobucharParser NavICKlobucharParser NavICNeQuickNParser NeQuickGParser
files/rinex/navigation/writers: EarthOrientationParametersMessageWriter NavigationMessageWriter SystemTimeOffsetMessageWriter
files/rinex/navigation/writers/ephemeris: AbstractEphemerisMessageWriter AbstractNavigationMessageWriter BeidouCivilianNavigationMessageWriter BeidouLegacyNavigationMessageWriter
  CivilianLevel1NavigationMessageWriter CivilianLevel2NavigationMessageWriter GPSCivilianNavigationMessageWriter GPSLegacyNavigationMessageWriter GalileoNavigationMessageWriter GlonassFdmaNavigationMessageWriter
  LegacyNavigationMessageWriter NavICL1NVNavigationMessageWriter NavICLegacyNavigationMessageWriter QZSSCivilianNavigationMessageWriter QZSSLegacyNavigationMessageWriter SBASNavigationMessageWriter
files/rinex/navigation/writers/ionosphere: BDGIMMessageWriter GlonassCDMSMessageWriter KlobucharMessageWriter NavICKlobucharMessageWriter NavICNeQuickNMessageWriter NequickGMessageWriter
files/rinex/section: CommonLabel Label RinexBaseHeader=.8 RinexClockObsBaseHeader=.8 RinexComment
utils/formatting: FastDecimalFormatter=.9 FastDoubleFormatter=.85 FastLongFormatter=.85 FastScientificFormatter
files/rinex/navigation/parsers/ephemeris: GlonassCdmaParser AbstractEphemerisParser AbstractNavigationParser BeidouCnv123Parser BeidouD1D2Parser CivilianLevel1NavigationParser
  CivilianLevel2NavigationParser GalileoParser GlonassFdmaParser GPSCnavParser GPSLnavParser LegacyNavigationParser NavICL1NvParser NavICLnavParser QzssCnavParser QzssLnavParser SbasParser
gnss: IGSUtils=.4 YUMAParser=.9 SEMParser=.9 PredefinedObservationType DOPComputer=.9 DOP=.7
gnss/antenna: AntexLoader Antenna FrequencyPattern OneDVariation TwoDVariation PhaseCenterVariationFunction ReceiverAntenna SatelliteAntenna SatelliteType
files/rinex: HatanakaCompressFilter AppliedDCBS AppliedPCVS
files/rinex/observation: RinexObservationWriter RinexObservationParser RinexObservation=.4 RinexObservationHeader=.4 ObservationData ObservationDataSet ObservationLabel PhaseShiftCorrection ScaleFactorCorrection
  GlonassSatelliteChannel
files/rinex/clock: RinexClockWriter RinexClockParser=.9 RinexClock=.8 RinexClockHeader=.4 ClockDataLine ClockDataType ClockLabel Receiver ReferenceClock
files/rinex/utils: ParsingUtils=.8 BaseRinexWriter RinexFileType
files/sinex: SinexParser Sinex AbstractSinexParser SinexParseInfo SinexBiasParser SinexBiasParseInfo SinexBias BiasDescription BiasDescriptionPredicate BiasSolutionPredicate
  EopPredicate PsdPredicate SingleLineBlockPredicate StationPredicate Station=.7 ParseInfo=.7 LineParser BlockParser VersionParser FooterParser IgnoredBlockParser IgnoredBlockContentPredicate
  AntennaKey DifferentialSignalBias ObservableSpecificSignalBias SatelliteDifferentialSignalBias SatelliteObservableSpecificSignalBias StationDifferentialSignalBias
  StationObservableSpecificSignalBias SinexEopEntry
estimation/measurements/gnss: AbstractDualFrequencyCombination GeometryFreeCombination IonosphereFreeCombination MelbourneWubbenaCombination NarrowLaneCombination WideLaneCombination
  CombinedObservationData CombinedObservationDataSet=.5 CombinationType AbstractSingleFrequencyCombination PhaseMinusCodeCombination GRAPHICCombination
  Phase=.8 AbstractOneWayGNSS=.8 OneWayGNSSRange=.8 OneWayGNSSRangeRate=.8 OneWayGNSSPhase=.8 AbstractInterSatellitesMeasurement=.8 InterSatellitesPhase=.8 InterSatellitesOneWayRangeRate=.8
  CommonParametersWithDerivatives=.6 CommonParametersWithoutDerivatives=.6 AbstractWindUp WindUp=.9 OneWayGNSSWindUp=.9 InterSatellitesWindUp=.9 Dipole WindUpFactory=.9 OneWayGNSSWindUpFactory=.9 InterSatellitesWindUpFactory=.9
  AbstractLambdaMethod=.9 LambdaMethod ModifiedLambdaMethod IntegerBootstrapping AlternatingSampler IntegerLeastSquareSolution AmbiguitySolver SimpleRatioAmbiguityAcceptance AmbiguityDriver AmbiguityCache
  AbstractCycleSlipDetector CycleSlipDetectorResults GeometryFreeCycleSlipDetector PhaseMinusCodeCycleSlipDetector
estimation/measurements/filtering: HatchFilter=.8 SingleFrequencyHatchFilter=.9 DualFrequencyHatchFilter=.8 SingleFrequencySmoother=.9 DualFrequencySmoother=.9 SmoothedObservationDataSet ElevationFilter ResidualFilter
gnss/attitude: AbstractGNSSAttitudeProvider=.6 BeidouGeo=.6 BeidouIGSO=.6 BeidouMeo=.6 GenericGNSS=.6 Glonass=.6 GNSSAttitudeContext=.9 GNSSAttitudeProvider GPSBlockIIA=.6 GPSBlockIIF=.6
  GPSBlockIIR=.6 Galileo=.6 TurnSpan
gnss/metric/ntrip: StreamMonitor=.4
gnss/metric/parser: DataType RtcmDataField IgsSsrDataField Units RtcmMessageType=.9 IgsSsrMessageType=.9 RtcmMessagesParser=.5 IgsSsrMessagesParser=.5 AbstractEncodedMessage ByteArrayEncodedMessage
gnss/metric/messages/common: ClockCorrection OrbitCorrection SignalInSpaceAccuracy CodeBias SsrUpdateInterval PhaseBias UserRangeAccuracy GlonassUserRangeAccuracy
gnss/metric/messages/rtcm/ephemeris: Rtcm1019Data=.8 Rtcm1020Data=.8 Rtcm1042Data=.8 Rtcm1044Data=.8 Rtcm1045Data=.8 Rtcm1046Data=.8 RtcmEphemerisData
gnss/metric/messages/rtcm/correction: RtcmCorrectionData RtcmCorrectionHeader RtcmClockCorrectionData RtcmCombinedCorrectionData RtcmOrbitCorrectionData RtcmOrbitCorrectionHeader RtcmCorrectionMessage=.5
gnss/metric/messages/rtcm/msm: RtcmMsmSatelliteData RtcmMsmSignalData RtcmMsmCellData RtcmMsmMessage=.5
gnss/metric/messages/rtcm/msm/headers: RtcmMsmHeader RtcmMsmSignalId RtcmMsmGlonassHeader
gnss/metric/messages/ssr: SsrHeader SsrData
gnss/metric/messages/ssr/igm: SsrIgm01Data SsrIgm02Data SsrIgm03Data SsrIgm04Data SsrIgm05Data SsrIgm06Data SsrIgm07Data SsrIgm01Header SsrIgm03Header SsrIgm06Header SsrIgmData SsrIgmHeader SsrIgmMessage=.5
gnss/metric/messages/ssr/subtype: SsrIm201Data SsrIm201Header
gnss/rflink/gps: SubFrame SubFrame1 SubFrame2 SubFrame3 SubFrame45 SubFrame4A SubFrame4A0 SubFrame4A1 SubFrame4B SubFrame4C SubFrame4D SubFrame4E SubFrame5B SubFrameAlmanac SubFrameDummyAlmanac
orbits: FieldOrbit=.95 FieldCartesianOrbit=.9 FieldKeplerianOrbit=.95 FieldCircularOrbit=.95 FieldEquinoctialOrbit=.95 FieldKeplerianAnomalyUtility FieldCircularLatitudeArgumentUtility=.95 FieldEquinoctialLongitudeArgumentUtility=.95
  FieldKeplerianParameters=.8 FieldCircularParameters=.3 FieldEquinoctialParameters=.5 FieldKeplerianParametersConverter FieldEquinoctialParametersConverter FieldOrbitHermiteInterpolator=.9 AbstractFieldOrbitInterpolator OrbitParamsType=.95
utils: FieldPVCoordinates=.65 TimeStampedFieldPVCoordinates=.4 FieldAngularCoordinates=.85 TimeStampedFieldAngularCoordinates=.85 FieldTrackingCoordinates FieldAbsolutePVCoordinates=.85 TimeStampedFieldPVCoordinatesHermiteInterpolator=.8
  TimeStampedFieldAngularCoordinatesHermiteInterpolator=.9 FieldAbsolutePVCoordinatesHermiteInterpolator=.75 FieldTimeSpanMap=.85 FieldSortedListTrimmer=.9
time: GNSSDate=.7 GLONASSDate=.7 GLONASSScale SatelliteClockScale=.9 ClockTimeScale FieldAbsoluteDate=.8 FieldGNSSDate FieldTimeStamped FieldTimeShiftable FieldTimeInterpolator AbstractFieldTimeInterpolator FieldTimeStampedPair TimeStampedField TimeStampedFieldHermiteInterpolator FieldChronologicalComparator
propagation/relative: AbstractRelativeProvider RelativeProvider=.9 FieldAbstractRelativeProvider FieldRelativeProvider=.9
propagation/relative/clohessywiltshire: ClohessyWiltshireEquations ClohessyWiltshireMatrices ClohessyWiltshireProvider=.8 ClohessyWiltshireRendezVous FieldClohessyWiltshireEquations FieldClohessyWiltshireMatrices FieldClohessyWiltshireProvider FieldClohessyWiltshireRendezVous
propagation/relative/yamanakaankersen: YamanakaAnkersenEquations YamanakaAnkersenMatrices=.95 YamanakaAnkersenProvider YamanakaAnkersenRendezVous FieldYamanakaAnkersenEquations FieldYamanakaAnkersenMatrices=.95 FieldYamanakaAnkersenProvider FieldYamanakaAnkersenRendezVous=.95
propagation/relative/maneuver: AbstractRelativeManeuver=.8 ClohessyWiltshireManeuver YamanakaAnkersenManeuver FieldAbstractRelativeManeuver=.85 FieldClohessyWiltshireManeuver FieldYamanakaAnkersenManeuver FieldRelativeManeuver
control/relative: RelativeManeuverComputer=.8 FieldRelativeManeuverComputer=.9
control/relative/forced: AbstractForcedMotion CircularMotion CustomMotion ForcedMotion LinearMotion TearDropMotion FieldAbstractForcedMotion FieldCircularMotion FieldCustomMotion FieldForcedMotion FieldLinearMotion FieldTearDropMotion
control/relative/natural: AbstractNaturalCircumnavigation CWNaturalCircumnavigation CoEllipticNaturalCircumnavigation NaturalCircumnavigation FieldAbstractNaturalCircumnavigation FieldCWNaturalCircumnavigation FieldCoEllipticNaturalCircumnavigation FieldNaturalCircumnavigation
control/relative/theories: CWTheory YATheory RPOTheory FieldCWTheory FieldYATheory FieldRPOTheory
control/heuristics: AbstractInPlaneImpulseProvider OsculatingSmaChangeImpulseProvider MeanSmaChangeImpulseProvider=.8 CircularizingImpulseProvider FieldAbstractInPlaneImpulseProvider FieldSmaChangingImpulseProvider FieldCircularizingImpulseProvider
control/heuristics/lambert: LambertSolver HouseholderParameters LambertPathType LambertOrbitType LambertSolution LambertBoundaryConditions LambertBoundaryVelocities LambertDifferentialCorrector
control/indirect/adjoint: AbstractCartesianAdjointEquationTerm=.5 AbstractCartesianAdjointGravitationalTerm AbstractCartesianAdjointNewtonianTerm AbstractCartesianAdjointNonCentralBodyTerm CartesianAdjointEquationTerm CartesianAdjointKeplerianTerm CartesianAdjointInertialTerm CartesianAdjointSingleBodyTerm CartesianAdjointThirdBodyTerm CartesianAdjointJ2Term CartesianAdjointDerivativesProvider FieldCartesianAdjointDerivativesProvider
control/indirect/adjoint/cost: AbstractCartesianCost CartesianCost CartesianFlightDurationCost UnboundedCartesianEnergyNeglectingMass CartesianEnergyConsideringMass UnboundedCartesianEnergy BoundedCartesianEnergy CartesianFuelCost PenalizedCartesianFuelCost QuadraticPenaltyCartesianFuel LogarithmicBarrierCartesianFuel ControlSwitchFunction FieldAbstractCartesianCost FieldCartesianCost FieldCartesianFlightDurationCost FieldUnboundedCartesianEnergyNeglectingMass FieldCartesianEnergyConsideringMass FieldUnboundedCartesianEnergy FieldBoundedCartesianEnergy FieldCartesianFuelCost FieldPenalizedCartesianFuelCost FieldQuadraticPenaltyCartesianFuel FieldLogarithmicBarrierCartesianFuel
control/indirect/shooting: AbstractIndirectShooting AbstractFixedInitialCartesianSingleShooting AbstractFixedBoundaryCartesianSingleShooting NewtonFixedBoundaryCartesianSingleShooting ShootingBoundaryOutput
control/indirect/shooting/boundary: CartesianBoundaryConditionChecker NormBasedCartesianConditionChecker FixedTimeBoundaryOrbits FixedTimeCartesianBoundaryStates
control/indirect/shooting/propagation: ShootingPropagationSettings=.8 ShootingIntegrationSettings ShootingIntegrationSettingsFactory AdjointDynamicsProvider CartesianAdjointDynamicsProvider CartesianAdjointDynamicsProviderFactory
time/clocks: ClockModel=.4 ClockOffset ConstantClockModel PerfectClockModel PolynomialClockModel SampledClockModel=.9 AggregatedClockModel=.9 AbstractCombinedClocksPair=.9 ClocksSum ClocksDifference ClockOffsetHermiteInterpolator FieldClockModel FieldClockOffset ConstantFieldClockModel PerfectFieldClockModel PolynomialFieldClockModel SampledFieldClockModel AggregatedFieldClockModel AbstractCombinedFieldClocksPair FieldClocksSum FieldClocksDifference FieldClockOffsetHermiteInterpolator
attitudes: Attitude=.9 AttitudeProvider FieldInertia=.6 BoundedAttitudeProvider=.85 GroundPointingAttitudeModifier FieldAttitudeInterpolator=.85 FieldInertiaAxis FieldAttitude=.9 TargetProvider=.3
propagation: MatricesHarvester FieldPropagator=.45 FieldOrbitBlender OrbitBlender Propagator PropagationType AbstractGradientConverter
forces: ForceModelModifier=.15
orbits: PositionAngleType KeplerianExtendedPositionProvider AbstractOrbitInterpolator=.95 EquinoctialParametersConverter CircularParameters KeplerianParameters EquinoctialParameters KeplerianParametersConverter=.95
utils: ExtendedPositionProvider AccurateFormatter DerivativeStateUtils GeodeticExtendedPositionProvider=.4 TaylorExtendedPositionProvider FieldPVCoordinatesProvider LegendrePolynomials AngularDerivativesFilter=.9
  TimeStampedPVCoordinates=.4 AbstractExtendedPositionProvider FieldTimeStampedCache ShiftablePVCoordinatesHolder ConstantPositionProvider=.95 ElevationMask=.85 ExtendedStateScalarFunction=.5 PVCoordinatesProvider
  TimeStampedAngularCoordinates=.9 Differentiation ExpungePolicy TimeStampedCache ExtendedPositionProviderAdapter ShiftableFieldPVCoordinatesHolder Formatter=.2 FieldLegendrePolynomials CartesianDerivativesFilter=.9
utils/drivers: FieldParameterDriversSequence FieldParameterDriversSequenceBuilder FieldParameterDriver=.85 BaseParameterObserver FieldParameterDriversList=.95 ParameterObserver
forces/drag: DragSensitive
forces/radiation: LightFluxModel
forces/maneuvers/trigger: ManeuverTriggers=.1 FieldManeuverTriggerDetector
forces/maneuvers/propulsion: PropulsionModel=.8
forces/gravity/potential: WrappingNormalizedProvider=.85 Flattener TideSystem WrappingUnnormalizedProvider=.85 TemporaryCoefficientsContainer
propagation/numerical: FieldNumericalPropagator=.95
propagation/conversion: FieldAbstractIntegratorBuilder
propagation/integration: FieldIntegratedEphemeris=.9 FieldAbstractIntegratedPropagator=.85 AdditionalDerivativesProvider StateMapper FieldCombinedDerivatives FieldStateMapper=.95
propagation/events: EventDetectorsProvider FunctionalDetector=.85 EventDetector=.75
propagation/sampling: OrekitFixedStepHandler OrekitStepHandler
propagation/relative/maneuver: RelativeManeuver
propagation/events/handlers: ResetDerivativesOnEvent RecallLastOccurrence=.9 AbstractCounter=.55 CountAndContinue=.75 FieldResetDerivativesOnEvent EventHandler=.65 CountingHandler=.6
propagation/events/functions: EventFunction ExtremumAngularSeparationFunction
propagation/conversion/averaging: AbstractHarmonicsBasedOrbitalState AbstractAveragedOrbitalState
propagation/conversion/osc2mean: MeanTheory
propagation/conversion/averaging/elements: AveragedCircularWithMeanAngle AveragedKeplerianWithMeanAngle AveragedEquinoctialWithMeanAngle
propagation/conversion/averaging/converters: FixedPointOsculatingToAveragedConverter=.6
propagation/semianalytical/dsst: FieldDSSTPropagator=.85
propagation/semianalytical/dsst/utilities: FieldLnsCoefficients FieldCjSjCoefficient MaxGapInterpolationGrid FieldGammaMnsFunction FieldShortPeriodicsInterpolatedCoefficient=.65 FieldAuxiliaryElements=.9 FieldGHmsjPolynomials
  FieldGHIJjsPolynomials
propagation/semianalytical/dsst/forces: FieldDSSTZonalContext FieldDSSTThirdBodyDynamicContext=.95 FieldDSSTTesseralContext DSSTForceModel FieldForceModelContext FieldDSSTGravityContext FieldDSSTNewtonianAttractionContext
  FieldDSSTJ2SquaredClosedFormContext J2SquaredModel FieldAbstractGaussianContributionContext
propagation/semianalytical/dsst/utilities/hansen: FieldHansenTesseralLinear FieldHansenZonalLinear FieldHansenThirdBodyLinear=.95 PolynomialFunctionMatrix
propagation/analytical/tle: TleExtendedPositionProvider=.7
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
# "- `package`: Class lines, Class lines" in the lists of code without results
listed = 0
for title, text in re.findall(r"^## (Java code without results.*)\n((?:.|\n(?!## ))*)", (pathlib.Path(__file__).parent.parent / "docs/PORTING.md").read_text(), flags=re.M):
    for package, classes in re.findall(r"^- `([\w/]+)`: (.*)$", text, flags=re.M):
        for item in classes.split(", "):
            name, lines = item.split()
            if f"{package}/{name}" not in size: sys.exit(f"no such class: {package}/{name}")
            listed += int(lines)
print(f"{listed} more are listed in docs/PORTING.md as code without results, with reasons: together {(have + listed) / everything:.1%}")
print(f"without the {field} lines of Field* classes, which repeat the others with derivatives: {have / (everything - field):.1%}")
