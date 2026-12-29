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
utils: MultipleShooting AbstractMultipleShooting=.9 LagrangianPoints FrameAdapter=.9 InterpolationTableLoader IERSConventions=.5 LoveNumbers PVCoordinates=.2 TimeStampedPVCoordinatesHermiteInterpolator TimeStampedAngularCoordinatesHermiteInterpolator AbsolutePVCoordinatesHermiteInterpolator=.8 SortedListTrimmer OccultationEngine TrackingCoordinates AngularCoordinates=.6 WaypointPVBuilder=.9 AggregatedPVCoordinatesProvider=.4 SecularAndHarmonic GenericTimeStampedCache=.5 MultipleShooter AbsolutePVCoordinates=.5 Fieldifier=.2
data: PoissonSeries PoissonSeriesParser SeriesTerm PolynomialNutation PolynomialParser FundamentalNutationArguments BodiesElements DelaunayArguments UnixCompressFilter GzipFilter FiltersManager DirectoryCrawler ZipJarCrawler=.7 AbstractListCrawler=.9 FilesListCrawler DataProvidersManager=.9 TruncatingFilter DataContext=.5 LazyLoadedDataContext CompositeDataContext ExceptionalDataContext
bodies: JPLEphemeridesLoader=.95 LazyLoadedCelestialBodies=.8 PosVelChebyshev OneAxisEllipsoid=.8 GeodeticPoint=.7 FieldGeodeticPoint=.9 PredefinedIAUPoles=.9 IAUPole JPLCelestialBody=.9 JPLInertialTransformProvider=.9 JPLRotatingTransformProvider=.9
  CR3BPSystem CR3BPFactory Ellipsoid=.9 Ellipse FieldEllipse Loxodrome LoxodromeArc AnalyticalLunarPositionProvider=.5 AbstractAnalyticalPositionProvider=.5 AnalyticalSolarPositionProvider=.5 JPLLibration
orbits: Orbit=.6 CartesianOrbit=.6 KeplerianOrbit=.8 CircularOrbit=.8 EquinoctialOrbit=.8 OrbitHermiteInterpolator=.9 KeplerianAnomalyUtility KeplerianMotionCartesianUtility
  CircularLatitudeArgumentUtility EquinoctialLongitudeArgumentUtility WalkerConstellation WalkerConstellationSlot
models/earth/tessellation: AlongTrackAiming ConstantAzimuthAiming Direction DivertedSingularityAiming EllipsoidTessellator HalfTrackSampler HalfTrackSpanHandler InsidePointFinder Mesh Tile TileAiming
orbits/cr3bp: CR3BPDifferentialCorrection HaloOrbit LibrationOrbit LibrationOrbitFamily LibrationOrbitType LyapunovOrbit RichardsonExpansion
propagation/numerical/cr3bp: CR3BPConstants CR3BPForceModel=.7 CR3BPMultipleShooter STMEquations
propagation/integration: AbstractIntegratedPropagator=.8 IntegratedEphemeris=.9 CombinedDerivatives
utils: TimeSpanMap=.6
utils/drivers: BaseParameterDriver=.8 ParameterDriver=.9 DateDriver ParameterDriversList BaseParameterDriversSequence BaseParameterDriversSequenceBuilder ParameterDriversSequence ParameterDriversSequenceBuilder BaseParameterDriversProvider ParameterDriversProvider=.4
utils/units: Unit Lexer Parser PowerTerm PrefixedUnit Prefix Token TokenType UnitsCache UnitsConverter
propagation/numerical: NumericalPropagator=.65 NumericalTimeDerivativesEquations SwitchEventHandler AbstractStateTransitionMatrixGenerator=.9 StateTransitionMatrixGenerator=.9 ExtendedStateTransitionMatrixGenerator=.9 EpochDerivativesEquations=.8 IntegrableJacobianColumnGenerator=.7
  NumericalPropagationHarvester=.9 NumericalGradientConverter
propagation: AbstractMatricesHarvester=.8 FieldAbstractPropagator=.8 FieldBoundedPropagator FieldAdditionalDataProvider FieldAbstractStateModifier SpacecraftStateInterpolator=.6 FieldSpacecraftState=.95 FieldSpacecraftStateInterpolator=.95
propagation/covariance: StateCovariance FieldStateCovariance=.6 AbstractStateCovarianceInterpolator StateCovarianceBlender StateCovarianceKeplerianHermiteInterpolator LinearKeplerianCovarianceMapper LinearKeplerianCovarianceHandler=.9 StateCovarianceMatrixProvider
propagation/analytical: Ephemeris=.8 AggregateBoundedPropagator=.9 AdapterPropagator=.8 J2DifferentialEffect KeplerianPropagator=.9 BrouwerLyddanePropagator=.8 EcksteinHechlerPropagator=.8 AbstractAnalyticalPropagator=.9 AbstractAnalyticalMatricesHarvester=.9 AbstractAnalyticalGradientConverter BrouwerLyddaneGradientConverter BrouwerLyddaneHarvester=.5 EcksteinHechlerGradientConverter EcksteinHechlerHarvester=.5 KeplerianGradientConverter KeplerianHarvester=.5 FieldBrouwerLyddanePropagator=.6 FieldEcksteinHechlerPropagator=.6 FieldKeplerianPropagator FieldEphemeris=.9 FieldAbstractAnalyticalPropagator=.8
propagation/analytical/tle: TLE=.5 TLEPropagator=.7 SGP4 SDP4 DeepSDP4 TLEConstants ParseUtils TLEHarvester TLEGradientConverter FieldSGP4 FieldSDP4 FieldDeepSDP4 FieldTLEPropagator=.7 FieldTLE=.1
attitudes: AttitudeInterpolator=.6 FrameAlignedProvider=.7 LofOffset=.7 NadirPointing=.6 BodyCenterPointing=.7 GroundPointing=.6 TargetPointing=.6 YawCompensation=.6 YawSteering=.7 SpinStabilized=.6 FixedRate=.6
  CelestialBodyPointed=.6 AlignedAndConstrained=.6 PredefinedTarget=.6 GroundPointTarget=.6 LofOffsetPointing=.6 TorqueFree=.6 Inertia=.5 InertiaAxis=.5 TabulatedProvider=.8 TabulatedLofOffset=.8 AttitudeProviderModifier=.6
  AggregateBoundedAttitudeProvider=.6 AttitudesSequence=.8 AttitudesSwitcher=.9 AbstractSwitchingAttitudeProvider=.6 FixedFrameBuilder=.5
attitudes/transitions/models: AbstractFixedDurationTransitionModel=.7 FixedDurationTransitionModel TanyginTransitionModel=.6
estimation/measurements: MultiplexedMeasurement=.8 Range=.8 RangeRate=.8 AngularAzEl=.8 AngularRaDec=.8 AngularMeasurement=.5 AbstractRangeRelatedMeasurement=.4 GroundStation=.7 EarthBasedStation=.7 PositionMeasurement=.7 PVMeasurement=.8 TurnAroundRange=.8 BistaticRange=.8 BistaticRangeRate=.8 TDOA=.8 FDOA=.8 InterSatellitesRange=.8 AbstractParticipant=.9 Observer=.4 ObservableSatellite=.8 ObserverSatellite=.4
estimation/measurements/model: OneLeggedRangeRateModel=.8 TwoLeggedRangeRateModel=.8 TopocentricAzElModel=.8 RaDecModel=.8 AbstractAngularMeasurementModel=.8
estimation/measurements/generation: Generator=.9 AbstractScheduler=.8 ContinuousScheduler EventBasedScheduler=.9 MultiplexedMeasurementBuilder=.9 SignSemantic GatheringSubscriber AbstractMeasurementBuilder=.7 AbstractSignalBasedBuilder=.5 AbstractBireceiverBuilder=.7 AbstractBistaticBuilder=.7
  AngularAzElBuilder=.8 AngularRaDecBuilder=.8 BistaticRangeBuilder=.8 BistaticRangeRateBuilder=.8 FDOABuilder=.8 InterSatellitesOneWayRangeRateBuilder=.8 InterSatellitesPhaseBuilder=.8 InterSatellitesRangeBuilder=.8 OneWayGNSSPhaseBuilder=.8 OneWayGNSSRangeBuilder=.8
  OneWayGNSSRangeRateBuilder=.8 PositionBuilder=.8 PVBuilder=.8 RangeBuilder=.8 RangeRateBuilder=.8 TDOABuilder=.8 TurnAroundRangeBuilder=.8
time: FixedStepSelector BurstSelector
signal: AbstractSignalTravelTime AdjustableEmitterSignalTimer AdjustableReceiverSignalTimer DifferencesOfSignalArrival SignalEmissionCondition SignalReceptionCondition SignalTravelTimeModel=.9 TwoLeggedSignalTimer
  FieldAbstractSignalTravelTime FieldAdjustableEmitterSignalTimer FieldAdjustableReceiverSignalTimer FieldSignalEmissionCondition=.7 FieldSignalReceptionCondition=.7
propagation: PropagatorsParallelizer=.9 AbstractPropagator=.8 AdditionalDataProvider AbstractStateModifier SpacecraftState=.7
propagation/sampling: MultisatStepNormalizer=.9 MultiSatStepHandler MultiSatFixedStepHandler StepHandlerMultiplexer OrekitStepNormalizer PropagationStepRecorder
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
propagation/semianalytical/dsst: DSSTPropagator=.8 DSSTHarvester=.9 DSSTStateTransitionMatrixGenerator=.8 DSSTIntegrableJacobianColumnGenerator=.8 DSSTGradientConverter=.8
propagation/semianalytical/dsst/forces: DSSTZonal=.45 DSSTZonalContext=.8 DSSTTesseral=.45 DSSTTesseralContext=.8 DSSTThirdBody=.5 DSSTThirdBodyDynamicContext=.6 DSSTThirdBodyStaticContext=.8 DSSTGravityContext=.7
  AbstractGaussianContribution=.7 AbstractGaussianContributionContext DSSTAtmosphericDrag=.85 DSSTSolarRadiationPressure=.85
  DSSTJ2SquaredClosedForm=.5 DSSTJ2SquaredClosedFormContext=.6 ZeisModel=.4 DSSTNewtonianAttraction=.6 DSSTNewtonianAttractionContext=.6 ForceModelContext
propagation/semianalytical/dsst/utilities: AuxiliaryElements=.6 CjSjCoefficient CoefficientsFactory=.6 GHmsjPolynomials GHIJjsPolynomials LnsCoefficients ShortPeriodicsInterpolatedCoefficient=.5 AbstractInterpolationGrid FixedNumberInterpolationGrid GammaMnsFunction JacobiPolynomials=.7 NewcombOperators UpperBounds=.6
propagation/semianalytical/dsst/utilities/hansen: HansenTesseralLinear=.8 HansenThirdBodyLinear=.8 HansenUtilities HansenZonalLinear=.8
propagation/analytical/tle/generation: FixedPointTleGenerationAlgorithm TleGenerationUtil TleGenerationAlgorithm=.8
propagation/conversion/osc2mean: TLETheory=.6 DSSTTheory=.8 FixedPointConverter=.6 LeastSquaresConverter=.7 BrouwerLyddaneTheory=.8 EcksteinHechlerTheory=.8
propagation/conversion: NumericalPropagatorBuilder=.8 AbstractPropagatorConverter FiniteDifferencePropagatorConverter JacobianPropagatorConverter=.95 AbstractPropagatorBuilder=.9 AbstractAnalyticalPropagatorBuilder=.8
  KeplerianPropagatorBuilder=.8 BrouwerLyddanePropagatorBuilder=.8 EcksteinHechlerPropagatorBuilder=.8 TLEPropagatorBuilder=.8 DSSTPropagatorBuilder=.8 AbstractIntegratedPropagatorBuilder=.8 EphemerisPropagatorBuilder=.8 AbstractIntegratorBuilder=.6
  AbstractFixedSingleStepIntegratorBuilder=.6 AbstractVariableStepIntegratorBuilder=.7 ExplicitRungeKuttaIntegratorBuilder=.5 EulerIntegratorBuilder=.6 MidpointIntegratorBuilder=.6 ClassicalRungeKuttaIntegratorBuilder=.6 GillIntegratorBuilder=.6
  ThreeEighthesIntegratorBuilder=.6 LutherIntegratorBuilder=.6 HighamHall54IntegratorBuilder=.6 DormandPrince54IntegratorBuilder=.6 DormandPrince853IntegratorBuilder=.6 GraggBulirschStoerIntegratorBuilder AdamsBashforthIntegratorBuilder AdamsMoultonIntegratorBuilder
orbits: AbstractOrbitalStateFactory AbstractOrbitFactory CartesianOrbitFactory KeplerianOrbitFactory CircularOrbitFactory EquinoctialOrbitFactory
propagation: CartesianToleranceProvider=.6 ToleranceProvider=.6
propagation/numerical: GLONASSNumericalPropagatorBuilder
propagation/analytical/gnss: SBASPropagatorBuilder GLONASSAnalyticalPropagatorBuilder
forces/maneuvers: Maneuver=.4 ConstantThrustManeuver=.5 ImpulseManeuver=.7 AbstractImpulseManeuver=.7 ImpulseProvider=.9 FieldImpulseProvider=.9 FieldImpulseManeuver=.3 Control3DVectorCostType=.7 SmallManeuverAnalyticalModel=.8
forces/maneuvers/jacobians: TriggerDate MassDepletionDelay MedianDate Duration
forces/maneuvers/propulsion: BasicConstantThrustPropulsionModel=.8 AbstractConstantThrustPropulsionModel=.5 PolynomialThrustSegment=.7 ProfileThrustPropulsionModel=.5 ScaledConstantThrustPropulsionModel=.6 SphericalConstantThrustPropulsionModel=.6
  ThrustPropulsionModel=.4
forces/empirical: AbstractParametricAcceleration=.6 HarmonicAccelerationModel=.5 ParametricAcceleration=.5 PolynomialAccelerationModel=.6 TimeSpanParametricAcceleration=.6
forces/maneuvers/trigger: DateBasedManeuverTriggers=.9 AbstractManeuverTriggers=.6 ManeuverTriggersResetter=.6 IntervalEventTrigger=.7 ManeuverTriggerDetector=.5 StartStopEventsTrigger=.7 TimeIntervalsManeuverTrigger=.5
propagation/events: EventState FieldAbstractDetector=.8 FieldAbstractGeographicalDetector FieldAbstractTopocentricDetector FieldAltitudeDetector FieldAngularSeparationDetector FieldApsideDetector FieldBetaAngleDetector FieldBooleanDetector=.9 FieldCylindricalShadowEclipseDetector FieldDateDetector=.8 FieldDetectorModifier=.7 FieldEclipseDetector FieldElevationDetector FieldElevationExtremumDetector FieldEnablingPredicate FieldEventDetectionSettings=.8 FieldEventDetector=.8 FieldEventEnablingPredicateFilter FieldEventShifter FieldEventSlopeFilter FieldEventState=.9 FieldEventsLogger FieldExtremumAngularSeparationDetector FieldExtremumApproachDetector FieldFunctionalDetector=.8 FieldGroundAtNightDetector FieldLatitudeCrossingDetector FieldLatitudeExtremumDetector FieldLatitudeRangeCrossingDetector FieldLongitudeCrossingDetector FieldLongitudeExtremumDetector FieldLongitudeRangeCrossingDetector FieldNegateDetector FieldNodeDetector=.8 FieldParameterDrivenDateIntervalDetector FieldPlaneCrossingDetector FieldRelativeDistanceDetector FieldSingleDateDetector FieldTimeIntervalDetector
  EventsLogger=.8 ExtremumAngularSeparationDetector=.8 AbstractDetector=.5 AbstractGeographicalDetector=.5 AbstractTopocentricDetector=.5 AlignmentDetector=.8 AltitudeDetector=.8 AngularSeparationDetector=.8
  AngularSeparationFromSatelliteDetector=.8 ApsideDetector=.8 BetaAngleDetector=.8 BooleanDetector=.7 CylindricalShadowEclipseDetector=.8 DateDetector=.7 DetectorModifier=.5 EclipseDetector
  ElevationDetector=.8 ElevationExtremumDetector=.8 EnablingPredicate=.5 EventDetectionSettings=.5 EventEnablingPredicateFilter=.8 EventShifter=.8 EventSlopeFilter=.8 ExtremumApproachDetector=.8
  FilterType=.8 GroundAtNightDetector=.8 GroundFieldOfViewDetector=.8 InterSatDirectViewDetector=.8 LatitudeCrossingDetector=.8 LatitudeExtremumDetector=.8 LatitudeRangeCrossingDetector=.8
  LongitudeCrossingDetector=.8 LongitudeExtremumDetector=.8 LongitudeRangeCrossingDetector=.8 NegateDetector=.8 NodeDetector PlaneCrossingDetector=.8 PositionAngleDetector=.6
  RelativeDistanceDetector=.8 SingleDateDetector=.8 TimeIntervalDetector=.8 Transformer=.8 VisibilityTrigger=.8 FieldOfViewDetector=.8 MagneticFieldDetector=.8 GeographicZoneDetector=.8 FootprintOverlapDetector=.8 ParameterDrivenDateIntervalDetector=.8
propagation/events/functions: AbstractElevationCrossingFunction=.9 AbstractGeodeticEventFunction=.9 AbstractGeodeticExtremumEventFunction=.9 AbstractTopocentricEventFunction=.9 AltitudeEventFunction=.9
  ApsideEventFunction=.9 BooleanEventFunction=.9 ElevationExtremumEventFunction=.9 ElevationValueCrossingFunction=.9 EventFunctionModifier=.3 GroundAtNightEventFunction=.9 LatitudeExtremumEventFunction=.9
  LatitudeValueCrossingFunction=.9 LongitudeExtremumEventFunction=.9 LongitudeValueCrossingFunction=.9 MaskedElevationEventFunction=.9 NegateEventFunction=.9 NodeEventFunction=.9
  PenumbraEventFunction=.9 PlaneCrossingFunction=.9 ShiftedEventFunction=.5 SingleDateEventFunction=.9 TimeIntervalEventFunction=.9 UmbraEventFunction=.9
propagation/events/intervals: FieldAdaptableInterval FieldPeriodBasedAdaptableInterval PeriodBasedAdaptableInterval AdaptableInterval ApsideDetectionAdaptableIntervalFactory DateDetectionAdaptableIntervalFactory=.7 ElevationDetectionAdaptableIntervalFactory=.6
propagation/sampling: FieldOrekitFixedStepHandler FieldOrekitStepHandler FieldOrekitStepInterpolator=.9 FieldOrekitStepNormalizer FieldPropagationStepRecorder FieldStepHandlerMultiplexer=.7
propagation/events/handlers: FieldEventHandler FieldContinueOnEvent=.5 FieldStopOnEvent=.5 FieldStopOnIncreasing=.5 FieldStopOnDecreasing=.5 FieldRecordAndContinue=.8 EventMultipleHandler=.8 RecordAndContinue=.8 ContinueOnEvent=.5 StopOnDecreasing=.5 StopOnEvent=.5 StopOnIncreasing=.5
geometry/fov: AbstractFieldOfView=.5 CircularFieldOfView=.9 PolygonalFieldOfView SmoothFieldOfView=.9 EllipticalFieldOfView=.9 DoubleDihedraFieldOfView
forces: ForceModel=.3 BoxAndSolarArraySpacecraft=.5 Panel=.8 FixedPanel=.6 PointingPanel=.5 SlewingPanel=.5
forces/gravity: HolmesFeatherstoneAttractionModel=.6 ThirdBodyAttraction=.5 ThirdBodyAttractionEpoch=.8 AbstractBodyAttraction=.7 NewtonianAttraction=.4 Relativity=.5 LenseThirringRelativity=.5 DeSitterRelativity=.5 J2OnlyPerturbation=.4 SolidTides SolidTidesField
  OceanTides OceanTidesField SingleBodyAbsoluteAttraction=.7 SingleBodyRelativeAttraction=.7
forces/gravity/potential: ICGEMFormatReader SHMFormatReader Normalizer Unnormalizer GRGSFormatReader EGMFormatReader SHAFormatReader FESCnmSnmReader FESCHatEpsilonReader AstronomicalAmplitudeReader OceanTidesWave OceanTidesReader LazyLoadedGravityFields PotentialCoefficientsReader=.8
  OceanLoadDeformationCoefficients PiecewisePart PiecewiseSphericalHarmonics TimeDependentHarmonic SecularTrendSphericalHarmonics ConstantSphericalHarmonics
forces/drag: DragForce=.6 IsotropicDrag=.7 IsotropicDragBuilder AbstractDragForceModel=.5 TimeSpanDragForce=.6
forces/radiation: SolarRadiationPressure=.4 IsotropicRadiationSingleCoefficient=.4 AbstractRadiationForceModel=.5 ConicallyShadowedLightFluxModel=.5 CylindricallyShadowedLightFluxModel=.5 AbstractSolarLightFluxModel=.5
  AbstractLightFluxModel=.5 RadiationPressureModel=.5 KnockeRediffusedForceModel=.5 ECOM2=.6 IsotropicRadiationClassicalConvention=.4 IsotropicRadiationCNES95Convention=.4
forces/inertia: InertialForces=.7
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
propagation/analytical/intelsat: IntelsatElevenElements=.9 IntelsatElevenElementsPropagator=.9 FieldIntelsatElevenElements=.9 FieldIntelsatElevenElementsPropagator=.6
propagation/conversion/averaging: BrouwerLyddaneOrbitalState=.8 EcksteinHechlerOrbitalState=.8 SGP4OrbitalState=.8 DSST6X0OrbitalState=.8
propagation/conversion/averaging/converters: OsculatingToBrouwerLyddaneConverter=.9 OsculatingToEcksteinHechlerConverter=.9 OsculatingToSGP4Converter=.8 OsculatingToDSST6X0Converter=.9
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
utils/formatting: FastDecimalFormatter=.9 FastDoubleFormatter=.9 FastLongFormatter=.9 FastScientificFormatter=.9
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
orbits: FieldOrbit=.9 FieldCartesianOrbit=.9 FieldKeplerianOrbit=.9 FieldCircularOrbit=.9 FieldEquinoctialOrbit=.9 FieldKeplerianAnomalyUtility FieldCircularLatitudeArgumentUtility FieldEquinoctialLongitudeArgumentUtility
  FieldKeplerianParameters FieldCircularParameters FieldEquinoctialParameters FieldKeplerianParametersConverter FieldEquinoctialParametersConverter FieldOrbitHermiteInterpolator=.9 AbstractFieldOrbitInterpolator=.7 OrbitParamsType=.7
utils: FieldPVCoordinates=.9 TimeStampedFieldPVCoordinates=.8 FieldAngularCoordinates=.8 TimeStampedFieldAngularCoordinates=.7 FieldTrackingCoordinates FieldAbsolutePVCoordinates=.9 TimeStampedFieldPVCoordinatesHermiteInterpolator
  TimeStampedFieldAngularCoordinatesHermiteInterpolator FieldAbsolutePVCoordinatesHermiteInterpolator=.8 FieldTimeSpanMap=.6 FieldSortedListTrimmer ImmutableFieldTimeStampedCache=.5
time: GNSSDate=.7 GLONASSDate=.7 GLONASSScale SatelliteClockScale=.9 ClockTimeScale FieldAbsoluteDate=.8 FieldGNSSDate FieldTimeStamped FieldTimeShiftable FieldTimeInterpolator AbstractFieldTimeInterpolator FieldTimeStampedPair TimeStampedField TimeStampedFieldHermiteInterpolator FieldChronologicalComparator
propagation/relative: AbstractRelativeProvider RelativeProvider=.7 FieldAbstractRelativeProvider FieldRelativeProvider=.7
propagation/relative/clohessywiltshire: ClohessyWiltshireEquations ClohessyWiltshireMatrices ClohessyWiltshireProvider ClohessyWiltshireRendezVous FieldClohessyWiltshireEquations FieldClohessyWiltshireMatrices FieldClohessyWiltshireProvider FieldClohessyWiltshireRendezVous
propagation/relative/yamanakaankersen: YamanakaAnkersenEquations YamanakaAnkersenMatrices YamanakaAnkersenProvider YamanakaAnkersenRendezVous FieldYamanakaAnkersenEquations FieldYamanakaAnkersenMatrices FieldYamanakaAnkersenProvider FieldYamanakaAnkersenRendezVous
propagation/relative/maneuver: AbstractRelativeManeuver=.9 ClohessyWiltshireManeuver YamanakaAnkersenManeuver FieldAbstractRelativeManeuver=.6 FieldClohessyWiltshireManeuver FieldYamanakaAnkersenManeuver FieldRelativeManeuver=.5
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
