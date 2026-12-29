"""How much of Orekit the port covers: `uv run python tools/coverage.py [orekit checkout]`.

Counts Java code lines (no comments, blanks or imports) of the classes whose results the port reproduces. A number after
a class is an estimate, by hand, of the share of it that is ported; the rest counts in full. Update when merging a piece.

The packages in MEASURED are counted the other way round: which of their lines run in the comparisons was measured with JaCoCo, and all lines that do not are in the
table "Code without results" in docs/PORTING.md, with the reason. A new class of Orekit there counts as ported until it is in the table, so measure again after a new version.
"""
import collections, pathlib, re, sys

MEASURED = "files gnss propagation/analytical/gnss estimation time frames bodies data errors models ssa control geometry compiler annotation".split()

PORTED = """
utils: MultipleShooting AbstractMultipleShooting=.9 LagrangianPoints FrameAdapter=.9 InterpolationTableLoader IERSConventions=.5 LoveNumbers PVCoordinates=.2 TimeStampedPVCoordinatesHermiteInterpolator TimeStampedAngularCoordinatesHermiteInterpolator AbsolutePVCoordinatesHermiteInterpolator=.8 SortedListTrimmer OccultationEngine TrackingCoordinates AngularCoordinates=.6 WaypointPVBuilder=.9 AggregatedPVCoordinatesProvider=.4 SecularAndHarmonic GenericTimeStampedCache=.5 MultipleShooter AbsolutePVCoordinates=.5 Fieldifier=.2
orbits: Orbit=.6 CartesianOrbit=.6 KeplerianOrbit=.8 CircularOrbit=.8 EquinoctialOrbit=.8 OrbitHermiteInterpolator=.9 KeplerianAnomalyUtility KeplerianMotionCartesianUtility
  CircularLatitudeArgumentUtility EquinoctialLongitudeArgumentUtility WalkerConstellation WalkerConstellationSlot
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
propagation: PropagatorsParallelizer=.4 AbstractPropagator=.8 AdditionalDataProvider AbstractStateModifier SpacecraftState=.7
propagation/sampling: StepHandlerMultiplexer OrekitStepNormalizer PropagationStepRecorder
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
signal: AbstractSignalTravelTime AdjustableEmitterSignalTimer=.8 TwoLeggedSignalTimer=.5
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
forces: ForceModel=.3 BoxAndSolarArraySpacecraft=.5 Panel=.8 FixedPanel=.6 PointingPanel=.5 SlewingPanel=.5
forces/gravity: HolmesFeatherstoneAttractionModel=.6 ThirdBodyAttraction=.5 ThirdBodyAttractionEpoch=.8 AbstractBodyAttraction=.7 NewtonianAttraction=.4 Relativity=.5 LenseThirringRelativity=.5 DeSitterRelativity=.5 J2OnlyPerturbation=.4 SolidTides SolidTidesField
  OceanTides OceanTidesField SingleBodyAbsoluteAttraction=.7 SingleBodyRelativeAttraction=.7
forces/gravity/potential: ICGEMFormatReader SHMFormatReader Normalizer Unnormalizer GRGSFormatReader EGMFormatReader SHAFormatReader FESCnmSnmReader FESCHatEpsilonReader AstronomicalAmplitudeReader OceanTidesWave OceanTidesReader LazyLoadedGravityFields PotentialCoefficientsReader=.8
  OceanLoadDeformationCoefficients PiecewisePart PiecewiseSphericalHarmonics TimeDependentHarmonic SecularTrendSphericalHarmonics ConstantSphericalHarmonics
forces/drag: DragForce=.6 IsotropicDrag=.7 IsotropicDragBuilder AbstractDragForceModel=.5 TimeSpanDragForce=.6
forces/radiation: SolarRadiationPressure=.4 IsotropicRadiationSingleCoefficient=.4 AbstractRadiationForceModel=.5 ConicallyShadowedLightFluxModel=.5 CylindricallyShadowedLightFluxModel=.5 AbstractSolarLightFluxModel=.5
  AbstractLightFluxModel=.5 RadiationPressureModel=.5 KnockeRediffusedForceModel=.5 ECOM2=.6 IsotropicRadiationClassicalConvention=.4 IsotropicRadiationCNES95Convention=.4
forces/inertia: InertialForces=.7
propagation/analytical/intelsat: IntelsatElevenElements=.9 IntelsatElevenElementsPropagator=.9 FieldIntelsatElevenElements=.9 FieldIntelsatElevenElementsPropagator=.6
propagation/conversion/averaging: BrouwerLyddaneOrbitalState=.8 EcksteinHechlerOrbitalState=.8 SGP4OrbitalState=.8 DSST6X0OrbitalState=.8
propagation/conversion/averaging/converters: OsculatingToBrouwerLyddaneConverter=.9 OsculatingToEcksteinHechlerConverter=.9 OsculatingToSGP4Converter=.8 OsculatingToDSST6X0Converter=.9
propagation/numerical: GLONASSNumericalPropagator=.9
utils/formatting: FastDecimalFormatter=.9 FastDoubleFormatter=.9 FastLongFormatter=.9 FastScientificFormatter=.9
orbits: FieldOrbit=.9 FieldCartesianOrbit=.9 FieldKeplerianOrbit=.9 FieldCircularOrbit=.9 FieldEquinoctialOrbit=.9 FieldKeplerianAnomalyUtility FieldCircularLatitudeArgumentUtility FieldEquinoctialLongitudeArgumentUtility
  FieldKeplerianParameters FieldCircularParameters FieldEquinoctialParameters FieldKeplerianParametersConverter FieldEquinoctialParametersConverter FieldOrbitHermiteInterpolator=.9 AbstractFieldOrbitInterpolator=.7 OrbitParamsType=.7
utils: FieldPVCoordinates=.9 TimeStampedFieldPVCoordinates=.8 FieldAngularCoordinates=.8 TimeStampedFieldAngularCoordinates=.7 FieldTrackingCoordinates FieldAbsolutePVCoordinates=.9 TimeStampedFieldPVCoordinatesHermiteInterpolator
  TimeStampedFieldAngularCoordinatesHermiteInterpolator FieldAbsolutePVCoordinatesHermiteInterpolator=.8 FieldTimeSpanMap=.6 FieldSortedListTrimmer ImmutableFieldTimeStampedCache=.5
propagation/relative: AbstractRelativeProvider RelativeProvider=.7 FieldAbstractRelativeProvider FieldRelativeProvider=.7
propagation/relative/clohessywiltshire: ClohessyWiltshireEquations ClohessyWiltshireMatrices ClohessyWiltshireProvider ClohessyWiltshireRendezVous FieldClohessyWiltshireEquations FieldClohessyWiltshireMatrices FieldClohessyWiltshireProvider FieldClohessyWiltshireRendezVous
propagation/relative/yamanakaankersen: YamanakaAnkersenEquations YamanakaAnkersenMatrices YamanakaAnkersenProvider YamanakaAnkersenRendezVous FieldYamanakaAnkersenEquations FieldYamanakaAnkersenMatrices FieldYamanakaAnkersenProvider FieldYamanakaAnkersenRendezVous
propagation/relative/maneuver: AbstractRelativeManeuver=.9 ClohessyWiltshireManeuver YamanakaAnkersenManeuver FieldAbstractRelativeManeuver=.6 FieldClohessyWiltshireManeuver FieldYamanakaAnkersenManeuver FieldRelativeManeuver=.5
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

# the table: | package | reason | Class lines, Class lines, ... |
without = collections.defaultdict(collections.Counter)
table = (pathlib.Path(__file__).parent.parent / "docs/PORTING.md").read_text().split("## Code without results\n")[1].split("\n## ")[0]
for package, reason, classes in re.findall(r"^\| (\S+) \| ([^|]+) \| ([^|]+ \d+) \|$", table, flags=re.M):
    for name, n in (item.split() for item in classes.split(", ")):
        key = f"{package}/{name}"
        if key not in size: sys.exit(f"no such class: {key}")
        without[key][reason] += int(n)
measured = [k for k in size if any(k.startswith(m + "/") for m in MEASURED)]
for key in measured: done[key] = size[key] - sum(without[key].values())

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

reasons = sum((without[k] for k in measured), collections.Counter())
left = reasons.pop("still to be ported", 0)
print(f"\nmeasured packages: {sum(size[k] for k in measured)} lines, {sum(done[k] for k in measured)} ported and compared, {sum(reasons.values())} without results, {left} still to be ported")
for reason, n in reasons.most_common(): print(f"{n:8}  {reason}")
