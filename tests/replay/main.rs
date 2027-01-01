//! Asks the library what comparisons with Java have asked it, and compares all bits with what they have found equal to Orekit's results. Needs no Java: the
//! questions and answers are on tapes, in `tests/tapes`. See `docs/PURE-RUST.md`.
#![allow(clippy::too_many_arguments, clippy::unit_arg)]
#[allow(unused_imports)]
use orekit_rs::*;

mod casters;
mod calls;
mod own;
mod table;
mod tape;

macro_rules! tapes { ($($test:ident $name:literal)*) => {
    $(#[test] fn $test() { tape::play_all(&tape::folder(), $name); })*
    /// The names of all that have a test.
    const ALL: &[&str] = &[$($name),*];
} }
// one for each comparison with Java, by its name in bridge/
tapes! {
    aim "AimParity" air_density "AirDensityParity" all_parameters "AllParametersParity" almanac_frames "AlmanacFramesParity" almanac "AlmanacParity"
    analytical "AnalyticalParity" atmosphere "AtmosphereParity" attitude_flights "AttitudeFlightsParity" attitude_frames "AttitudeFramesParity"
    attitude "AttitudeParity" body_frames "BodyFramesParity" body "BodyParity" boundary_files "BoundaryFilesParity" built_estimation "BuiltEstimationParity"
    burn_estimation "BurnEstimationParity" burn_partials "BurnPartialsParity" calendar "CalendarParity" ccsds_frames "CcsdsFramesParity" ccsds "CcsdsParity"
    clock_parameters "ClockParametersParity" clocks "ClocksParity" collision "CollisionParity" control "ControlParity" control_shooting "ControlShootingParity"
    conversion "ConversionParity" correction "CorrectionParity" covariance "CovarianceParity" crd_history "CrdHistoryParity" crd "CrdParity" daf "DafParity"
    damaged_files "DamagedFilesParity" data_names "DataNamesParity" data "DataParity" data_places "DataPlacesParity" data_set "DataSetParity"
    delay_partials "DelayPartialsParity" density_gradient "DensityGradientParity" displacement "DisplacementParity" earth_frames "EarthFramesParity"
    earth_models "EarthModelsParity" effects "EffectsParity" elements "ElementsParity" eop_files "EopFilesParity" eop_prediction "EopPredictionParity"
    ephemeris_file "EphemerisFileParity" ephemeris_frames "EphemerisFramesParity" ephemeris_order "EphemerisOrderParity" escort "EscortParity"
    estimation "EstimationParity" event "EventParity" field_aim "FieldAimParity" field_attitude "FieldAttitudeParity" field_collision "FieldCollisionParity"
    field_control "FieldControlParity" field_covariance_frames "FieldCovarianceFramesParity" field_detector "FieldDetectorParity"
    field_dsst_propagator "FieldDsstPropagatorParity" field_encounter "FieldEncounterParity" field_environment "FieldEnvironmentParity"
    field_force "FieldForceParity" field_frame "FieldFrameParity" field_gnss_attitude "FieldGnssAttitudeParity"
    field_gnss_propagator "FieldGnssPropagatorParity" field_ground "FieldGroundParity" field_intelsat_propagator "FieldIntelsatPropagatorParity"
    field_ionosphere "FieldIonosphereParity" field_message "FieldMessageParity" field_numerical_propagator "FieldNumericalPropagatorParity"
    field_of_view "FieldOfViewParity" field_orbit "FieldOrbitParity" field_parameters "FieldParametersParity" field_propagator "FieldPropagatorParity"
    field_relative_maneuver "FieldRelativeManeuverParity" field_relative_motion "FieldRelativeMotionParity" field_spacecraft_state "FieldSpacecraftStateParity"
    field_switching "FieldSwitchingParity" field_time "FieldTimeParity" field_tle "FieldTleParity" field_tle_propagator "FieldTlePropagatorParity"
    field_transform "FieldTransformParity" field_troposphere "FieldTroposphereParity" field_weather "FieldWeatherParity"
    field_zonal_propagator "FieldZonalPropagatorParity" flight_matrices "FlightMatricesParity" force_estimation "ForceEstimationParity"
    force_fit "ForceFitParity" force_parameters "ForceParametersParity" force "ForceParity" force_partials "ForcePartialsParity"
    forced_shift "ForcedShiftParity" formula_poles "FormulaPolesParity" frame_fit "FrameFitParity" frame "FrameParity" frame_tree "FrameTreeParity"
    free_event "FreeEventParity" free_force "FreeForceParity" free_maneuver "FreeManeuverParity" free_motion "FreeMotionParity"
    free_partials "FreePartialsParity" generation "GenerationParity" geometry "GeometryParity" gnss_attitude "GnssAttitudeParity" gnss_files "GnssFilesParity"
    gnss_fit "GnssFitParity" gnss_matrices "GnssMatricesParity" gnss_message "GnssMessageParity" gnss "GnssParity" gnss_processing "GnssProcessingParity"
    gps_sub_frame "GpsSubFrameParity" gravity_file "GravityFileParity" ground "GroundParity" guidance "GuidanceParity" hostile "HostileParity"
    iers_tables "IersTablesParity" impulse "ImpulseParity" initial_orbit "InitialOrbitParity" integrator "IntegratorParity"
    intelsat_field "IntelsatFieldParity" interpolation "InterpolationParity" interval "IntervalParity" ionosphere "IonosphereParity" kepler "KeplerParity"
    lambert_correction "LambertCorrectionParity" lambert "LambertParity" leap_files "LeapFilesParity" least_squares_mean "LeastSquaresMeanParity"
    local_frames "LocalFramesParity" lof "LofParity" made_files "MadeFilesParity" magnetic "MagneticParity" maneuver "ManeuverParity" math "MathParity"
    matrices "MatricesParity" mean_batch "MeanBatchParity" mean_elements "MeanElementsParity" mean_estimation "MeanEstimationParity"
    mean_events "MeanEventsParity" mean_forces "MeanForcesParity" mean_parameters "MeanParametersParity" mean_partials "MeanPartialsParity"
    measurement "MeasurementParity" message_settings "MessageSettingsParity" message_stream "MessageStreamParity" message_times "MessageTimesParity"
    moving_frames "MovingFramesParity" msis_settings "MsisSettingsParity" named_ambiguity "NamedAmbiguityParity" named_estimation "NamedEstimationParity"
    named_measurement "NamedMeasurementParity" numerical_event "NumericalEventParity" ocm_states "OcmStatesParity" orbex "OrbexParity"
    orbit_factory "OrbitFactoryParity" other_frames "OtherFramesParity" other_tides "OtherTidesParity" parameters_estimation "ParametersEstimationParity"
    parameters "ParametersParity" partials "PartialsParity" propagation "PropagationParity" propagator_builder "PropagatorBuilderParity"
    propagator_data "PropagatorDataParity" propagator_equations "PropagatorEquationsParity" propagator_event "PropagatorEventParity"
    propagator_matrices "PropagatorMatricesParity" propagator "PropagatorParity" random "RandomParity" relative_motion "RelativeMotionParity"
    reuse "ReuseParity" rinex_writer "RinexWriterParity" several_estimation "SeveralEstimationParity" shapes "ShapesParity" short_period "ShortPeriodParity"
    signal "SignalParity" sp3 "Sp3Parity" state_change "StateChangeParity" step_handler "StepHandlerParity" stored "StoredParity"
    tessellation "TessellationParity" three_body "ThreeBodyParity" tides "TidesParity" time_files "TimeFilesParity" time "TimeParity"
    tle_matrices "TleMatricesParity" tle "TleParity" together "TogetherParity" troposphere "TroposphereParity" units "UnitsParity" utilities "UtilitiesParity"
    walker "WalkerParity" wind_up "WindUpParity"
}

#[test]
fn all_tapes_have_a_test() {
    let mut names: Vec<String> = std::fs::read_dir(tape::folder()).unwrap().filter_map(|f| f.unwrap().file_name().to_str()?.strip_suffix(".tape.gz")?.split('-').next().map(str::to_string)).collect();
    names.sort();
    names.dedup();
    assert_eq!(names, ALL.iter().map(|n| n.to_string()).collect::<std::collections::BTreeSet<_>>().into_iter().collect::<Vec<_>>());
}

/// Tapes of another folder, for trying them: `TAPES=folder` plays all that are there, with `TAPE=name` only those of one comparison.
#[test]
fn others() {
    let Some(folder) = std::env::var_os("TAPES").map(std::path::PathBuf::from) else { return };
    let mut names: Vec<String> = std::fs::read_dir(&folder).unwrap().filter_map(|f| f.unwrap().file_name().to_str()?.strip_suffix(".tape.gz").map(str::to_string)).collect();
    names.sort();
    let only = std::env::var("TAPE").unwrap_or_default();
    let mut bad = 0;
    for name in names.iter().filter(|n| only.is_empty() || **n == only || n.strip_prefix(&only).is_some_and(|rest| rest.starts_with('-'))) {
        let start = std::time::Instant::now();
        let done = std::panic::catch_unwind(|| tape::play(&folder, name));
        println!("{} {name} {:.2} s", if done.is_ok() { "PASS" } else { "FAIL" }, start.elapsed().as_secs_f64());
        bad += done.is_err() as usize;
    }
    assert_eq!(bad, 0);
}
