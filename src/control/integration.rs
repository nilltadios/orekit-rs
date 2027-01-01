//! Other Runge-Kutta methods of ShootingIntegrationSettingsFactory. Dormand-Prince 8(5,3) uses the orbit integrator.
use super::jet::Value;
use super::{Flight, Model, Path, State};
use crate::math::fast::pow;
use crate::propagation::events::{walk, EventState, Lost, Track};
use crate::propagation::{first_step, Failure, Problem, Steps};
use std::array::from_fn;

/// Midpoint, classical Runge-Kutta and Luther use a fixed step. Both Dormand-Prince methods control the first seven variables.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method { Midpoint, ClassicalRungeKutta, Luther, DormandPrince54, DormandPrince853 }

const Q: f64 = 4.58257569495584; // sqrt(21)
type Stages<T> = [State<T>; 7];

/// One step, also used with the recorded step lengths when varying the adjoint variables.
pub(super) fn step<T: Value>(method: Method, t: f64, h: f64, y: &State<T>, first: State<T>,
    mut slope: impl FnMut(f64, &State<T>) -> State<T>) -> (State<T>, Stages<T>) {
    use Method::*;
    let mut k = [[T::ZERO; 14]; 7];
    k[0] = first;
    let sum = |k: &Stages<T>, weights: &[f64]| from_fn(|i| {
        let s = (1..weights.len()).fold(k[0][i] * weights[0], |s, j| s + k[j][i] * weights[j]);
        y[i] + s * h
    });
    let mut stage = |c: f64, weights: &[f64]| {
        k[weights.len()] = slope(t + h * c, &sum(&k, weights));
    };
    // Hipparchus forms these fractions by multiplying by the reciprocal in the differentiated step.
    let f = |p: f64, q: f64| if T::PLAIN { p / q } else { p * (1.0 / q) };
    let end = match method {
        Midpoint => {
            stage(0.5, &[0.5]);
            sum(&k, &[0., 1.])
        }
        ClassicalRungeKutta => {
            stage(0.5, &[0.5]);
            stage(0.5, &[0., 0.5]);
            stage(1., &[0., 0., 1.]);
            sum(&k, &[1./6., 1./3., 1./3., 1./6.])
        }
        Luther => {
            stage(1., &[1.]);
            stage(0.5, &[3./8., 1./8.]);
            stage(2./3., &[8./27., 2./27., 8./27.]);
            stage((7.-Q)/14., &[(-21.+9.*Q)/392., (-56.+8.*Q)/392., (336.-48.*Q)/392., (-63.+3.*Q)/392.]);
            stage((7.+Q)/14., &[(-1155.-255.*Q)/1960., (-280.-40.*Q)/1960., -320.*Q/1960., (63.+363.*Q)/1960., (2352.+392.*Q)/1960.]);
            stage(1., &[(330.+105.*Q)/180., 2./3., (-200.+280.*Q)/180., (126.-189.*Q)/180., (-686.-126.*Q)/180., (490.-70.*Q)/180.]);
            sum(&k, &[1./20., 0., 16./45., 0., f(49.,180.), f(49.,180.), 1./20.])
        }
        DormandPrince54 => {
            stage(1./5., &[1./5.]);
            stage(f(3.,10.), &[f(3.,40.), f(9.,40.)]);
            stage(4./5., &[f(44.,45.), f(-56.,15.), f(32.,9.)]);
            stage(8./9., &[f(19372.,6561.), f(-25360.,2187.), f(64448.,6561.), f(-212.,729.)]);
            stage(1., &[f(9017.,3168.), f(-355.,33.), f(46732.,5247.), f(49.,176.), f(-5103.,18656.)]);
            let b = [f(35.,384.), 0., f(500.,1113.), f(125.,192.), f(-2187.,6784.), f(11.,84.), 0.];
            stage(1., &b[..6]);
            sum(&k, &b)
        }
        DormandPrince853 => unreachable!(),
    };
    (end, k)
}

fn error(h: f64, k: &Stages<f64>, y: &State, end: &State, steps: &Steps<14>) -> f64 {
    let mut total = 0.0;
    for i in 0..7 {
        let sum = 71./57600. * k[0][i] - 71./16695. * k[2][i] + 71./1920. * k[3][i]
            - 17253./339200. * k[4][i] + 22./525. * k[5][i] - 1./40. * k[6][i];
        let tolerance = steps.absolute[i] + steps.relative[i] * y[i].abs().max(end[i].abs());
        let ratio = h * sum / tolerance;
        total += ratio * ratio;
    }
    (total / 7.0).sqrt()
}

pub(super) fn follow<D: Model>(flight: &mut Flight<D>, initial: &State, end: f64, steps: &Steps<14>, wanted: &[f64],
    mut output: impl FnMut(usize, &State)) -> Result<Path, Failure> {
    let mut path = Path { last: *initial, ends: Vec::new(), switches: Vec::new() };
    if end == 0.0 {
        for (i, _) in wanted.iter().take_while(|&&t| t == 0.).enumerate() { output(i, initial); }
        return Ok(path);
    }
    let method = flight.dynamics.method();
    let adaptive = method == Method::DormandPrince54;
    let forward = end > 0.;
    let past = |t: f64| if forward { t >= end } else { t <= end };
    let mut events: Vec<_> = flight.events().into_iter().map(|e| EventState::new(e, forward, 0.)).collect();
    let mut wanted = wanted.iter().copied().enumerate().peekable();
    let mut t = 0.;
    if end.abs() < 1000.0 * (end.abs().next_up() - end.abs()) { return Err(Failure::WayTooShort(end.abs())); }
    let mut first = flight.slope(t, initial);
    let mut h = if adaptive {
        let scale = from_fn(|i| steps.absolute[i] + steps.relative[i] * initial[i].abs());
        first_step(flight, 0.0, initial, &first, forward, steps, scale, 5.)
    } else { steps.max.copysign(end) };
    if let Some(why) = flight.fault.take() { return Err(why.into()); }
    loop {
        if past(t + h) { h = end - t; }
        if h.is_nan() { return Err(Failure::NotANumber(t + h)); }
        if !h.is_finite() || t + h == t { return Err(Failure::WayTooShort(h.abs())); }
        let from = (t, path.last);
        let (y, k) = step(method, t, h, &path.last, first, |t, y| flight.slope(t, y));
        if let Some(why) = flight.fault.take() { return Err(why.into()); }
        if y.iter().any(|a| a.is_nan()) { return Err(Failure::NotANumber(t + h)); }
        let mut next = h;
        if adaptive {
            let e = error(h, &k, &path.last, &y, steps);
            if e.is_nan() { return Err(Failure::NotANumber(t + h)); }
            next = h * (0.9 * pow(e, -0.2)).clamp(0.2, 10.);
            if e >= 1. {
                if next.abs() < steps.min { return Err(Failure::StepTooSmall(next.abs(), steps.min)); }
                h = next.clamp(-steps.max, steps.max);
                continue;
            }
        }
        let to = (t + h, y);
        first = if adaptive { k[6] } else { flight.slope(to.0, &y) };
        if let Some(why) = flight.fault.take() { return Err(why.into()); }
        let mut arc = Arc { model: flight.dynamics, from, to, k: &k };
        let lost = |lost: Lost<f64>| Failure::Event(lost.at(), lost.error());
        if path.ends.is_empty() {
            for (i, e) in events.iter_mut().enumerate() { e.begin(i, &from, &mut arc).map_err(lost)?; }
        }
        let cut = walk(&mut events, from, to, &mut arc, &mut path.switches).map_err(lost)?;
        (t, path.last) = cut.map_or(to, |(_, at)| at);
        path.ends.push(t);
        while let Some((i, w)) = wanted.next_if(|&(_, w)| (if forward { w < t } else { w > t }) || w == t && cut.is_none()) {
            output(i, &arc.at(w).1);
        }
        if (t - end).abs() < end.abs().next_up() - end.abs() { return Ok(path); }
        if cut.is_some() { first = flight.slope(t, &path.last); }
        if adaptive {
            if next.abs() < steps.min && !past(t + next) { return Err(Failure::StepTooSmall(next.abs(), steps.min)); }
            h = next.clamp(-steps.max, steps.max);
        }
    }
}

struct Arc<'a, D> { model: &'a D, from: (f64, State), to: (f64, State), k: &'a Stages<f64> }

impl<D: Model> Track for Arc<'_, D> {
    type Time = f64;
    type State = State;
    fn switch(&mut self, i: usize, at: &(f64, State)) -> f64 { self.model.engine().switch_function(i, &at.1) }
    fn at(&mut self, t: f64) -> (f64, State) {
        let length = self.to.0 - self.from.0;
        if length.abs() <= self.to.0.abs().next_up() - self.to.0.abs() { return self.to; }
        let (since, left) = (t - self.from.0, self.to.0 - t);
        let x = since / length;
        let mut y = if x <= 0.5 { self.from.1 } else { self.to.1 };
        for (w, k) in weights(self.model.method(), x, since, left).into_iter().zip(self.k) {
            for i in 0..14 { y[i] += w * k[i]; }
        }
        (t, y)
    }
}

/// Interpolation from the nearer end for switch times and samples.
fn weights(method: Method, x: f64, since: f64, left: f64) -> [f64; 7] {
    use Method::*;
    let start = x <= 0.5;
    match method {
        Midpoint => [x * left, if start { x * since } else { -left * (1. + x) }, 0., 0., 0., 0., 0.],
        ClassicalRungeKutta => {
            let (a, b, c) = if start {
                let (q, s) = (x * x * 4., since / 6.);
                (s * (q - x * 9. + 6.), s * (x * 6. - q), s * (q - x * 3.))
            } else {
                let (q, s) = (x * 4., left / 6.);
                (s * (x * (-q + 5.) - 1.), s * (x * (q - 2.) - 2.), s * (x * (-q - 1.) - 1.))
            };
            [a, b, b, c, 0., 0., 0.]
        }
        Luther if start => {
            let pair = |q| x * ((833.+343.*q)/300. + x * ((-637.-357.*q)/90. + x * ((392.+287.*q)/60. + x * (-49.-49.*q)/25.)));
            [1. + x * (-27./5. + x * (12. + x * (-47./4. + x * 21./5.))), 0.,
             x * (-104./15. + x * (320./9. + x * (-152./3. + x * 112./5.))),
             x * (162./25. + x * (-162./5. + x * (243./5. + x * -567./25.))),
             pair(Q), pair(-Q), x * (3./10. + x * (-1. + x * (3./4.)))].map(|w| since * w)
        }
        Luther => {
            let pair = |q| -49./180. + x * (-49./180. + x * ((2254.+1029.*q)/900. + x * ((-1372.-847.*q)/300. + x * (49.+49.*q)/25.)));
            [-1./20. + x * (19./20. + x * (-89./20. + x * (151./20. + x * -21./5.))), 0.,
             -16./45. + x * (-16./45. + x * (-328./45. + x * (424./15. + x * -112./5.))),
             x * (x * (162./25. + x * (-648./25. + x * 567./25.))),
             pair(Q), pair(-Q), -1./20. + x * (-1./20. + x * (1./4. + x * (-3./4.)))].map(|w| left * w)
        }
        DormandPrince54 => {
            let (a, b) = if start { (since, since * (1. - x)) } else { (-left, left * x) };
            let c = b * x;
            let d = c * (1. - x);
            let weight = |w, first, extra| a * w - b * (w - first) + c * (2. * w - first) + d * extra;
            [weight(35./384., 1., -12715105075./11282082432.), 0., weight(500./1113., 0., 87487479700./32700410799.),
             weight(125./192., 0., -10690763975./1880347072.), weight(-2187./6784., 0., 701980252875./199316789632.),
             weight(11./84., 0., -1453857185./822651844.), d * (69997945./29380423.) - c]
        }
        DormandPrince853 => unreachable!(),
    }
}
