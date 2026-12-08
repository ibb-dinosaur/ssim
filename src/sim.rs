use rand::RngExt;

pub trait StochasticProcess {
    type State;
    
    fn propensities_size(&self) -> usize;
    fn calc_propensities(&self, state: &Self::State, propensities: &mut [f64]);
    fn step_state(&self, time: f64, state: &mut Self::State, selected_event: usize, dt: f64);
    fn initial(&self) -> Self::State;
}

pub trait Recorder<P: StochasticProcess> {
    fn start_record(&mut self, proc: &P) -> std::io::Result<()>;
    fn record_step(&mut self, step_n: u64, time: f64, state: &P::State, selected_event: usize, dt: f64, propensities: &[f64]) -> std::io::Result<()>;
    fn end_record(&mut self, n_steps: u64, time_reached: f64, end_state: &P::State) -> std::io::Result<()>;
}

pub struct GillespieSimulation<'a, P: StochasticProcess, R, Rng> {
    proc: &'a P,
    state: P::State,
    time: f64,
    nsteps: u64,
    propensities: Vec<f64>,
    max_steps: u64,
    max_time: f64,
    recorder: R,
    rng: Rng,
}

impl<'a, P: StochasticProcess, R: Recorder<P>, Rng: rand::Rng>
    GillespieSimulation<'a, P, R, Rng> {
    
    /// Create a new Gillespie simulation.
    /// 
    /// At least one of `max_steps`, `max_time` must be set
    pub fn new(proc: &'a P, max_steps: Option<u64>, max_time: Option<f64>, recorder: R, rng: Rng) -> Self {
        if max_steps.is_none() && max_time.is_none() {
            panic!("At least one of max_steps, max_time must be set")
        }
        Self {
            state: proc.initial(),
            propensities: vec![0.0; proc.propensities_size()],
            max_steps: max_steps.unwrap_or(u64::MAX),
            max_time: max_time.unwrap_or(f64::MAX),
            recorder, rng, proc,
            time: 0.0, nsteps: 0,
        }
    }

    // return true if step was successful
    // note: doesn't check for max_time and max_step
    fn do_step(&mut self) -> std::io::Result<bool> {
        self.proc.calc_propensities(&self.state, &mut self.propensities);
        // Gillespie algorithm
        let a0: f64 = self.propensities.iter().sum();
        if a0 == 0.0 { return Ok(false); }
        let r1: f64 = 1.0 - self.rng.random_range(0.0..1.0f64);
        let dt = (1.0/a0) * (1.0/r1).ln();
        let threshold: f64 = self.rng.random_range(0.0..1.0f64) * a0;
        let mut cum = 0.0;
        let mut i = 0;
        while i < self.propensities.len() - 1 {
            cum += self.propensities[i];
            if cum > threshold {
                break
            }
            i += 1;
        }
        self.recorder.record_step(self.nsteps, self.time, &self.state, i, dt, &self.propensities)?;
        // `i` is the selected step from propensities
        self.proc.step_state(self.time, &mut self.state, i, dt);
        self.time += dt;
        self.nsteps += 1;
        Ok(true)
    }

    pub fn run(mut self) -> std::io::Result<GillespieSimulationResults<P, R, Rng>> {
        self.recorder.start_record(&self.proc)?;
        loop {
            let ok = self.do_step()?;
            if !ok { break; }
            if self.nsteps >= self.max_steps { break; }
            if self.time >= self.max_time { break; }
        }
        self.recorder.end_record(self.nsteps, self.time, &self.state)?;
        Ok(GillespieSimulationResults { 
            n_steps: self.nsteps, time_reached: self.time, 
            end_state: self.state, recorder: self.recorder, rng: self.rng })
    }
}

pub struct GillespieSimulationResults<P: StochasticProcess, R, Rng> {
    pub n_steps: u64,
    pub time_reached: f64,
    pub end_state: P::State,
    pub recorder: R,
    pub rng: Rng,   
}