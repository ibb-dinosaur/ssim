use std::{collections::HashMap, io::Write};

use crate::{sim::{Recorder, StochasticProcess}};

/// A chemical process, described by a set of equations with rates
#[derive(Debug, Clone)]
pub struct ChemicalProcess {
    // species[i] = name of species i
    pub(crate) species: Vec<String>,
    pub(crate) reactions: Vec<Reaction>,
    pub(crate) initial: Vec<u64>,
}

#[derive(Debug, Default, Clone)]
pub(crate) struct Reaction {
    // (stoichiometry, species_index)
    pub(crate) reactants: Vec<(u64, usize)>,
    // (stoichiometry, species_index)
    pub(crate) products: Vec<(u64, usize)>,
    // rate constant k such that v = k*[Sp1]^stoich1 * [Sp2]^stoich2 ...
    pub(crate) rate: f64,
    // if this reaction has a reverse, this is its index, otherwise usize::MAX
    pub(crate) rev: usize,
}

#[derive(Debug, Clone)]
pub struct ChemicalState {
    counts: Vec<u64>,
}

impl StochasticProcess for ChemicalProcess {
    type State = ChemicalState;
    
    fn propensities_size(&self) -> usize {
        self.reactions.len()
    }
    
    fn calc_propensities(&self, state: &Self::State, propensities: &mut [f64]) {
        for (i, rx) in self.reactions.iter().enumerate() {
            let mut a = rx.rate;
            for (stoich, sp) in &rx.reactants {
                // combinatorial propensity (n over k), n = number of particles, k = stoichiometric coefficient
                if state.counts[*sp] < *stoich {
                    a = 0.0;
                    break;
                }
                for k in 0..*stoich {
                    a *= (state.counts[*sp] - k) as f64 / (k + 1) as f64;
                }
            }
            propensities[i] = a;
        }
    }
    
    fn step_state(&self, _time: f64, state: &mut Self::State, chosen_step: usize, _dt: f64) {
        let rx = &self.reactions[chosen_step];
        for (stoich, sp) in &rx.reactants {
            state.counts[*sp] = state.counts[*sp].saturating_sub(*stoich);
        }
        for (stoich, sp) in &rx.products {
            state.counts[*sp] = state.counts[*sp].saturating_add(*stoich);
        }
    }

    fn initial(&self) -> Self::State {
        ChemicalState { counts: self.initial.clone() }
    }
}

impl ChemicalProcess {
    pub fn get_count(&self, state: &ChemicalState, species_name: &str) -> u64 {
        state.counts[self.species.iter().position(|name| name == species_name).unwrap()]
    }

    pub fn species(&self) -> &[String] {
        &self.species
    }
}

#[derive(Default)]
pub struct ChemicalProcessBuilder {
    species_set: HashMap<String, usize>,
    reactions: Vec<Reaction>,
    // either absolute count or relative
    initial_counts: Vec<InitCount>,
}

#[derive(Clone, Copy)]
enum InitCount { Abs(u64), Rel(f64), }

/// Adds `n` of species `sp` to a reactant/product list and deduplicates ([A, A] = [[2, A]])
fn add_stoich(list: &mut Vec<(u64, usize)>, n: u64, sp: usize) {
    match list.iter_mut().find(|x| x.1 == sp) {
        Some(x) => x.0 += n,
        None => list.push((n, sp)),
    }
}

impl ChemicalProcessBuilder {
    pub fn new() -> Self {
        Default::default()
    }

    fn species(&mut self, name: &str) -> usize {
        let l = self.species_set.len();
        *self.species_set.entry(name.to_string()).or_insert(l)
    }

    pub fn add_reaction<'a, 'b>(
        &mut self,
        reactants: impl IntoIterator<Item = (u64, &'a str)>,
        products: impl IntoIterator<Item = (u64, &'b str)>,
        rate: f64, reverse_rate: Option<f64>) {
        
        let mut rx = Reaction::default();
        for x in reactants {
            add_stoich(&mut rx.reactants, x.0, self.species(x.1));
        }
        for x in products {
            add_stoich(&mut rx.products, x.0, self.species(x.1));
        }
        rx.rate = rate;
        if let Some(rev_rate) = reverse_rate {
            let mut rev_rx = rx.clone();
            std::mem::swap(&mut rev_rx.reactants, &mut rev_rx.products);
            rev_rx.rate = rev_rate;
            rev_rx.rev = self.reactions.len() + 1;
            rx.rev = self.reactions.len();
            self.reactions.push(rev_rx);
        } else {
            rx.rev = usize::MAX;
        }
        self.reactions.push(rx);
    }

    pub fn set_initial_count(&mut self, species: &str, n: u64) {
        let sp = self.species(species);
        if sp >= self.initial_counts.len() {
            self.initial_counts.resize(sp+1, InitCount::Abs(0));
        }
        self.initial_counts[sp] = InitCount::Abs(n);
    }

    pub fn set_initial_concentration(&mut self, species: &str, c: f64) {
        let sp = self.species(species);
        if sp >= self.initial_counts.len() {
            self.initial_counts.resize(sp+1, InitCount::Abs(0));
        }
        self.initial_counts[sp] = InitCount::Rel(c);
    }

    /// Build the process structure.
    /// 
    /// `total_particles` is needed if [`Self::set_initial_concentration`] has been used, otherwise it may be `None`.
    pub fn build(mut self, total_particles: Option<u64>) -> ChemicalProcess {
        let mut species = self.species_set.into_iter().collect::<Vec<_>>();
        species.sort_by_key(|x| x.1);
        let species = species.into_iter().map(|x| x.0).collect::<Vec<_>>();
        // species without an initial value start at 0
        self.initial_counts.resize(species.len(), InitCount::Abs(0));
        // handle concentrations
        let mut total_relative = 0.0;
        let mut total_abs = 0;
        for init in &mut self.initial_counts {
            match init {
                InitCount::Abs(n) => total_abs += *n,
                InitCount::Rel(0.0) => *init = InitCount::Abs(0),
                InitCount::Rel(r) => total_relative += *r,
            }
        }
        if total_relative != 0.0 {
            let total = total_particles.expect("Initial concentrations used but no total particle count specified");
            let total = (total - total_abs) as f64;
            for init in &mut self.initial_counts {
                if let InitCount::Rel(r) = *init {
                    *init = InitCount::Abs((r / total_relative * total) as u64);
                }
            }
        }
        let initial = self.initial_counts.into_iter().map(|x| match x {
            InitCount::Abs(n) => n, _ => unreachable!()
        }).collect();
        ChemicalProcess { species, reactions: self.reactions, initial }
    }
}

/// Defines when to record data
#[derive(Clone, Copy, PartialEq)]
pub enum RecordCriteria {
    /// Record every `n` steps taken.
    EveryStep(u64),
    /// Record with a time period `t`
    Period(f64),
}

pub struct ChemicalProcessCsvRecorder<W: std::io::Write> {
    file: std::io::BufWriter<W>,
    crit: RecordCriteria,
    // used if recording by time period: index of the next grid point to write (at time `next_k * period`)
    next_k: u64,
}

impl<W: std::io::Write> ChemicalProcessCsvRecorder<W> {
    /// Panics if `crit` is `Period(p)` with `p` not a positive finite number.
    pub fn new(output: W, mut crit: RecordCriteria) -> Self {
        if crit == RecordCriteria::EveryStep(0) {
            crit = RecordCriteria::EveryStep(1);
        }
        Self { file: std::io::BufWriter::new(output), crit, next_k: 0 }
    }

    fn write_line(&mut self, time: f64, state: &ChemicalState) -> std::io::Result<()> {
        write!(self.file, "{}", time)?;
        for sp in &state.counts {
            write!(self.file, ",{}", sp)?;
        }
        writeln!(self.file)
    }
}

impl<W: std::io::Write> Recorder<ChemicalProcess> for ChemicalProcessCsvRecorder<W> {
    fn start_record(&mut self, proc: &ChemicalProcess) -> std::io::Result<()> {
        writeln!(self.file, "time,{}", proc.species.join(","))
    }

    fn record_step(&mut self, step_n: u64, time: f64, state: &ChemicalState, _selected_event: usize, dt: f64, _propensities: &[f64]) -> std::io::Result<()> {
        match self.crit {
            RecordCriteria::EveryStep(n) => {
                if step_n % n == 0 {
                    self.write_line(time, state)?;
                }
            }
            RecordCriteria::Period(p) => {
                // `state` holds on [time, time + dt): write every grid point in that interval
                loop {
                    let t = self.next_k as f64 * p;
                    if t >= time + dt { break; }
                    self.write_line(t, state)?;
                    self.next_k += 1;
                }
            }
        }
        Ok(())
    }
    
    fn end_record(&mut self, _n_steps: u64, time_reached: f64, end_state: &<ChemicalProcess as StochasticProcess>::State) -> std::io::Result<()> {
        write!(self.file, "{}", time_reached)?;
        for sp in &end_state.counts {
            write!(self.file, ",{}", sp)?;
        }
        writeln!(self.file)?;
        self.file.flush()
    }
}