use std::io::Write;

use diffsol::{NalgebraLU, NalgebraMat, OdeSolverMethod, OdeSolverStopReason};

use crate::ChemicalProcess;

#[derive(Debug)]
struct ChemicalProcessOde {
    diffs: Vec<Vec<Term>>,
}

#[derive(Debug, Clone)]
struct Term {
    k: f64,
    /// (species_number, power = stoichio coeff)
    species: Vec<(usize, i32)>,
}

impl From<&ChemicalProcess> for ChemicalProcessOde {
    fn from(proc: &ChemicalProcess) -> Self {
        let mut ode = vec![vec![]; proc.species.len()];
        for rx in &proc.reactions {
            // Deterministic mass-action rate matching the stochastic propensity
            // k * prod C(n, s) ~= k * prod n^s / s!  (for large n)
            let mut term = Term { k: rx.rate, species: vec![] };
            for (reactant_k, reactant) in &rx.reactants {
                term.k /= (1..=*reactant_k).map(|x| x as f64).product::<f64>();
                term.species.push((*reactant, *reactant_k as i32));
            }
            for (prod_k, prod) in &rx.products {
                let mut term = term.clone();
                term.k *= *prod_k as f64;
                ode[*prod].push(term);
            }
            for (react_k, react) in &rx.reactants {
                // negative sign
                let mut term = term.clone();
                term.k *= -(*react_k as f64);
                ode[*react].push(term);
            }
        }
        Self { diffs: ode }
    }
}

fn system(proc: &ChemicalProcessOde) -> impl Fn(&[f64], &[f64], f64, &mut [f64]) {
    |y, _p, _t, dy| {
        for (dy, terms) in dy.iter_mut().zip(&proc.diffs) {
            *dy = 0.0;
            for term in terms {
                let mut x = term.k;
                for (sp, sp_pow) in &term.species {
                    x *= y[*sp].powi(*sp_pow);
                }
                *dy += x;
            }
        }
    }
}

fn jacobian(proc: &ChemicalProcessOde) -> impl Fn(&[f64], &[f64], f64, &[f64], &mut [f64]) {
    |y, _p, _t, v, out| {
        for (o, terms) in out.iter_mut().zip(&proc.diffs) {
            *o = 0.0; // diffsol does not zero the output buffer
            for term in terms {
                for (a, &(j, pj)) in term.species.iter().enumerate() {
                    if pj == 0 || v[j] == 0.0 {
                        continue; // this factor contributes nothing
                    }
                    // d(term)/dy_j * v[j], differentiating the a-th factor only
                    let mut x = term.k * pj as f64 * y[j].powi(pj - 1) * v[j];
                    for (b, &(s, p)) in term.species.iter().enumerate() {
                        if b != a {
                            x *= y[s].powi(p);
                        }
                    }
                    *o += x;
                }
            }
        }
    }
}

pub fn eval_continuous(proc: &ChemicalProcess, end_time: f64, outf: &mut impl Write) -> std::io::Result<bool> { //-> std::io::Result<Result<ode_solvers::dop_shared::Stats, ode_solvers::dop_shared::IntegrationError>> {
    let ode_proc: ChemicalProcessOde = proc.into();
    let problem = diffsol::OdeBuilder::<NalgebraMat<f64>>::new()
        .rhs_implicit(system(&ode_proc), jacobian(&ode_proc))
        .init(|_, _, y| {
            for i in 0..proc.initial.len() {
                y[i] = proc.initial[i] as f64;
            }
        }, proc.initial.len()).t0(0.0)

        .build().unwrap();
    let mut solver = problem.bdf::<NalgebraLU<f64>>().unwrap();
    solver.config_mut().maximum_number_timesteps = 20_000;
    let time_steps: Vec<f64> = (0..=200).map(|x| x as f64 * end_time / 200.0).collect();
    match solver.solve_dense(&time_steps) {
        Ok((res, stopreason)) => {
            if stopreason == OdeSolverStopReason::InternalTimestep {
                eprintln!("Continous solver finished early (max number of timestamps reached).");
            }
            writeln!(outf, "time,{}", proc.species.join(","))?;
            for i in 0..=200 {
                write!(outf, "{}", time_steps[i])?;
                for j in 0..proc.species.len() {
                    write!(outf, ",{}", res[(j, i)])?;
                }
                writeln!(outf)?;
            }
            Ok(true)
        },
        Err(e) => {
            eprintln!("ODE solver error: {}", e);
            Ok(false)
        }
    }
}