mod mexpr;

use std::{fs::File};
use std::collections::HashMap;
use rand::{SeedableRng};
use serde::{Deserialize};

use crate::mexpr::MExpr;
use ssim::*;

#[derive(Deserialize, Debug)]
struct ProcDefinition {
    reactions: Vec<RxDefinition>,
    initial: HashMap<String, Either<u64, String>>,
    conf: Conf,
}

#[derive(Deserialize, Debug)]
struct Conf {
    #[serde(default)]
    vars: yaml_serde::Mapping,
    #[serde(default, alias = "max_steps")]
    steps: Option<u64>,
    #[serde(default)]
    max_time: Option<f64>,
    #[serde(default = "one")]
    repeats: u64,
    #[serde(default)]
    seed: Option<u64>,
    #[serde(default, alias = "title")]
    plot_title: Option<String>,
    #[serde(default)]
    particles: Option<u64>,
    #[serde(default)]
    record: Option<RecordConf>,
}

fn one() -> u64 { 1 }

/// `record: {step: n}` or `record: {time: t}` (alias `period`)
#[derive(Deserialize, Debug)]
#[serde(deny_unknown_fields)]
struct RecordConf {
    step: Option<u64>,
    #[serde(alias = "period")]
    time: Option<f64>,
}

#[derive(Deserialize, Debug)]
#[serde(untagged)]
pub(crate) enum Either<L, R> {
    Left(L),
    Right(R)
}

impl<L, R> Either<L, R> {
    fn map_ref<'a, T>(&'a self, left: impl FnOnce(&'a L) -> T, right: impl FnOnce(&'a R) -> T) -> T {
        match self {
            Either::Left(l) => left(l),
            Either::Right(r) => right(r),
        }
    }
}

#[derive(Deserialize, Debug)]
struct RxDefinition {
    #[serde(alias = "in")]
    ins: Vec<Either<String, (u64, String)>>,
    #[serde(alias = "out")]
    outs: Vec<Either<String, (u64, String)>>,
    rate: Either<f64, String>,
    #[serde(alias = "rev-rate")]
    rev_rate: Option<Either<f64, String>>,
}

fn parse_definitions(proc: &ProcDefinition) -> ChemicalProcess {
    fn eval_rate(rate: &Either<f64, String>, vars: &HashMap<String, f64>) -> f64 {
        match rate {
            Either::Left(x) => *x,
            Either::Right(s) => {
                let expr = MExpr::parse(s).expect("invalid rate expression");
                expr.eval(vars).expect("failed to evaluate rate expression")
            },
        }
    }

    let mut context = HashMap::new();
    for (k, v) in &proc.conf.vars {
        let name = k.as_str().expect("variable name must be string").to_string();
        if let Some(x) = v.as_f64() {
            context.insert(name, x);
        } else if let Some(s) = v.as_str() {
            let expr = MExpr::parse(s).expect("invalid variable expression");
            let n = expr.eval(&context).expect("failed to evaluate variable expression");
            context.insert(name, n);
        } else {
            panic!("variable value must be a number or an expression")
        }
    }

    let mut builder = ChemicalProcessBuilder::new();

    for def in &proc.reactions {
        let rate = eval_rate(&def.rate, &context);
        let rev_rate = def.rev_rate.as_ref().map(|x| eval_rate(x, &context));
        builder.add_reaction(
            def.ins.iter().map(|x|
                x.map_ref(|sp| (1, sp.as_str()), |(n, sp)| (*n, sp))),
            def.outs.iter().map(|x|
                x.map_ref(|sp| (1, sp.as_str()), |(n, sp)| (*n, sp))),
                rate, rev_rate);
    }

    for (species, v) in &proc.initial {
        match v {
            Either::Left(n) => {
                builder.set_initial_count(species, *n);
            },
            Either::Right(s) => {
                if s.ends_with("M") &&
                   let Ok(c) = s[..s.len()-1].trim_ascii().parse::<f64>() {
                    builder.set_initial_concentration(species, c);
                } else { // evaluate as expression
                    let expr = MExpr::parse(s).expect("invalid initial count expression");
                    let n = expr.eval(&context).expect("failed to evaluate initial count expression");
                    builder.set_initial_count(species, n.round() as u64);
                }
            }
        }
    }

    builder.build(proc.conf.particles)
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let mut do_plot = true;
    let mut do_cont = false;
    if let Some(i) = args.iter().position(|s| s == "--no-plot") {
        args.remove(i);
        do_plot = false;
    }
    if let Some(i) = args.iter().position(|s| s == "--cont") {
        args.remove(i);
        do_cont = true;
    }
    if args.is_empty() {
        eprintln!("Usage: ssim <yaml_file>");
        return;
    } else if args.len() > 1 {
        eprintln!("Warning: ignoring extra arguments");
    }
    let yaml_file = &args[0];

    let mut f = std::fs::File::open(yaml_file).unwrap();
    let p: ProcDefinition = yaml_serde::from_reader(&mut f).unwrap();
    let proc = parse_definitions(&p);
    if p.conf.steps.is_none() && p.conf.max_time.is_none() {
        eprintln!("At least one of conf.steps and conf.max_time must be specified");
        return;
    }
    let record_criteria = match p.conf.record {
        None => RecordCriteria::EveryStep(1),
        Some(RecordConf { step: Some(n), time: None }) => RecordCriteria::EveryStep(n),
        Some(RecordConf { step: None, time: Some(t) }) => RecordCriteria::Period(t),
        Some(_) => {
            eprintln!("conf.record must have exactly one of `step` or `time`, e.g. `record: {{time: 0.5}}`");
            return;
        }
    };
    
    let pool = threadpool::Builder::new().build();

    let proc: &'static ChemicalProcess = &*Box::leak(Box::new(proc));
    let (end_time_tx, end_time_rx) = std::sync::mpsc::channel();
    for i in 0..p.conf.repeats {
        let end_time_tx = end_time_tx.clone();
        pool.execute(move || {
            let record_file = File::create(format!("record_{}.csv", i)).unwrap();
            let recorder = ChemicalProcessCsvRecorder::new(record_file, record_criteria);
            let rng: rand::rngs::SmallRng = match p.conf.seed {
                Some(seed) => rand::rngs::SmallRng::seed_from_u64(seed + i),
                None => rand::make_rng(), // non-deterministic
            };
            let sim = GillespieSimulation::new(proc, p.conf.steps, p.conf.max_time, recorder, rng);

            let t1 = std::time::SystemTime::now();
            let end_stats = sim.run().unwrap();
            let t2 = std::time::SystemTime::now();
            println!("Simulation ({}) took {} ms", i, t2.duration_since(t1).unwrap().as_millis());
            end_time_tx.send(end_stats.time_reached).unwrap();
        });
    }
    pool.join();

    #[cfg(feature = "continuous")]
    if do_cont {
        let mut f = std::fs::File::create("record_cont.csv").unwrap();
        let mut max_end_time = 0.0;
        while let Ok(x) = end_time_rx.recv_timeout(std::time::Duration::ZERO) {
            if x > max_end_time { max_end_time = x; }
        }
        let ok = eval_continuous(proc, max_end_time, &mut f).unwrap();
        if !ok { do_cont = false; }
    }

    #[cfg(not(feature = "continuous"))]
    if do_cont {
        eprintln!("Enable the `continuous` feature");
        do_cont = false;
    }

    // plot
    if do_plot {
        let mut proc = std::process::Command::new("python3");
        proc.arg("src/plot.py");
        if let Some(plot_title) = p.conf.plot_title {
            proc.arg(format!("title={}", plot_title));
        }
        if do_cont { proc.arg("cont=record_cont.csv"); }
        proc.args((0..p.conf.repeats).into_iter().map(|i| format!("record_{}.csv", i)))
            .status()
            .unwrap();
    }
}