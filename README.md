## ssim - A simple stochastic simulator

`ssim` is a simple command line-based stochastic simulator
based on the Gillespie algorithm. It accepts process definitions
in a human-readable YAML format (see the `examples` directory)
and generates csv data and a simple plot.

### Usage

To use, clone the repo and run:

```
cargo run --release -- examples/mm.yaml
```

Plotting requires `python3` with `matplotlib`, `numpy` and `pandas` on the PATH. Alternatively use `--no-plot` to only generate data.

### Showcase

The process file [examples/mm.yaml](examples/mm.yaml) generates the following plot:

![Michaelis-Menten kinetics simulation](examples/mm.png)