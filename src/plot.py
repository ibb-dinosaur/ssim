import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

# Expects a list of pd.DataFrame
def _adjust_time(datas):
    max_time = max([max(d['time']) for d in datas])
    factor, name = (3600.0, "h") if max_time > 100_000 else (
                   (60.0, "min") if max_time > 1000 else (1.0, "s"))
    for d in datas:
        d['time'] = d['time'] / factor
    return name

PLOT_N_POINTS = 600

def plot_repeats(datas, plot_title=None, cont_data=None):
    if cont_data is not None:
        time_units = _adjust_time([*datas, cont_data])
    else:
        time_units = _adjust_time(datas)
    species = datas[0].columns[1:]
    # Repeats may have different lengths; interpolate each onto a common grid
    common_time = np.linspace(0, max(max(d['time']) for d in datas), PLOT_N_POINTS)
    interp = np.array([
        [np.interp(common_time, d['time'], d[sp]) for sp in species]
        for d in datas])
    means = np.mean(interp, axis=0)
    stds = np.std(interp, axis=0)
    for i in range(len(species)):
        plt.plot(common_time, means[i], label=species[i])
        if np.any(stds):
            plt.fill_between(common_time, means[i]+stds[i], means[i]-stds[i], alpha=0.5)
    if cont_data is not None:
        for i in range(len(species)):
            plt.plot(cont_data['time'], cont_data[species[i]], label=f"{species[i]}, continuous", linestyle='dotted')
    plt.xlabel(f'Time ({time_units})')
    plt.ylabel('Particles')
    plt.legend()
    if plot_title:
        plt.title(plot_title)
    plt.show()

def find_arg(name, args: list[str]):
    prefix = f"{name}="
    for i in range(len(args)):
        if args[i].startswith(prefix):
            value = args[i][len(prefix):]
            del args[i]
            return value
    return None

if __name__ == "__main__":
    import sys
    files = sys.argv[1:]
    plot_title = find_arg("title", files)
    cont_data = find_arg("cont", files)
    datas = [pd.read_csv(f) for f in files]
    cont_data = pd.read_csv(cont_data) if cont_data else None
    plot_repeats(datas, plot_title=plot_title, cont_data=cont_data)