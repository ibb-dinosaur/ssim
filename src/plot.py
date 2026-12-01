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

def plot_repeats(datas, plot_title=None):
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
    plt.xlabel(f'Time ({time_units})')
    plt.ylabel('Particles')
    plt.legend()
    if plot_title:
        plt.title(plot_title)
    plt.show()

if __name__ == "__main__":
    import sys
    files = sys.argv[1:]
    plot_title=None
    if files[0].startswith("title="):
        plot_title = files[0][len("title="):]
        files = files[1:]
    datas = [pd.read_csv(f) for f in files]
    plot_repeats(datas, plot_title=plot_title)