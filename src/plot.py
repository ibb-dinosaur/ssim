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

def plot_single(data):
    time_units = _adjust_time([data])
    species = data.columns[1:]
    for sp in species:
        plt.plot(data['time'], data[sp], label=sp)

    plt.xlabel(f'Time ({time_units})')
    plt.ylabel('Particles')
    plt.legend()
    plt.show()

def plot_repeats(datas):
    time_units = _adjust_time(datas)
    species = datas[0].columns[1:]
    datas = np.array(datas)
    common_time = np.linspace(0, np.max(datas[:,:,0]), datas.shape[1])
    interpolated = np.array([
        [np.interp(common_time, dat[:,0], dat[:,i])
            for i in range(1, len(species)+1)]
            for dat in datas])
    means = np.mean(interpolated, axis=0)
    stds = np.std(interpolated, axis=0)
    for i in range(len(species)):
        plt.plot(common_time, means[i], label=species[i])
        plt.fill_between(common_time, means[i]+stds[i], means[i]-stds[i], alpha=0.5)
    plt.xlabel(f'Time ({time_units})')
    plt.ylabel('Particles')
    plt.legend()
    plt.show()

if __name__ == "__main__":
    import sys
    files = sys.argv[1:]
    datas = [pd.read_csv(f) for f in files]
    if len(datas) == 1:
        plot_single(datas[0])
    else:
        plot_repeats(datas)