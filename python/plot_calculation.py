import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

plt.switch_backend("Agg")


FIELDS = {
    "density": "Плотность",
    "velocity": "Скорость",
    "pressure": "Давление",
    "internal_energy": "Внутренняя энергия",
    "u": "Значение u",
}


def read_csv(path):
    return np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))


def plot_calculation(folder):
    layers = {}
    for path in (folder / "f_xt").glob("*.csv"):
        layers[int(path.stem)] = path
    if not layers:
        raise ValueError(f"В {folder / 'f_xt'} нет слоёв расчёта")

    layer_path = layers[max(layers)]
    layer = read_csv(layer_path)
    if "x" in layer.dtype.names:
        x = layer["x"]
    else:
        x = read_csv(folder / "f_x.csv")["x"]

    fields = [field for field in FIELDS if field in layer.dtype.names]
    if not fields:
        raise ValueError(f"В {layer_path} нет величин для построения графиков")
    if len(x) != len(layer):
        raise ValueError(f"Число координат и значений в {layer_path} различается")

    output = folder / "plots"
    output.mkdir(exist_ok=True)
    for field in fields:
        fig, ax = plt.subplots()
        ax.plot(x, layer[field])
        ax.set(xlabel="x", ylabel=FIELDS[field])
        ax.grid()
        fig.savefig(output / f"{field}.png", dpi=150, bbox_inches="tight")
        plt.close(fig)

    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Графики последнего слоя расчёта")
    parser.add_argument("folder", type=Path, help="Каталог с результатами расчёта")
    args = parser.parse_args()
    try:
        output = plot_calculation(args.folder)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
    print(output)
