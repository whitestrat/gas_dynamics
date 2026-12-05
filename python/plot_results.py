import argparse
from pathlib import Path
import matplotlib.pyplot as plt

from calculation import Calculation
from graph import plot_time_layer, riemann_pu, riemann_xt

plt.switch_backend("Agg") # не открывает окно

def plot_results(path, dpi):
    calc = Calculation.open(path)
    folder = calc.path / "plots"
    folder.mkdir(exist_ok=True)

    def save(fig, name):
        fig.savefig(folder / f"{name}.png", dpi=dpi)
        plt.close(fig)

    for name, info in calc.quantities.items():
        if info["type"] == "f_xt":
            save(plot_time_layer(calc, name, show=False)[0], name)
    if calc.task.type == "riemann_problem":
        save(riemann_xt(calc, show=False)[0], "xt")
        save(riemann_pu(calc, show=False)[0], "pu")
    print(f"Графики сохранены в {folder}", flush=True)


def main():
    
    DPI = 160

    parser = argparse.ArgumentParser()
    parser.add_argument("directories", type=Path, nargs="+")
    args = parser.parse_args()

    try:
        for directory in args.directories:
            plot_results(directory, dpi=DPI)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Ошибка построения графиков: {error}\n")


if __name__ == "__main__":
    main()
