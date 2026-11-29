"""Построение графиков по результатам расчёта."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from calculation import Calculation
from graph import plot_time_layer, riemann_pu, riemann_xt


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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", type=Path, nargs="+", help="каталоги с результатами")
    parser.add_argument("--dpi", type=int, default=160)
    args = parser.parse_args()
    if args.dpi < 50:
        parser.error("--dpi должен быть не меньше 50")

    try:
        for directory in args.directories:
            plot_results(directory, args.dpi)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Ошибка построения графиков: {error}\n")


if __name__ == "__main__":
    main()
