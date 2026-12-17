import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np

from prepare_tests import read_json

FIELD_LABELS = ("Плотность", "Скорость", "Давление", "Удельная внутренняя энергия")


def read_table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def save_plot(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def load_profiles(root, rows):

    directory = root / rows[0]["directory"]
    exact = np.loadtxt(directory / "reference.csv", delimiter=",", skiprows=1, ndmin=2)
    profiles = []

    for row in rows:
        path = root / row["directory"] / "profile.csv"
        values = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
        label = f"{row['scheme']}, CFL={float(row['CFL']):g}"
        profiles.append((values, label))

    return exact, profiles


def plot_profiles(folder, exact, profiles, columns, name, caption):

    x = profiles[0][0][:, 0]

    for column in columns:

        fig, ax = plt.subplots()
        ax.plot(x, exact[:, column], color="black", label="Точное решение")

        for values, label in profiles:
            ax.plot(values[:, 0], values[:, column + 1], label=label)

        ax.set(xlabel="x", ylabel=FIELD_LABELS[column], title=caption)
        ax.legend()
        save_plot(fig, folder / f"{name}_{column + 1}.png")


def plot_profile_errors(folder, exact, profiles, columns, name, caption):

    for column in columns:

        fig, ax = plt.subplots()

        for values, label in profiles:
            error = np.abs(values[:, column + 1] - exact[:, column])
            ax.plot(values[:, 0], error, label=label)

        ax.set(xlabel="x", ylabel="Абсолютная ошибка",
               title=f"{FIELD_LABELS[column]}, {caption}")
        ax.legend()
        save_plot(fig, folder / f"{name}_{column + 1}_error.png")


def plot_cfl_profiles(root, folder, rows, settings):

    trials = {}

    for row in rows:
        key = (row["test"], row["scheme"], row["N"])
        if key not in trials:
            trials[key] = []
        trials[key].append(row)

    plot_n = settings.get("plot_N")
    error_rows = {}

    for limit in read_table(folder / "cfl_limits.csv"):

        test = limit["test"]
        scheme = limit["scheme"]
        n = limit["N"]

        if not limit["CFLmax"] or (plot_n is not None and int(n) != plot_n):
            continue

        cfl = float(limit["CFLmax"])
        current = None
        following = None

        for row in trials[test, scheme, n]:
            trial_cfl = float(row["CFL"])
            if trial_cfl == cfl and current is None:
                current = row
            elif trial_cfl > cfl and (following is None or trial_cfl < float(following["CFL"])):
                following = row

        if current is None:
            raise ValueError(f"{test}, {scheme}, N={n}: расчёт для CFL={cfl:g} не найден")

        selection = [current]
        caption = f"N={n}"

        if following is not None:
            if following["status"] == "ok":
                selection.append(following)
            else:
                caption += f", CFL={float(following['CFL']):g}: {following['status']}"

        exact, profiles = load_profiles(root, selection)
        plot_profiles(folder / "plots" / test, exact, profiles, [0], f"{scheme}_n{n}", caption)

        key = (test, n)
        if key not in error_rows:
            error_rows[key] = []
        error_rows[key].extend(selection)

    for (test, n), group in error_rows.items():
        exact, profiles = load_profiles(root, group)
        plot_profile_errors(folder / "plots" / test, exact, profiles, [0], f"cfl_n{n}", f"N={n}")


def plot_errors(path, rows, kind):

    groups = {}

    if kind == "convergence":
        x_key = "N"
        xlabel = "Число ячеек N"
    else:
        if all(row.get("time_seconds") for row in rows):
            x_key = "time_seconds"
            xlabel = "Время счёта, с"
        else:
            x_key = "wall_seconds"
            xlabel = "Время запуска и расчёта, с"

    for row in rows:

        if not row.get(x_key):
            continue

        x = float(row[x_key])
        error = float(row["epsilon"])

        if x > 0 and error > 0:
            key = (row["scheme"], float(row["CFL"]))
            if key not in groups:
                groups[key] = []
            groups[key].append((x, error))

    if not groups:
        return

    fig, ax = plt.subplots()
    first_point = None
    last_x = 0

    for (scheme, cfl), points in groups.items():

        points.sort()
        x_values = []
        errors = []

        for x, error in points:
            x_values.append(x)
            errors.append(error)

        ax.loglog(x_values, errors, marker="o", label=f"{scheme}, CFL={cfl:g}")

        if first_point is None or points[0] < first_point:
            first_point = points[0]
        last_x = max(last_x, x_values[-1])

    if kind == "convergence" and first_point[0] < last_x:
        first_n, first_error = first_point
        grid = np.array([first_n, last_x])
        for order in (1, 2):
            ax.loglog(grid, first_error * (grid / first_n) ** (-order), "--", label=f"Наклон −{order}")

    ax.set(xlabel=xlabel, ylabel="Ошибка по плотности")
    ax.legend()
    save_plot(fig, path)


def plot_step_times(folder, rows):

    labels = {
        "step_setup_seconds": "Подготовка шага",
        "reconstruction_seconds": "Реконструкция",
        "predictor_seconds": "Предиктор",
        "riemann_seconds": "Решатель Римана",
        "update_seconds": "Обновление",
    }

    grids = {}
    for row in rows:
        if row.get("steps") and float(row["steps"]) > 0 and all(row.get(field) for field in labels):
            n = row["N"]
            if n not in grids:
                grids[n] = []
            grids[n].append(row)

    for n, group in grids.items():
        names = []
        for row in group:
            names.append(f"{row['scheme']}, CFL={float(row['CFL']):g}")

        fig, ax = plt.subplots()
        bottom = np.zeros(len(group))
        for field, label in labels.items():
            times = []
            for row in group:
                times.append(1000 * float(row[field]) / float(row["steps"]))
            ax.bar(names, times, bottom=bottom, label=label)
            bottom += times

        ax.set(title=f"N={n}", ylabel="Время этапа на шаг, мс")
        ax.legend()
        save_plot(fig, folder / f"step_times_n{n}.png")


def plot(root):

    manifest = read_json(root / "manifest.json")

    for plan in manifest["series"]:

        folder = root / plan["name"]
        settings = plan["settings"]
        kind = settings["kind"]

        if kind == "checks":
            continue

        rows = read_table(folder / "summary.csv")
        if kind == "cfl":
            plot_cfl_profiles(root, folder, rows, settings)
            continue

        groups = {}

        for row in rows:

            if row["status"] != "ok":
                continue

            n = None
            if kind == "profiles":
                n = row["N"]

            key = (row["test"], n)
            if key not in groups:
                groups[key] = []
            groups[key].append(row)

        for (test, n), group in groups.items():
            plots = folder / "plots" / test
            if n is not None:
                exact, profiles = load_profiles(root, group)
                columns = range(len(FIELD_LABELS))
                plot_profiles(plots, exact, profiles, columns, f"profile_n{n}", f"N={n}")
                plot_profile_errors(plots, exact, profiles, columns, f"profile_n{n}", f"N={n}")
            else:
                plot_errors(plots / "error.png", group, kind)
                if kind == "timing":
                    plot_step_times(plots, group)

    print(f"Графики сохранены в каталогах plots внутри {root}")


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--run-dir", type=Path, required=True)
    args = parser.parse_args()

    plot(args.run_dir.resolve())


if __name__ == "__main__":
    main()
