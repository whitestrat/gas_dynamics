import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np

DPI = 160
INPUTS_FOLDER = "inputs"
PLOTS_FOLDER = "plots"
NODES_FILE = "mesh.csv"
EXACT_FILE = "exact.csv"
PROFILE_FILE = "profile.csv"

FIELD_LABELS = ("Плотность", "Скорость", "Давление", "Удельная внутренняя энергия")
REFERENCE_ORDERS = (1, 2)


def save_plot(fig, root, part, test, name):
    folder = root / test / f"part{part}" / PLOTS_FOLDER
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / f"{name}.png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def plot_profiles(root, part, test, rows, caption=None, name="profile"):
    n = rows[0]["N"]
    inputs = root / test / INPUTS_FOLDER / f"n{n}"
    nodes = np.loadtxt(inputs / NODES_FILE, delimiter=",", skiprows=1)
    x = (nodes[:-1] + nodes[1:]) / 2.0
    exact = np.loadtxt(inputs / EXACT_FILE, delimiter=",", skiprows=1)

    profiles = []
    for row in rows:
        path = root / row["directory"] / PROFILE_FILE
        values = np.loadtxt(path, delimiter=",", skiprows=1)
        profiles.append((row, values))

    columns = range(len(FIELD_LABELS)) if part == 2 else range(1)
    for column in columns:
        fig, ax = plt.subplots()
        ax.plot(x, exact[:, column], color="black", label="Точное решение")
        for row, values in profiles:
            label = f"{row['scheme']}, CFL={row['CFL']:g}"
            ax.plot(x, values[:, column], label=label)

        ax.set(xlabel="x", ylabel=FIELD_LABELS[column], title=caption)
        ax.legend()
        save_plot(fig, root, part, test, f"{name}_{column + 1}")


def plot_cfl_profiles(root, rows, limits):
    trials = {}
    for row in rows:
        key = (row["test"], row["scheme"], row["N"])
        trials.setdefault(key, []).append(row)

    for item in limits:
        cfl = item["CFLmax"]
        if cfl is None:
            continue

        test, scheme = item["test"], item["scheme"]
        key = (test, scheme, item["N"])
        group = sorted(trials[key], key=lambda row: row["CFL"])
        current = next(row for row in group if row["CFL"] == cfl)
        following = next((row for row in group if row["CFL"] > cfl), None)
        selection = [current]
        caption = None
        if following is not None:
            if following["status"] == "ok":
                selection.append(following)
            else:
                caption = f"CFL={following['CFL']:g}: {following['status']}"

        plot_profiles(root, 3, test, selection, caption=caption, name=scheme)


def plot_errors(root, part, test, rows):
    groups = {}
    x_key = "N" if part == 4 else "time_seconds"
    for row in rows:
        x = row.get(x_key, 0)
        error = row["epsilon"]
        if x > 0 and error > 0:
            key = (row["scheme"], row["CFL"])
            groups.setdefault(key, []).append((x, error))
    if not groups:
        return

    fig, ax = plt.subplots()
    for (scheme, cfl), points in groups.items():
        x, y = zip(*sorted(points))
        ax.loglog(x, y, marker="o", label=f"{scheme}, CFL={cfl:g}")

    if part == 4:
        points = [point for group in groups.values() for point in group]
        first_n, first_error = min(points)
        last_n = max(n for n, _ in points)
        grid = np.array([first_n, last_n])
        for order in REFERENCE_ORDERS:
            slope = first_error * (grid / first_n) ** (-order)
            ax.loglog(grid, slope, "--", label=f"Наклон −{order}")

    xlabel = "Число ячеек N" if part == 4 else "Время счёта, с"
    ax.set(xlabel=xlabel, ylabel="Ошибка по плотности")
    ax.legend()
    save_plot(fig, root, part, test, "error")


def plot_series(root, part, rows, limits):
    if part == 3:
        plot_cfl_profiles(root, rows, limits)
        return

    by_test = {}
    for row in rows:
        if row["status"] == "ok":
            test = row["test"]

            if test not in by_test:
                by_test[test] = []
                
            by_test[test].append(row)

    for test, values in by_test.items():
        if part == 2:
            plot_profiles(root, part, test, values)
        else:
            plot_errors(root, part, test, values)
