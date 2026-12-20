import matplotlib
matplotlib.use("Agg") # графики без открытия окон

import matplotlib.pyplot as plt
import numpy as np

from calculation import Calculation
from execute_tests import curve_cfl, read_profile
from prepare_tests import PROFILE_FIELDS

FIELD_LABELS = ("Плотность", "Скорость", "Давление", "Удельная внутренняя энергия")


def label(row):
    return f"{row['scheme']}, CFL={row['CFL']}"


def grouped(rows, *keys):
    groups = {}
    for row in rows:
        key = tuple(row[name] for name in keys)
        
        if key not in groups:
            groups[key] = []
        groups[key].append(row)
        
    return groups


def profiles(root, rows):
    data = []
    for row in rows:
        calc = Calculation.open(root / row["directory"])
        profile = read_profile(calc)
        values = np.column_stack(profile)
        exact = calc.read_csv(root / row["reference"])
        name = label(row)
        data.append((values, exact, name))
    return data


def save_figure(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_profile(data, field, path, title, error=False):
    fig, ax = plt.subplots()
    key = PROFILE_FIELDS[field]

    if error:
        ax.set(xlabel="x", ylabel="Абсолютная ошибка", title=f"{FIELD_LABELS[field]}, {title}")
    else:
        values, exact, _ = data[0]
        ax.plot(values[:, 0], exact[key], color="black", label="Точное решение")
        ax.set(xlabel="x", ylabel=FIELD_LABELS[field], title=title)

    for values, exact, name in data:
        y = values[:, field + 1]
        if error:
            y = np.abs(y - exact[key])
        ax.plot(values[:, 0], y, label=name)

    ax.legend()
    save_figure(fig, path)


def plot_cfl(root, output, rows, settings, limits):
    errors = {}
    groups = grouped(rows, "test", "scheme", "N")
    for (test, scheme, n), trials in groups.items():
        cfl = limits.get((test, scheme, n))
        if cfl is None or n != settings.get("plot_N", n):
            continue

        selected = [next(row for row in trials if row["CFL"] == cfl)]
        following = None
        for row in trials:
            if row["CFL"] <= cfl:
                continue
            if following is None or row["CFL"] < following["CFL"]:
                following = row

        title = f"N={n}"
        if following is not None:
            if following["status"] == "ok":
                selected.append(following)
            else:
                title += f", CFL={following['CFL']:g}: {following['status']}"

        data = profiles(root, selected)
        path = output / test
        plot_profile(data, 0, path / f"{scheme}_n{n}.png", title)
        key = (test, n)
        if key not in errors:
            errors[key] = []
        errors[key].extend(data)

    for (test, n), data in errors.items():
        plot_profile(data, 0, output / test / f"cfl_n{n}_error.png", f"N={n}", error=True)


def plot_error(rows, x_key, error_key, path, xlabel):
    fig, ax = plt.subplots()
    first_point = None
    last_x = 0

    curves = {}
    for row in rows:
        cfl = curve_cfl(row)
        key = (row["scheme"], cfl)
        if key not in curves:
            curves[key] = []
        curves[key].append(row)

    for (scheme, cfl), group in curves.items():
        points = []
        for row in group:
            x = row.get(x_key, 0)
            error = row[error_key]
            if x > 0 and error > 0:
                points.append((x, error))
        if not points:
            continue

        points.sort()
        x, y = zip(*points)
        name = f"{scheme}, переменный CFL" if cfl is None else label(group[0])
        ax.loglog(x, y, marker="o", label=name)
        if first_point is None or points[0] < first_point:
            first_point = points[0]
        last_x = max(last_x, x[-1])

    if first_point is None:
        plt.close(fig)
        return

    if x_key == "N" and first_point[0] < last_x:
        first_n, first_error = first_point
        n = np.array([first_n, last_x])
        for order in (1, 2):
            ax.loglog(n, first_error * (n / first_n)**(-order), "--", label=f"Наклон −{order}")

    ax.set(xlabel=xlabel, ylabel="Ошибка по плотности" if x_key == "N" else "Ошибка по плотности L1")
    ax.legend()
    save_figure(fig, path)


def plot(root, output, plots):
    for settings, rows, limits in plots:
        kind = settings["kind"]
        if kind == "cfl":
            plot_cfl(root, output / "cfl", rows, settings, limits)
            continue

        successful = [row for row in rows if row["status"] == "ok"]

        if kind == "profiles":
            groups = grouped(successful, "test", "N")
            for (test, n), group in groups.items():
                data = profiles(root, group)
                folder = output / ("sod" if test == "toro_1" else "toro") / test
                for field in range(len(PROFILE_FIELDS)):
                    profile = folder / f"profile_n{n}_{field + 1}.png"
                    error = folder / f"profile_n{n}_{field + 1}_error.png"
                    plot_profile(data, field, profile, f"N={n}")
                    plot_profile(data, field, error, f"N={n}", error=True)

        elif kind == "convergence":
            groups = grouped(successful, "test")
            for (test,), group in groups.items():
                path = output / "convergence" / test / "error.png"
                plot_error(group, "N", "epsilon", path, "Число ячеек N")

        elif kind == "timing":
            folder = output / "compare"
            test_names = {"toro_1": "sod", "entropy_wave": "smooth"}
            groups = grouped(successful, "test")
            for (test,), group in groups.items():
                test_name = test_names.get(test, test)
                path = folder / f"work_precision_{test_name}.png"
                plot_error(group, "cpu_s", "L1", path, "Время цикла без вывода, с")
