import csv
import math

import matplotlib
matplotlib.use("Agg") # графики без открытия окон

import matplotlib.pyplot as plt
import numpy as np

from calculation import Calculation
from execute_tests import curve_cfl, read_profile, remap_cross
from prepare_tests import PROFILE_FIELDS, SMOOTH_CASES

FIELD_LABELS = ("Плотность", "Скорость", "Давление", "Удельная внутренняя энергия")


def label(row):
    scheme = row["scheme"]

    if row["flux"] != "exact":
        scheme += f" ({row['flux']})"

    cfl = f"CFL={row['CFL']:g}"

    if row["variable_cfl"]:
        cfl = "переменный CFL"

    return f"{scheme}, {cfl}"


def grouped(rows, *keys):
    groups = {}
    for row in rows:
        key = tuple(row[name] for name in keys)

        if key not in groups:
            groups[key] = []
        groups[key].append(row)

    return groups


def profiles(root, rows, compare_flux=False):
    data = []
    for row in rows:
        calc = Calculation.open(root / row["directory"])
        profile = read_profile(calc)
        values = np.column_stack(profile)
        exact = calc.read_csv(root / row["reference"])
        name = row["flux"] if compare_flux else label(row)
        data.append((values, exact, name))
    return data


def save_figure(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    for ax in fig.axes:
        ax.grid(True, color="0.85", linewidth=0.6)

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

    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0)
    save_figure(fig, path)


def level_position(x, density, level, front):
    crossings = []
    for i in range(len(x) - 1):
        left = density[i]
        right = density[i + 1]
        if left >= level > right:
            fraction = (left - level) / (left - right)
            crossings.append(x[i] + fraction * (x[i + 1] - x[i]))

    nearest = None
    for crossing in crossings:
        if nearest is None or abs(crossing - front) < abs(nearest - front):
            nearest = crossing
    return nearest


def sod_widths(data, rows, folder):
    # Положение и плотности по обе стороны точных фронтов Сода при t=0.2.
    contact = (0.685490524, 0.426319428, 0.265573712, 0.55, 0.768)
    shock = (0.850431146, 0.265573712, 0.125, 0.768, 1.0)
    widths = []
    for (values, _, _), row in zip(data, rows):
        result = []
        for front, high, low, xmin, xmax in (contact, shock):
            mask = (values[:, 0] >= xmin) & (values[:, 0] <= xmax)
            x = values[mask, 0]
            rho = values[mask, 1]
            x90 = level_position(x, rho, low + 0.9 * (high - low), front)
            x10 = level_position(x, rho, low + 0.1 * (high - low), front)
            width = None
            if x90 is not None and x10 is not None and x90 < x10:
                width = x10 - x90
            result.append(width)
        widths.append((row["scheme"], row["flux"], row["CFL"], *result))

    with (folder / "widths.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(("scheme", "flux", "CFL", "contact_width", "shock_width"))
        writer.writerows(widths)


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


def plot_error(rows, x_key, error_key, path, xlabel, ylabel=None):
    fig, ax = plt.subplots()
    first_point = None
    last_x = 0

    curves = {}
    for row in rows:
        cfl = curve_cfl(row)
        key = (row["scheme"], row["flux"], cfl)
        if key not in curves:
            curves[key] = []
        curves[key].append(row)

    for group in curves.values():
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
        name = label(group[0])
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
        orders = (1, 2, 3, 5) if path.parent.name == "smooth" else (1, 2)
        for order in orders:
            ax.loglog(n, first_error * (n / first_n)**(-order), "--", label=f"Наклон −{order}")

    ax.set(xlabel=xlabel, ylabel=ylabel or ("Ошибка по плотности" if x_key == "N" else "Ошибка по плотности L1"))
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0)
    save_figure(fig, path)


def write_sod_orders(rows, folder):
    groups = grouped(rows, "scheme", "flux", "CFL")
    with (folder / "orders.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(("scheme", "flux", "CFL", "first_N", "last_N", "mean_order_L1"))
        for key, group in groups.items():
            grids = {row["N"]: row["L1"] for row in group}
            first = min(grids)
            last = max(grids)
            if first < last:
                order = math.log(grids[first] / grids[last]) / math.log(last / first)
                writer.writerow((*key, first, last, order))


def plot_transport(root, output, rows):
    sine = [row for row in rows if row["test"] == "lin_sine"]
    if sine:
        plot_error(sine, "N", "L1", output / "error.png", "Число ячеек N", ylabel="Ошибка L1 по u")

    profiles = [row for row in rows if row["test"] == "adv_step"]
    for (n,), group in grouped(profiles, "N").items():
        fig, ax = plt.subplots()
        for row in group:
            calc = Calculation.open(root / row["directory"])
            x = calc.load("x")
            ax.plot(x, calc.load_layer()["u"], label=row["scheme"])

        exact = Calculation.read_csv(root / group[0]["reference"])
        ax.plot(x, exact["u"], color="black", label="Точное решение")
        ax.set(xlabel="x", ylabel="u", title=f"t=5, N={n}")
        ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), borderaxespad=0)
        save_figure(fig, output / f"profile_n{n}.png")


def plot_cross(root, output, rows):
    for (test, energy), group in grouped(rows, "test", "energy_form").items():
        data = []
        for row in group:
            calc = Calculation.open(root / row["directory"])
            mesh, state = remap_cross(calc)
            centers = (mesh[:-1] + mesh[1:]) / 2
            values = np.column_stack((centers, state["density"], state["velocity"], state["pressure"]))
            exact = calc.read_csv(root / row["reference"])
            data.append((values, exact, row["scheme"]))

        for i, field in enumerate(PROFILE_FIELDS[:3]):
            plot_profile(data, i, output / test / f"{energy}_{field}.png", energy)


def plot(root, output, plots):
    for settings, rows, limits in plots:
        kind = settings["kind"]
        if kind == "cfl":
            plot_cfl(root, output / "cfl", rows, settings, limits)
            continue

        successful = [row for row in rows if row["status"] == "ok"]

        if kind == "transfer":
            plot_transport(root, output / "linear", successful)
        elif kind == "cross":
            plot_cross(root, output / "cross", successful)
        elif kind in ("profiles", "riemann_compare"):
            groups = grouped(successful, "test", "N")
            for (test, n), group in groups.items():
                compare_flux = kind == "riemann_compare"
                data = profiles(root, group, compare_flux=compare_flux)
                if compare_flux:
                    folder = output / "riemann_compare" / test
                else:
                    folder = output / ("sod" if test == "sod" else "toro") / test
                missing = []
                for row in rows:
                    if row["test"] == test and row["N"] == n and row["status"] != "ok":
                        missing.append(row["flux"] if compare_flux else row["scheme"])
                title = f"N={n}"
                if missing:
                    title += "\nПрервались: " + ", ".join(missing)
                for field in range(len(PROFILE_FIELDS)):
                    profile = folder / f"profile_n{n}_{field + 1}.png"
                    error = folder / f"profile_n{n}_{field + 1}_error.png"
                    plot_profile(data, field, profile, title)
                    plot_profile(data, field, error, title, error=True)
                if kind == "profiles" and test == "sod" and n == 200:
                    sod_widths(data, group, folder)

        elif kind == "convergence":
            convergence = []
            for row in successful:
                test = row["test"]
                if test == "entropy_wave" or test in SMOOTH_CASES:
                    test = "smooth"
                convergence.append(dict(row, test=test))
            groups = grouped(convergence, "test")
            for (test,), group in groups.items():
                folder = output / "convergence" / test
                plot_error(group, "N", "L1", folder / "error.png", "Число ячеек N")
                if test == "sod":
                    write_sod_orders(group, folder)

        elif kind == "timing":
            folder = output / "compare"
            test_names = {"smooth_timing": "smooth"}
            groups = grouped(successful, "test")
            for (test,), group in groups.items():
                test_name = test_names.get(test, test)
                path = folder / f"work_precision_{test_name}.png"
                plot_error(group, "cpu_s", "L1", path, "Время цикла без вывода, с")
