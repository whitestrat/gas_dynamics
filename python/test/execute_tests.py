import csv
import math
import platform
from pathlib import Path
from time import perf_counter

import numpy as np

from calculation import Calculation
from prepare_tests import write_json

TABLE_COLUMNS = (
    "scheme", "flux", "test", "N", "CFL", "t_end", "L1", "Linf", "cpu_s", "steps", "TV_growth",
    "series", "case", "status", "directory", "reference", "message", "p_star", "u_star",
    "epsilon", "tv_exact", "tv_plus", "CFLmax", "p_N", "max_error_u", "max_error_p",
    "wall_seconds", "energy_form", "energy_balance",
)

# Названия задач в сводной таблице.
TEST_NAMES = {
    "entropy_wave": "smooth",
}


def read_profile(calc):
    final = calc.load_layer()
    rho = final["density"]
    u = final["velocity"]
    p = final["pressure"]

    if np.any(rho <= 0) or np.any(p <= 0):
        raise ValueError(f"{calc.path}: неположительная плотность или давление")

    gamma = calc.task.modules["eos_params"]["gamma"]
    energy = p / ((gamma - 1) * rho)
    return calc.load("x"), rho, u, p, energy


def compare_profile(calc, n, reference):
    task = calc.task
    times = calc.load("t")
    if not times.size or not math.isclose(times[-1], task.time["t_end"], rel_tol=1e-12):
        raise ValueError(f"{calc.path}: последний слой не соответствует t_end")

    profile = read_profile(calc)
    x, rho, u, p, _ = profile
    nodes = calc.read_csv(task.mesh)["x"]
    centers = (nodes[:-1] + nodes[1:]) / 2
    if len(rho) != n or len(x) != n or not np.allclose(x, centers, atol=1e-13, rtol=1e-12):
        raise ValueError(f"{calc.path}: сетка отличается от эталона")
    finite = np.isfinite(profile)
    if not finite.all():
        raise ValueError(f"{calc.path}: неконечная величина в профиле")

    exact = calc.read_csv(reference)
    cell_widths = np.diff(nodes)
    error_rho = np.abs(rho - exact["density"])
    tv_exact = np.sum(np.abs(np.diff(exact["density"])))

    return {
        "epsilon": float(np.mean(error_rho)),
        "L1": float(np.sum(error_rho * cell_widths)),
        "Linf": float(np.max(error_rho)),
        "tv_exact": float(tv_exact),
        "tv_plus": float(np.sum(np.abs(np.diff(rho))) - tv_exact),
        "max_error_u": float(np.max(np.abs(u - exact["velocity"]))),
        "max_error_p": float(np.max(np.abs(p - exact["pressure"]))),
    }


def errors(error, widths):
    return {"L1": float(np.sum(error * widths)), "Linf": float(np.max(error))}


def compare_transport(calc, reference, test):
    nodes = calc.read_csv(calc.task.mesh)["x"]
    widths = np.diff(nodes)
    error = np.abs(calc.load_layer()["u"] - calc.read_csv(reference)["u"])

    if not np.all(np.isfinite(error)):
        raise ValueError(f"{calc.path}: неконечное решение")
    if test == "lin_sine":
        return errors(error, widths)

    # Ступенька и профиль sin² занимают разные части области.
    step = (nodes[:-1] + nodes[1:]) / 2 < 0.4
    return dict(errors(error[step], widths[step]), sin2=errors(error[~step], widths[~step]))


def remap_cross(calc):
    layer = calc.load_layer()
    mesh = calc.read_csv(calc.task.mesh)["x"]
    nodes = np.r_[layer["x_left"], layer["x_right"][-1]]
    widths = np.diff(nodes)

    if np.any(widths <= 0):
        raise ValueError(f"{calc.path}: узлы движущейся сетки пересеклись")

    # Интеграл переносится с движущейся сетки на исходную.
    values = {}
    for field in ("density", "velocity", "pressure"):
        u = layer[field]
        integral = np.r_[0.0, np.cumsum(u * widths)]
        mapped = np.interp(mesh, nodes, integral)

        # За пределами движущейся сетки берём крайнее значение.
        mapped += u[0] * np.minimum(0, mesh - nodes[0])
        mapped += u[-1] * np.maximum(0, mesh - nodes[-1])
        values[field] = np.diff(mapped) / np.diff(mesh)
    return mesh, values


def compare_cross(calc, reference):
    mesh, state = remap_cross(calc)
    exact = calc.read_csv(reference)
    error = np.abs(state["density"] - exact["density"])
    return dict(errors(error, np.diff(mesh)), energy_balance=float(calc.load("energy_balance")[-1]))


def save_log(process, directory):
    log = process.stdout + process.stderr
    if process.returncode:
        log += f"\nКод выхода: {process.returncode}\n"
    if log:
        path = directory / "run.log"
        path.write_text(log, encoding="utf-8")


def run_case(root, bin_dir, run, limits, measure_time):
    directory = root / run["directory"]

    row = {
        "test": run["test"],
        "scheme": run["scheme"],
        "N": run["N"],
        "directory": run["directory"],
        "CFL": run.get("CFL"),
        "variable_cfl": run["variable_cfl"],
        "reference": run["reference"],
    }

    try:
        config = run["config"]
        # В серии 5 можно взять CFL из результатов серии 3.
        if "CFL_from" in run:
            source = run["CFL_from"]
            key = (source["test"], run["scheme"], source["N"])
            cfl = limits[source["series"]].get(key)

            row["CFL"] = cfl
            if cfl is None:
                row.update(status="skipped", message="Допустимый CFL не найден")
                return row

            config["time"]["CFL"] = cfl
            write_json(directory / "config.json", config)

        calc = Calculation.from_config(directory, config)
        row["flux"] = calc.task.modules.get("riemann_solver", "none")
        row["t_end"] = calc.task.time["t_end"]
        if "energy_form" in run:
            row["energy_form"] = run["energy_form"]

        start = perf_counter() if measure_time else None
        process = calc.run(bin_dir, check=False, capture_output=True)
        if start is not None:
            row["wall_seconds"] = perf_counter() - start
        save_log(process, directory)

        row["message"] = process.stderr.strip()
        invalid_cell = process.returncode == 1 and row["message"].startswith("invalid value in cell:")
        if process.returncode == 0:
            row["status"] = "ok"
        elif process.returncode == 2 or invalid_cell:
            row["status"] = "breakdown"
        else:
            message = row["message"] or f"Код выхода {process.returncode}"
            row.update(status="error", message=message)
            return row

        constants = directory / "c.csv"
        if constants.is_file():
            values = calc.read_csv(constants)[0]
            row["cpu_s"] = float(values["cpu_s"])
            row["steps"] = int(values["steps"])
            if "TV_growth" in values.dtype.names:
                row["TV_growth"] = float(values["TV_growth"])

        if row["status"] == "ok":
            reference = root / run["reference"]
            if calc.task.type in ("transfer", "cross_test"):
                if not math.isclose(calc.load("t")[-1], row["t_end"], rel_tol=1e-12):
                    raise ValueError(f"{directory}: расчёт не дошёл до t_end")
            if calc.task.type == "transfer":
                row.update(compare_transport(calc, reference, row["test"]))
            elif calc.task.type == "cross_test":
                row.update(compare_cross(calc, reference))
            else:
                row.update(compare_profile(calc, row["N"], reference))
            if measure_time and "cpu_s" not in row:
                raise ValueError(f"{directory}: для замера нужен cpu_s в c.csv")

    except (OSError, ValueError, KeyError, IndexError, RuntimeError) as error:
        row.update(status="error", message=str(error))

    return row


def check_riemann_output(calc, check):
    times = calc.load("t")
    if len(times) != 1 or not math.isclose(times[0], calc.task.time["t_end"], rel_tol=1e-12):
        raise ValueError("Ожидается один слой в момент t_end")

    nodes = calc.read_csv(calc.task.mesh)["x"]
    centers = (nodes[:-1] + nodes[1:]) / 2
    x, rho, u, p, _ = read_profile(calc)
    if not np.array_equal(x, centers):
        raise ValueError("В f_x.csv ожидаются центры ячеек")
    if not np.isfinite([rho, u, p]).all() or len(calc.layer_paths()) != 1:
        raise ValueError("Некорректный конечный профиль")

    if "samples" in check:
        # В каждой строке заданы индекс ячейки от нуля и значения rho, u, p в её центре.
        for i, density, velocity, pressure in check["samples"]:
            for name, actual, expected in zip(("rho", "u", "p"),
                                             (rho[i], u[i], p[i]),
                                             (density, velocity, pressure)):
                if not math.isclose(actual, expected, rel_tol=1e-8, abs_tol=1e-10):
                    raise ValueError(f"{name}, ячейка {i}, x={x[i]:g}: получено {actual}, ожидается {expected}")
        return {}

    # Точка Сода между хвостом разрежения и контактным разрывом.
    i = np.argmin(np.abs(x - check["sample_x"]))
    values = {"p_star": float(p[i]), "u_star": float(u[i])}
    for name, expected in check["expected"].items():
        if not math.isclose(values[name], expected, rel_tol=1e-8, abs_tol=1e-12):
            raise ValueError(f"{name}: получено {values[name]}, ожидается {expected}")
    return values


def conserved_totals(rho, u, p, widths, gamma):
    momentum = rho * u
    energy = p / (gamma - 1) + momentum * u / 2
    return np.array([np.sum(rho * widths), np.sum(momentum * widths),
                     np.sum(energy * widths)])


# CHECK: TEST_CONSERVATION
def check_conservation(calc):
    time = calc.load("t")
    if len(time) == 0 or not math.isclose(time[-1], calc.task.time["t_end"], rel_tol=1e-12):
        raise ValueError("Расчёт не дошёл до t_end")

    initial = calc.read_csv(calc.task.initial_state_path)
    nodes = calc.read_csv(calc.task.mesh)["x"]
    widths = np.diff(nodes)
    gamma = calc.task.modules["eos_params"]["gamma"]
    if calc.task.initial_state_layout == "points":
        before = np.zeros(3)
        for offset, weight in enumerate((5, 8, 5), start=1):
            values = initial[offset::4]
            totals = conserved_totals(values["rho"], values["u"], values["P"], widths, gamma)
            before += weight / 18 * totals
    else:
        before = conserved_totals(initial["rho"], initial["u"], initial["P"], widths, gamma)

    _, rho, u, p, _ = read_profile(calc)
    after = conserved_totals(rho, u, p, widths, gamma)

    for name, old, new in zip(("масса", "импульс", "полная энергия"), before, after):
        if not math.isclose(new, old, rel_tol=1e-11, abs_tol=1e-13):
            raise ValueError(f"{name}: до расчёта {old:.16g}, после {new:.16g}")


def run_check(root, bin_dir, check):
    program = bin_dir / check["executable"]
    folder = root / check["directory"]
    row = {
        "test": check.get("case", program.name),
        "scheme": program.name,
        "status": "ok",
        "message": "",
        "directory": check["directory"],
    }

    if check.get("conservation"):
        row["test"] = "conservation"

    try:
        calc = check["calculation"]
        process = calc.run(bin_dir, check=False, capture_output=True)

        save_log(process, folder)
        if process.returncode:
            message = f"Код выхода {process.returncode}, подробности в {folder / 'run.log'}"
            row.update(status="failed", message=message)
            return row

        row["t_end"] = calc.task.time["t_end"]
        if check.get("conservation"):
            check_conservation(calc)
        else:
            row.update(check_riemann_output(calc, check))
    except (OSError, ValueError, KeyError, IndexError, RuntimeError) as error:
        row.update(status="failed", message=str(error))

    return row


def curve_cfl(row):
    # При переменном CFL точки всех сеток входят в одну кривую для схемы.
    if row["variable_cfl"]:
        return None
    return row["CFL"]


def add_orders(rows):
    groups = {}
    for row in rows:
        if row["status"] != "ok":
            continue

        cfl = curve_cfl(row)
        key = (row["test"], row["scheme"], cfl)
        if key not in groups:
            groups[key] = {}
        groups[key][row["N"]] = row

    for grids in groups.values():
        for n, row in grids.items():
            finer = grids.get(2 * n)
            if finer is None:
                continue

            coarse = row["epsilon"]
            fine = finer["epsilon"]
            if coarse > 0 and fine > 0:
                row["p_N"] = math.log2(coarse / fine)


def summarize_cfl(rows, settings):
    limits = {}

    for row in rows:
        test, scheme, n, cfl = row["test"], row["scheme"], row["N"], row["CFL"]
        if test not in settings["limit_tests"]:
            continue

        key = (test, scheme, n)
        if key not in limits:
            limits[key] = None

        if row["status"] == "ok":
            tolerance = settings["tv_tolerance"] * row["tv_exact"]
            if row["tv_plus"] <= tolerance and (limits[key] is None or cfl > limits[key]):
                limits[key] = cfl

    for (test, scheme, n), cfl in sorted(limits.items()):
        label = "не найден" if cfl is None else str(cfl)
        print(f"  {test}, {scheme}, N={n}: CFLmax {label}")

    for row in rows:
        key = (row["test"], row["scheme"], row["N"])
        if key in limits:
            row["CFLmax"] = limits[key]

    return limits


def table_row(row, series, prefix):
    source = row["test"]
    record = dict(row, series=series, case=source, test=TEST_NAMES.get(source, source))
    record.pop("variable_cfl", None)
    if row["scheme"] == "godunov_kolgan":
        record["scheme"] = "gk"
    for field in ("directory", "reference"):
        if row.get(field):
            path = prefix / row[field]
            record[field] = path.as_posix()
    return record


def write_result_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=TABLE_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def machine_description(bin_dir):
    model = platform.processor() or platform.machine()
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        text = cpuinfo.read_text(encoding="utf-8")
        for line in text.splitlines():
            if line.startswith("model name"):
                _, value = line.split(":", 1)
                model = value.strip()
                break

    lines = [f"cpu = {model}", f"os = {platform.platform()}", "threads = 1"]
    for folder in bin_dir.parents:
        cache = folder / "CMakeCache.txt"
        if cache.is_file():
            text = cache.read_text(encoding="utf-8")
            for line in text.splitlines():
                if line.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_COMPILER:", "CMAKE_CXX_FLAGS_RELEASE:")):
                    key, value = line.split("=", 1)
                    lines.append(f"{key.split(':')[0]} = {value}")
            break
    return "\n".join(lines) + "\n"


def run_summary(rows):
    correct = 0
    interrupted = 0
    skipped = 0
    for row in rows:
        status = row["status"]
        if status == "ok":
            correct += 1
        elif status == "skipped":
            skipped += 1
        else:
            interrupted += 1

    summary = f"корректно: {correct}, прервалось: {interrupted}"
    if skipped:
        summary += f", пропущено: {skipped}"
    return summary


def execute(root, plans, bin_dir, output, *, calculate_only=False):
    limits = {}
    plots = []
    calculations = []
    checks = []
    table_rows = []
    failed = False
    prefix = root.relative_to(output)

    for plan in plans:
        name = plan["name"]
        settings = plan["settings"]
        kind = settings["kind"]
        title = "Серия 1 (Риман)" if name == "riemann" else f"Серия {name.removeprefix('part')}"
        print(f"{title} запущена.")

        rows = []
        if kind == "checks":
            for check in plan["checks"]:
                rows.append(run_check(root, bin_dir, check))
        else:
            for run in plan["runs"]:
                row = run_case(root, bin_dir, run, limits, measure_time=kind == "timing")

                # Две области одного профиля записываются отдельными строками.
                sin2 = row.pop("sin2", None)
                rows.append(row)
                if sin2 is not None:
                    rows.append(dict(row, **sin2, test="adv_sin2"))

        if kind == "cfl":
            limits[name] = summarize_cfl(rows, settings)
        elif kind == "convergence":
            add_orders(rows)

        counted = [row for row in rows if row["test"] != "adv_sin2"]
        records = [table_row(row, name, prefix) for row in rows]
        write_result_table(root / name / "summary.csv", records)
        if kind == "checks":
            checks.extend(rows)
        else:
            calculations.extend(counted)
            if rows:
                plots.append((settings, rows, limits.get(name)))
            if not calculate_only:
                table_rows.extend(row for row in records if row["status"] != "skipped")
                write_result_table(output / "table.csv", table_rows)
        if kind == "timing":
            description = machine_description(bin_dir)
            path = root / "machine.txt"
            path.write_text(description, encoding="utf-8")
            if not calculate_only:
                path = output / "compare" / "machine.txt"
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(description, encoding="utf-8")

        if any(row["status"] in ("failed", "error") for row in rows):
            failed = True
        print(f"{title} завершена — {run_summary(counted)}.")

    summary = []
    for label, rows in (("расчёты", calculations), ("проверки", checks)):
        if rows:
            summary.append(f"{label} — {run_summary(rows)}")
    return plots, ", ".join(summary), failed
