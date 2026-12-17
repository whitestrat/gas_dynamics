import argparse
import csv
import math
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np

from prepare_tests import PROFILE_FIELDS, ROOT, read_json, save_csv, write_json

METRICS = ("fallbacks", "time_seconds", "riemann_calls_per_step", "flux_calls_per_step")
TIMING_METRICS = (
    "steps", "step_setup_seconds", "reconstruction_seconds", "predictor_seconds",
    "riemann_seconds", "update_seconds",
)
COLUMNS = (
    "test", "scheme", "N", "CFL", "directory", "status", "epsilon", "tv_exact", "tv_plus",
    "fallbacks", "p_N", "max_error_u", "max_error_p", "time_seconds",
    "riemann_calls_per_step", "flux_calls_per_step", "message",
)


def write_table(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    return np.genfromtxt(path, delimiter=",", names=True, ndmin=1)


def compare_profile(directory, n, config):

    last_layer = None
    last_step = -1

    for path in (directory / "f_xt").glob("*.csv"):

        step = int(path.stem)

        if step > last_step:
            last_step = step
            last_layer = path

    if last_layer is None:
        raise ValueError(f"{directory}: нет слоёв расчёта")

    times = directory / "f_t.csv"
    if times.is_file():
        saved = read_csv(times)
        if not saved.size or not math.isclose(saved["t"][-1], config["time"]["t_end"], rel_tol=1e-12):
            raise ValueError(f"{directory}: последний слой не соответствует t_end")
    elif "latest_step_only" in config["time"]:
        raise ValueError(f"{directory}: нет f_t.csv для проверки t_end")

    final = read_csv(last_layer)
    if "velocity" in final.dtype.names:
        u = final["velocity"]
    else:
        u = final["velicity"]
    rho, p = final["density"], final["pressure"]

    nodes = read_csv(Path(config["mesh"]))["x"]
    centers = (nodes[:-1] + nodes[1:]) / 2
    x = centers
    space = directory / "f_x.csv"
    if space.is_file():
        x = read_csv(space)["x"]

    if (len(final) != n) or (len(x) != n) or not (np.allclose(x, centers, atol=1e-13, rtol=1e-12)):
        raise ValueError("Сетка отличается от эталона")

    if np.any(rho <= 0):
        raise ValueError("Плотность в конечном слое <= 0")

    if np.any(p <= 0):
            raise ValueError("Давление в конечном слое <= 0")

    gamma = config["modules"]["eos_params"]["gamma"]

    profile = np.column_stack((x, rho, u, p, p / ((gamma - 1) * rho)))

    if not np.isfinite(profile).all():
        raise ValueError("Бесконечнае величина в профиле")

    save_csv(directory / "profile.csv", profile, ("x", *PROFILE_FIELDS))

    exact = read_csv(directory / "reference.csv")
    tv_exact = np.sum(np.abs(np.diff(exact["density"])))

    return {
        "epsilon": float(np.mean(np.abs(rho - exact["density"]))),
        "tv_exact": float(tv_exact),
        "tv_plus": float(np.sum(np.abs(np.diff(rho))) - tv_exact),
        "max_error_u": float(np.max(np.abs(u - exact["velocity"]))),
        "max_error_p": float(np.max(np.abs(p - exact["pressure"]))),
    }


def run_program(command, directory):

    process = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, errors="replace")

    log = process.stdout + process.stderr
    (directory / "run.log").write_text(log, encoding="utf-8")

    return process


def run_case(root, bin_dir, run, limits, metrics=METRICS, measure_wall=False):

    directory = root / run["directory"]

    row = {
        "test": run["test"],
        "scheme": run["scheme"],
        "N": run["N"],
        "directory": run["directory"],
        "CFL": run.get("CFL"),
    }

    config = directory / "config.json"

    try:
        if "CFL_from" in run:

            source = run["CFL_from"]
            key = (source["test"], run["scheme"], source["N"])
            cfl = limits[source["series"]].get(key)

            row["CFL"] = cfl
            if cfl is None:
                row.update(status="skipped", message="Допустимый CFL не найден")
                return row

            source_config = config

            if not config.is_file():
                # cтарые прогоны хранят готовые варианты в configs
                source_config = directory / "configs" / f"cfl{cfl}.json"

            settings = read_json(source_config)
            settings["time"]["CFL"] = cfl
            write_json(config, settings)

        program = bin_dir / run.get("executable", "gd1d")

        start = perf_counter()
        process = run_program([str(program), str(config)], directory)
        if measure_wall:
            row["wall_seconds"] = perf_counter() - start

        row["message"] = process.stderr.strip()
        if process.returncode == 0:
            row["status"] = "ok"
        elif process.returncode == 2:
            row["status"] = "breakdown"
        elif process.returncode == 1 and row["message"].startswith("invalid value in cell:"):
            row["status"] = "breakdown"
        else:
            raise RuntimeError(row["message"] or str(process.returncode))

        constants = directory / "c.csv"
        if constants.is_file():
            data = read_csv(constants)
            for name in metrics:
                if data.size and name in data.dtype.names:
                    row[name] = float(data[name][0])

        if row["status"] == "ok":
            row.update(compare_profile(directory, row["N"], read_json(config)))

    except (OSError, ValueError, KeyError, IndexError, RuntimeError) as error:
        row.update(status="error", message=str(error))
        print(f"  {row['directory']}: {error}", flush=True)

    return row


def check_riemann_output(folder, config, expected):
    constants = read_csv(folder / "c.csv")
    if len(constants) != 1:
        raise ValueError("В c.csv должна быть одна строка")
    for name, value in expected.items():
        actual = constants[name][0]
        if not math.isclose(actual, value, rel_tol=1e-8, abs_tol=1e-12):
            raise ValueError(f"{name}: получено {actual}, ожидается {value}")

    mesh = read_csv(Path(config["mesh"]))["x"]
    if not np.array_equal(read_csv(folder / "f_x.csv")["x"], mesh):
        raise ValueError("Координаты в f_x.csv отличаются от входной сетки")

    time = config["time"]
    layers = sorted((folder / "f_xt").glob("*.csv"))
    if len(layers) != time["N"]:
        raise ValueError("Неверное число слоёв в f_xt")
    times = read_csv(folder / "f_t.csv")["t"]
    if len(times) != time["N"] or not np.allclose(
        times, np.linspace(0.0, time["t_end"], time["N"]), rtol=1e-12, atol=1e-14
    ):
        raise ValueError("В f_t.csv неверные времена слоёв")

    for path in layers:
        layer = read_csv(path)
        fields = np.column_stack([layer[name] for name in PROFILE_FIELDS[:3]])
        if len(layer) != len(mesh) or not np.isfinite(fields).all():
            raise ValueError(f"Некорректный профиль в {path.name}")
        if np.any(layer["density"] <= 0) or np.any(layer["pressure"] <= 0):
            raise ValueError(f"Неположительная плотность или давление в {path.name}")


def run_checks(folder, program, settings):
    row = {"test": program.name, "status": "ok", "message": ""}
    config = folder / "config.json"
    command = [str(program)]
    if settings.get("case"):
        command.append(str(config))

    try:
        process = run_program(command, folder)
        print(process.stdout + process.stderr, end="", flush=True)

        if process.returncode:
            raise ValueError(f"Код выхода {process.returncode}, подробности в {folder / 'run.log'}")
        if settings.get("case"):
            check_riemann_output(folder, read_json(config), settings["expected"])
    except (OSError, ValueError, KeyError) as error:
        row.update(status="failed", message=str(error))
        print(f"  {program.name}: {error}", flush=True)

    write_json(folder / "result.json", row)
    return row


def add_orders(rows):

    errors = {}

    for row in rows:
        if row["status"] == "ok":
            key = (row["test"], row["scheme"], row["CFL"], row["N"])
            errors[key] = row["epsilon"]

    for row in rows:
        key = (row["test"], row["scheme"], row["CFL"], 2 * row["N"])

        coarse = row.get("epsilon", 0) # ошибка по плотности на сетке N
        fine = errors.get(key, 0) # ошибка по плотности на сетке 2N

        if coarse > 0 and fine > 0:
            row["p_N"] = math.log2(coarse / fine)


def write_cfl_table(path, runs):

    cfl_values = set() # инициализация множества
    table = {}

    for run in runs:
        test, cfl = run["test"], run["CFL"]
        cfl_values.add(cfl)

        if test not in table:
            table[test] = {}

        value = run["status"]

        if value == "ok":
            value = f"{run['epsilon']:.8g} | {run['tv_plus']:.8g} | {run.get('fallbacks', '')}"

        table[test][cfl] = value

    columns = ["test"]
    for cfl in sorted(cfl_values):
        columns.append(f"CFL={cfl:g}")

    rows = []

    for test, values in table.items():
        row = {"test": test}
        for cfl, value in values.items():
            row[f"CFL={cfl:g}"] = value
        rows.append(row)

    write_table(path, columns, rows)


def summarize_cfl(folder, rows, settings):

    limits = {}
    groups = {}

    for row in rows:

        test, scheme, n, cfl = row["test"], row["scheme"], row["N"], row["CFL"]
        group = (scheme, n)

        if group not in groups:
            groups[group] = []
        groups[group].append(row)

        if test not in settings["limit_tests"]:
            continue

        key = (test, scheme, n)
        if key not in limits:
            limits[key] = None

        if row["status"] == "ok":
            tolerance = settings["tv_tolerance"] * row["tv_exact"]
            if row["tv_plus"] <= tolerance and (limits[key] is None or cfl > limits[key]):
                limits[key] = cfl

    chosen = []

    for (test, scheme, n), cfl in sorted(limits.items()):

        chosen.append(dict(test=test, scheme=scheme, N=n, CFLmax=cfl))

        label = "не найден"
        if cfl is not None:
            label = str(cfl)

        print(f"  {test}, {scheme}, N={n}: CFLmax {label}")

    write_table(folder / "cfl_limits.csv", ("test", "scheme", "N", "CFLmax"), chosen)

    for (scheme, n), runs in groups.items():
        write_cfl_table(folder / f"{scheme}_n{n}.csv", runs)

    return limits


def execute(root):

    manifest = read_json(root / "manifest.json")
    limits = {}
    bin_dir = Path(manifest["bin_dir"])
    success = True

    for plan in manifest["series"]:

        name, settings = plan["name"], plan["settings"]
        kind = settings["kind"]
        folder = root / name

        print(f"{name}: запуск серии.", flush=True)

        if kind == "checks":
            result = run_checks(folder, bin_dir / settings["executable"], settings)
            rows = [result]
            columns = result.keys()
        else:
            columns = COLUMNS
            metrics = METRICS
            if kind == "timing":
                columns += TIMING_METRICS
                metrics += TIMING_METRICS
            measure_wall = kind == "timing" and manifest.get("solver_format") == "archive7"
            if measure_wall:
                columns += ("wall_seconds",)
            rows = []

            for run in plan["runs"]:
                row = run_case(root, bin_dir, run, limits, metrics, measure_wall)
                rows.append(row)


            if kind == "cfl":
                limits[name] = summarize_cfl(folder, rows, settings)

            elif kind == "convergence":
                add_orders(rows)

            for row in rows:
                write_json(root / row["directory"] / "result.json", row)

        summary_path = folder / "summary.csv"
        write_table(summary_path, columns, rows)

        counts = {}

        for row in rows:
            status = row["status"]
            counts[status] = counts.get(status, 0) + 1

        summary = []

        for status, count in sorted(counts.items()):
            summary.append(f"{status}={count}")

        print(f"{name}: {', '.join(summary)}. Таблица {summary_path}", flush=True)
        if counts.get("failed") or counts.get("error"):
            success = False

    return success


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--run-dir", type=Path, required=True)
    args = parser.parse_args()
    try:
        return 0 if execute(args.run_dir.resolve()) else 1
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"Выполнение тестов: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
