import argparse
import csv
import json
import subprocess
from pathlib import Path

import numpy as np

from calculation import BIN_DIR
from godunov_test_plots import EXACT_FILE, INPUTS_FOLDER, NODES_FILE, PROFILE_FILE
from godunov_test_plots import plot_series
from mesh_1d import Mesh1d


# пути к проекту и данным тестов
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "tests/godunov"
TORO_CONFIG = OUT / "toro.json"

# имена файлов и таблиц
INITIAL_FILE = "initial_state.csv"
CONFIG_FILE = "config.json"
RESULT_FILE = "result.json"
CONSTANTS_FILE = "c.csv"
RUN_LOG = "run.log"
BREAKDOWN_CODE = 2
LAYERS_FOLDER = "f_xt"
CFL_LIMITS_FILE = "cfl_limits.csv"
SERIES_TABLE = "part{part}.csv"
SWEEP_TABLE = "part3_{scheme}_n{n}.csv"

# схемы и названия тестов
SCHEMES = ("godunov", "godunov_kolgan", "gkr")
TORO_TESTS = ("toro_1", "toro_2", "toro_3", "toro_4", "toro_5")
CFL_TESTS = TORO_TESTS[:4]
SMOOTH = "entropy_wave"

# параметры серий из частей 2–5
PROFILE_GRID, PROFILE_CFL = 200, 0.45
CFL_REFERENCE_GRID = 400
SWEEP_GRIDS = {200: CFL_TESTS, 400: TORO_TESTS, 800: CFL_TESTS}
CFL_VALUES = (0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1)
TV_TOLERANCE = 0.02
REFINEMENT_GRIDS = (100, 200, 400, 800, 1600)
TORO_ORDER_CFLS = {"godunov": (0.45, 0.9), "godunov_kolgan": (0.3, 0.45), "gkr": (0.45, 0.9)}
SMOOTH_GRIDS = (25, 50, 100, 200, 400, 800, 1600)
SMOOTH_CFLS = (0.3, 0.5, 0.9)
TIMING_TORO_TEST = "toro_1"
TIMING_TESTS = (TIMING_TORO_TEST, SMOOTH)
TIMING_GRIDS = (100, 200, 400, 800, 1600, 3200)

# расчётная область, гладкая волна и параметры решателя
DOMAIN = (0.0, 1.0)
X0 = 0.5
SMOOTH_TIME = 1.0
SMOOTH_DENSITY = 1.0
SMOOTH_AMPLITUDE = 0.2
SMOOTH_VELOCITY = 1.0
SMOOTH_PRESSURE = 1.0
TORO_BOUNDARY = "zero_gradient"
SMOOTH_BOUNDARY = "periodic"
RIEMANN_PARAMS = {"eps": 1e-6, "max_iter": 100}

# порядок величин и столбцов в таблицах
STATE_FIELDS = ("density", "velocity", "pressure")
FIELDS = ("density", "velocity", "pressure", "internal_energy")
PROFILE_HEADER = ",".join(FIELDS)
SOLVER_METRICS = (
    "fallbacks", "time_seconds", "riemann_calls_per_step", "flux_calls_per_step",
)
LIMIT_COLUMNS = ("test", "scheme", "N", "CFLmax")
SUMMARY_COLUMNS = (
    "test", "scheme", "N", "CFL", "directory", "status",
    "epsilon", "tv_exact", "tv_plus", "fallbacks", "p_N",
    "max_error_u", "max_error_p", "time_seconds",
    "riemann_calls_per_step", "flux_calls_per_step",
)


# параметры запусков для каждой части задания
def series(part, limits):
    if part == 2:
        for test in TORO_TESTS:
            for scheme in SCHEMES:
                yield test, scheme, PROFILE_GRID, PROFILE_CFL
    elif part == 3:
        for n, tests in SWEEP_GRIDS.items():
            for test in tests:
                for scheme in SCHEMES:
                    for cfl in CFL_VALUES:
                        yield test, scheme, n, cfl
    elif part == 4:
        for scheme in SCHEMES:
            for test in TORO_TESTS:
                for cfl in TORO_ORDER_CFLS[scheme]:
                    for n in REFINEMENT_GRIDS:
                        yield test, scheme, n, cfl
            for cfl in SMOOTH_CFLS:
                for n in SMOOTH_GRIDS:
                    yield SMOOTH, scheme, n, cfl
    elif part == 5:
        for scheme in SCHEMES:
            for test in TIMING_TESTS:
                for n in TIMING_GRIDS:
                    yield test, scheme, n, limits.get(scheme)


# сетка и начальные условия для теста и числа ячеек
def prepare_inputs(directory, test, n, case):
    mesh = Mesh1d(*DOMAIN, n)
    mesh.write(directory)
    nodes = mesh.nodes
    if test == SMOOTH:
        # средняя плотность по ячейкам через интеграл синуса
        cosines = np.cos(2.0 * np.pi * nodes)
        integral = (cosines[:-1] - cosines[1:]) / (2.0 * np.pi)
        density = SMOOTH_DENSITY + SMOOTH_AMPLITUDE * integral / np.diff(nodes)
        initial = np.column_stack((
            density, np.full(n, SMOOTH_VELOCITY), np.full(n, SMOOTH_PRESSURE),
        ))
    else:
        # выбираем начальное состояние по положению центра ячейки
        centers = (nodes[:-1] + nodes[1:]) / 2.0
        initial = np.where(centers[:, None] < X0, case["left"], case["right"])

    np.savetxt(directory / INITIAL_FILE, initial, delimiter=",", header="rho,u,P", comments="")


# запись конфига одного расчёта
def write_config(directory, inputs, run, case):
    boundary = {"type": case["boundary"], "params": {}}
    config = {
        "type": "gd1d",
        "path": str(directory.resolve()),
        "mesh": str((inputs / NODES_FILE).resolve()),
        "initial_state": str((inputs / INITIAL_FILE).resolve()),
        "boundary": {"left": boundary, "right": boundary},
        # для тестов сохраняем только конечный слой
        "time": {"t_end": case["time"], "CFL": run["CFL"], "save_steps": False},
        "modules": {
            "solver": run["scheme"],
            "eos": "ideal_gas",
            "eos_params": {"gamma": case["gamma"]},
            "riemann_solver": "exact",
            "riemann_params": RIEMANN_PARAMS,
        },
    }

    path = directory / CONFIG_FILE
    path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    return path


# запуск gd1d и чтение его диагностики
def run_scheme(config_path, bin_dir):
    process = subprocess.run(
        [str(bin_dir / "gd1d"), str(config_path.resolve())], cwd=ROOT,
        capture_output=True, text=True,
    )
    # записываем вывод программы в журнал
    directory = config_path.parent
    log = directory / RUN_LOG
    log.write_text(process.stdout + process.stderr, encoding="utf-8")

    if process.returncode not in (0, BREAKDOWN_CODE):
        raise RuntimeError(f"Ошибка запуска gd1d (код {process.returncode}). См. {log}")

    # код 2 обозначает остановку расчёта
    status = "ok" if process.returncode == 0 else "breakdown"
    constants = np.genfromtxt(directory / CONSTANTS_FILE, delimiter=",", names=True)
    result = {"status": status, "message": process.stderr.strip()}
    for field in SOLVER_METRICS:
        result[field] = float(constants[field])
    return result


# эталонные средние по ячейкам
def exact_profile(inputs, run, case, bin_dir):
    gamma = case["gamma"]
    if run["test"] == SMOOTH:
        # после одного периода волна совпадает с начальным профилем
        initial = np.loadtxt(inputs / INITIAL_FILE, delimiter=",", skiprows=1)
        energy = initial[:, 2] / ((gamma - 1.0) * initial[:, 0])
        exact = np.column_stack((initial, energy))
    else:
        # передаём параметры программе эталона через стандартный ввод
        args = (run["N"], gamma, case["time"], X0, *DOMAIN, *case["left"], *case["right"])
        process = subprocess.run(
            [str(bin_dir / "godunov_reference")], input=" ".join(map(str, args)),
            capture_output=True, text=True, check=True,
        )
        exact = np.loadtxt(process.stdout.splitlines(), delimiter=",")

    path = inputs / EXACT_FILE
    np.savetxt(path, exact, delimiter=",", header=PROFILE_HEADER, comments="")
    return exact


# чтение последнего слоя и запись профиля с внутренней энергией
def save_final_profile(directory, n, gamma):
    layers = directory / LAYERS_FOLDER
    # имена файлов содержат номера шагов, выбираем наибольший
    final_layer = max(layers.glob("*.csv"), key=lambda path: int(path.stem), default=None)
    if final_layer is None:
        raise FileNotFoundError(f"В {layers} нет слоёв расчёта")

    data = np.genfromtxt(final_layer, delimiter=",", names=True)
  
    rho, velocity, pressure = data["density"], data["velicity"], data["pressure"]
    energy = pressure / ((gamma - 1.0) * rho)
    profile = np.column_stack((rho, velocity, pressure, energy))
    np.savetxt(directory / PROFILE_FILE, profile, delimiter=",", header=PROFILE_HEADER, comments="")
    return profile


# подготовка, запуск и сравнение одного расчёта
def run_case(part, run, case, grids, bin_dir):
    test, scheme = run["test"], run["scheme"]
    n, cfl = run["N"], run["CFL"]
    key = (test, n)
    inputs = OUT / test / INPUTS_FOLDER / f"n{n}"

    # одна сетка для всех запусков теста с данным n
    if key not in grids:
        prepare_inputs(inputs, test, n, case)
        grids[key] = None

    # при повторном запуске создаём папку с новым номером
    cfl_label = "pending" if cfl is None else str(cfl)
    base = OUT / test / f"part{part}" / scheme / f"n{n}_cfl{cfl_label}"

    directory = base

    # создаем отдельную папку для каждого следующего рана
    number = 2
    while directory.exists():
        directory = base.with_name(f"{base.name}_run{number}")
        number += 1
    directory.mkdir(parents=True)

    config_path = write_config(directory, inputs, run, case)

    # без CFL тест на время пропускается
    if cfl is None:
        result = {"status": "skipped", "message": "Для замеров пока нет допустимого CFL."}
    else:
        result = run_scheme(config_path, bin_dir)

    # сохраняем статус и диагностику отдельного запуска
    message = result.pop("message", "")
    row = {**run, "directory": directory.relative_to(OUT).as_posix(), **result}
    record = {**row, "message": message}
    result_path = directory / RESULT_FILE
    result_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    
    # сравнение с эталоном только при завершившихся расчетах
    if row["status"] != "ok":
        return row

    # читаем расчёт и при необходимости вычисляем эталон
    profile = save_final_profile(directory, n, case["gamma"])
    if grids[key] is None:
        grids[key] = exact_profile(inputs, run, case, bin_dir)

    # ошибка и полная вариация плотности
    rho, velocity, pressure, _ = profile.T
    exact_rho = grids[key][:, 0]
    row["epsilon"] = np.mean(np.abs(rho - exact_rho))
    row["tv_exact"] = np.sum(np.abs(np.diff(exact_rho)))
    row["tv_plus"] = np.sum(np.abs(np.diff(rho))) - row["tv_exact"]
    if test == SMOOTH:
        # отклонения скорости и давления от постоянных значений
        row["max_error_u"] = np.max(np.abs(velocity - SMOOTH_VELOCITY))
        row["max_error_p"] = np.max(np.abs(pressure - SMOOTH_PRESSURE))
    return row


# порядок сходимости по ошибкам на сетках n и 2n
def add_orders(rows):
    errors = {}
    for row in rows:
        key = (row["test"], row["scheme"], row["CFL"], row["N"])
        errors[key] = row.get("epsilon", 0)

    for row in rows:
        test, scheme, cfl, n = row["test"], row["scheme"], row["CFL"], row["N"]
        coarse = errors[test, scheme, cfl, n]
        fine = errors.get((test, scheme, cfl, 2 * n), 0)
        if coarse > 0 and fine > 0:
            row["p_N"] = np.log2(coarse / fine)


# наибольший допустимый CFL для каждого теста, схемы и сетки
def cfl_limits(rows):
    limits = {}
    for row in rows:
        if row["test"] not in CFL_TESTS:
            continue
        key = (row["test"], row["scheme"], row["N"])
        previous = limits.setdefault(key, None)
        # учитываем расчёты, прошедшие критерий полной вариации
        if row["status"] == "ok" and row["tv_plus"] <= TV_TOLERANCE * row["tv_exact"]:
            if previous is None or row["CFL"] > previous:
                limits[key] = row["CFL"]
    return [
        {"test": test, "scheme": scheme, "N": n, "CFLmax": value}
        for (test, scheme, n), value in sorted(limits.items())
    ]


# число куранта теста торо 1 на сетке n=400 для замеров времени
def timing_limits():
    path = OUT / CFL_LIMITS_FILE
    if not path.is_file():
        return {}

    limits = {}
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["test"] == TIMING_TORO_TEST and int(row["N"]) == CFL_REFERENCE_GRID:
                if row["CFLmax"]:
                    limits[row["scheme"]] = float(row["CFLmax"])
    return limits


# запись таблицы с заданным порядком столбцов
def write_table(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


# таблицы перебора: строки — тесты, столбцы — значения CFL
def write_sweep_tables(rows):
    tables = {}
    for run in rows:
        key = (run["scheme"], run["N"])
        table = tables.setdefault(key, {})  # таблица для схемы и сетки
        test = run["test"]
        row = table.setdefault(test, {"test": test})

        value = run["status"]
        if value == "ok":
            error, tv = run["epsilon"], run["tv_plus"]
            replacements = run.get("fallbacks", "")
            # ошибка плотности, лишняя вариация и число замен
            value = f"{error:.8g} | {tv:.8g} | {replacements}"
        row[f"CFL={run['CFL']:g}"] = value

    columns = ["test", *(f"CFL={cfl:g}" for cfl in CFL_VALUES)]
    for scheme in SCHEMES:
        for n, tests in SWEEP_GRIDS.items():
            name = SWEEP_TABLE.format(scheme=scheme, n=n)
            table = tables[scheme, n]
            write_table(OUT / name, columns, (table[test] for test in tests))


# запуск серий и сохранение результатов
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("part", choices=("2", "3", "4", "5", "all"))
    parser.add_argument("--bin-dir", type=Path, default=BIN_DIR)
    args = parser.parse_args()
    bin_dir = args.bin_dir.resolve()

    # проверяем программы и начальные данные
    for name in ("gd1d", "godunov_reference"):
        if not (bin_dir / name).is_file():
            parser.exit(1, f"Не найдена программа: {bin_dir / name}. Соберите проект с тестами.\n")
    if not TORO_CONFIG.is_file():
        parser.exit(1, f"Не найден конфиг тестов Торо: {TORO_CONFIG}\n")

    data = json.loads(TORO_CONFIG.read_text(encoding="utf-8"))
    gamma = data["gamma"]

    cases = {}  # словарь с параметрами задач

    for item in data["cases"]:
        states = item["states"]
        cases[f"toro_{item['test']}"] = {
            "left": tuple(states["left"][field] for field in STATE_FIELDS),
            "right": tuple(states["right"][field] for field in STATE_FIELDS),
            "time": item["t_end"], "gamma": gamma, "boundary": TORO_BOUNDARY,
        }

    cases[SMOOTH] = {"time": SMOOTH_TIME, "gamma": gamma, "boundary": SMOOTH_BOUNDARY}

    OUT.mkdir(parents=True, exist_ok=True)

    # ключ — тест и число ячеек, значение — эталон или none
    grids = {}
    parts = (2, 3, 4, 5) if args.part == "all" else (int(args.part),)
    for part in parts:
        print(f"Часть {part}: запуск серии.", flush=True)
        limits = timing_limits() if part == 5 else {}
        rows = []
        # последовательно выполняем расчёты выбранной части
        for test, scheme, n, cfl in series(part, limits):
            run = {"test": test, "scheme": scheme, "N": n, "CFL": cfl}
            row = run_case(part, run, cases[test], grids, bin_dir)
            rows.append(row)

        # обрабатываем результаты перебора CFL и порядка сходимости
        plot_limits = []
        if part == 3:
            chosen = cfl_limits(rows)
            write_table(OUT / CFL_LIMITS_FILE, LIMIT_COLUMNS, chosen)
            write_sweep_tables(rows)
            print("Максимально допустимые числа Куранта (CFLmax):")
            for row in chosen:
                limit = row["CFLmax"]
                value = f"{limit:g}" if limit is not None else "не найден"
                print(f"  {row['test']}, {row['scheme']}, N={row['N']}: {value}")
            plot_limits = [row for row in chosen if row["N"] == CFL_REFERENCE_GRID]
        elif part == 4:
            add_orders(rows)

        # сохраняем сводную таблицу и графики
        table_path = OUT / SERIES_TABLE.format(part=part)
        write_table(table_path, SUMMARY_COLUMNS, rows)
        plot_series(OUT, part, rows, plot_limits)

        compared = sum(row["status"] == "ok" for row in rows)
        broken = sum(row["status"] == "breakdown" for row in rows)
        skipped = len(rows) - compared - broken
        print(
            f"Часть {part}: успешно {compared}, разрушений {broken}, пропущено {skipped}. "
            f"Таблица в {table_path}.", flush=True,
        )


if __name__ == "__main__":
    main()
