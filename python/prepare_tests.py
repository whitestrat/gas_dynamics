import argparse
import json
import subprocess
from pathlib import Path
import numpy as np

from calculation import Calculation
from mesh_1d import Mesh1d
from riemann_problem import RiemannProblem

ROOT = Path(__file__).resolve().parents[1]
TORO = ROOT / "tests/toro.json"
PROFILE_FIELDS = ("density", "velocity", "pressure", "internal_energy")

CFL_G_GKR_DEFAULT = 1.0
CFL_GK_DEFAULT = 0.4

def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def save_csv(path, values, fields):
    np.savetxt(path, values, delimiter=",", header=",".join(fields), comments="")


def select_series(series, names):
    if names:
        selected = set(names)
    else:
        selected = set(series)
    result = {}
    for name, spec in series.items():
        if name in selected:
            result[name] = spec
    return result


def load_cases(suite):
    toro = read_json(TORO)
    gamma = toro["gamma"]
    cases = {}
    for item in toro["cases"]:
        states = {}
        for side in ("left", "right"):
            state = item["states"][side]
            states[side] = [state["density"], state["velocity"], state["pressure"]]
        cases[f"toro_{item['test']}"] = dict(states, time=item["t_end"], gamma=gamma, boundary="zero_gradient")
    cases["entropy_wave"] = dict(suite["entropy_wave"], gamma=gamma, boundary="periodic")
    return cases


def entropy_profile(nodes, case, time):
    wave_number = 2 * np.pi / (nodes[-1] - nodes[0])
    phase = wave_number * (nodes - nodes[0] - case["velocity"] * time)

    integral = (np.cos(phase[:-1]) - np.cos(phase[1:])) / wave_number
    density = case["density"] + case["amplitude"] * integral / np.diff(nodes)

    return np.column_stack((density, np.full_like(density, case["velocity"]), np.full_like(density, case["pressure"])))


def prepare_reference(folder, n, case, suite, bin_dir):
    
    domain = suite["domain"]
    gamma = case["gamma"]
    mesh = Mesh1d(*domain, n)
    mesh.write(folder)
    nodes = mesh.nodes

    if "left" in case:

        x0 = suite["discontinuity"]
        centers = (nodes[:-1] + nodes[1:]) / 2
        initial = np.where(centers[:, None] < x0, case["left"], case["right"])

        args = (n, gamma, case["time"], x0, *domain, *case["left"], *case["right"])
        reference_args = []

        for value in args:
            reference_args.append(str(value))

        reference_program = bin_dir / "godunov_reference"
        if not reference_program.is_file():
            # Временная замена, пока в дереве исходников нет цели godunov_reference.
            release = ROOT / "build/release"
            saved_programs = (
                release / "archive7/bin/godunov_reference",
                release / "bin/godunov_reference",
            )
            reference_program = next((path for path in saved_programs if path.is_file()), None)
            if reference_program is None:
                raise FileNotFoundError("Не найден godunov_reference в текущей или сохранённой сборке Release")

        process = subprocess.run(
            [str(reference_program)], input=" ".join(reference_args),
            text=True, capture_output=True,
        )

        if process.returncode:
            raise RuntimeError(f"Ошибка расчёта эталона: {process.stderr.strip()}")
        
        exact = np.loadtxt(process.stdout.splitlines(), delimiter=",", ndmin=2)

    else:
        initial = entropy_profile(nodes, case, 0)
        final = entropy_profile(nodes, case, case["time"])
        energy = final[:, 2] / ((gamma - 1) * final[:, 0])
        exact = np.column_stack((final, energy))

    save_csv(folder / "initial_state.csv", initial, ("rho", "u", "P"))
    save_csv(folder / "reference.csv", exact, PROFILE_FIELDS)


def solver_config(directory, inputs, case, suite, module, cfl, solver_format="current"):
    boundary = {"type": case["boundary"], "params": {}}
    time = {"t_end": case["time"], "CFL": cfl}
    solver = module

    if solver_format == "archive7":
        time["latest_step_only"] = True
        solver = {"name": module}
        options = suite.get("solver_options", {}).get(module)
        if options:
            solver["options"] = options
    else:
        time["save_steps"] = False
        time["out_step_interval"] = 1_000_000_000

    return {
        "type": "gd1d", "path": str(directory),
        "mesh": str(inputs / "mesh.csv"), "initial_state": str(inputs / "initial_state.csv"),
        "boundary": {"left": boundary, "right": boundary},
        "time": time,
        "modules": {
            "solver": solver, "eos": "ideal_gas", "eos_params": {"gamma": case["gamma"]},
            "riemann_solver": suite.get("riemann_solver", "exact"),
            "riemann_params": suite["riemann_params"],
        },
    }


def select_cfl_values(spec, group, scheme, default_cfl, selected_series):
    
    cfl_by_solver = group.get("CFL_by_solver", {})

    if scheme in cfl_by_solver:
        return cfl_by_solver[scheme], None

    if "CFL" in group:
        return group["CFL"], None

    if "CFL" in spec:
        return spec["CFL"], None

    source = group.get("CFL_from")
    if (source is not None) and (source["series"] in selected_series):
        return [None], source

    return [default_cfl], None


def prepare_series(name, spec, root, bin_dir, suite, cases, selected_series, solver_format="current"):
    
    schemes = suite["solvers"]
    program = bin_dir / "gd1d"
    if not program.is_file():
        raise FileNotFoundError(f"Программа не собрана: {program}")

    runs = []
    for group in spec["runs"]:
        for test in group["tests"]:

            case = cases[test]

            for scheme in schemes:

                if scheme == "godunov_kolgan":
                    default_cfl = CFL_GK_DEFAULT
                else:
                    default_cfl = CFL_G_GKR_DEFAULT

                values, source = select_cfl_values(spec, group, scheme, default_cfl, selected_series)

                base = root / name / test / scheme
                for n in group["N"]:

                    inputs = root / "inputs" / test / f"n{n}"
                    # новый входной файл создается только для еще не созданных постановок
                    if not inputs.exists():
                        prepare_reference(inputs, n, case, suite, bin_dir) 

                    reference = (inputs / "reference.csv").read_bytes()
                    for value in values:
                        run = dict(test=test, scheme=scheme, N=n)
                        if source is None:
                            cfl = float(value)
                            directory = base / f"n{n}_cfl{cfl}"
                            run["CFL"] = cfl
                        else:
                            cfl = None
                            directory = base / f"n{n}_cfl_from_{source['series']}"
                            run["CFL_from"] = source

                        directory.mkdir(parents=True)
                        config = solver_config(directory, inputs, case, suite, scheme, cfl, solver_format)
                        write_json(directory / "config.json", config)

                        (directory / "reference.csv").write_bytes(reference)
                        run["directory"] = directory.relative_to(root).as_posix()
                        
                        runs.append(run)
    return runs


def prepare(config, root, bin_dir, names, solver_format="current"):

    suite = read_json(config)
    series = select_series(suite["series"], names)
    cases = load_cases(suite)
 
    root.mkdir(parents=True, exist_ok=True)

    plans = {}
    for name, spec in series.items():

        (root / name).mkdir()

        settings = spec.copy()
        settings.pop("runs", None)

        plan = {"name": name, "settings": settings}

        if spec["kind"] == "checks":
            program = spec["executable"]
            if not (bin_dir / program).is_file():
                raise FileNotFoundError(f"Программа не собрана: {bin_dir / program}")
            if spec.get("case"):
                case = cases[spec["case"]]
                folder = root / name
                Mesh1d(*suite["domain"], 100).write(folder)
                task = RiemannProblem(
                    mesh=folder / "mesh.csv",
                    states={
                        side: dict(zip(PROFILE_FIELDS[:3], case[side]))
                        for side in ("left", "right")
                    },
                    time={"t_end": case["time"], "N": 3},
                    modules={"eos_params": {"gamma": case["gamma"]}},
                )
                Calculation(folder, task)
        else:
            plan["runs"] = prepare_series(name, spec, root, bin_dir, suite, cases, series, solver_format)
        
        plans[name] = plan
    write_json(root / "manifest.json", {
        "bin_dir": str(bin_dir), "solver_format": solver_format, "series": list(plans.values()),
    })
    print(f"Подготовлены серии: {', '.join(plans)}. Каталог {root}")


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--bin-dir", type=Path, required=True)
    parser.add_argument("--series", nargs="+")
    parser.add_argument("--solver-format", choices=("current", "archive7"), default="archive7")
    args = parser.parse_args()
    try:
        prepare(args.config.resolve(), args.run_dir.resolve(), args.bin_dir.resolve(), args.series, args.solver_format)
    except (OSError, ValueError, KeyError, RuntimeError) as error:
        parser.exit(1, f"Подготовка тестов: {error}\n")


if __name__ == "__main__":
    main()
