import json
import subprocess
from pathlib import Path

import numpy as np

from calculation import Calculation, read_json
from mesh_1d import Mesh1d
from riemann_problem import RiemannProblem

TORO = Path("python/test/toro.json")
PROFILE_FIELDS = ("density", "velocity", "pressure", "internal_energy")

DEFAULT_CFL = {"godunov_kolgan": 0.4, "eno3": 0.4, "weno5": 0.4}


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def save_csv(path, values, fields):
    np.savetxt(path, values, delimiter=",", header=",".join(fields), comments="")


def load_cases(suite):
    toro = read_json(TORO)
    gamma = toro["gamma"]
    cases = {}
    for item in toro["cases"]:
        states = {}
        for side in ("left", "right"):
            state = item["states"][side]
            states[side] = [state["density"], state["velocity"], state["pressure"]]
        states["time"] = item["t_end"]
        states["gamma"] = gamma
        states["boundary"] = "zero_gradient"
        cases[f"toro_{item['test']}"] = states
    cases["entropy_wave"] = dict(suite["entropy_wave"], gamma=gamma, boundary="periodic")
    cases["smooth_variable_cfl"] = cases["entropy_wave"]
    return cases


def entropy_profile(nodes, case, time):
    wave_number = 2 * np.pi / (nodes[-1] - nodes[0])
    phase = wave_number * (nodes - nodes[0] - case["velocity"] * time)

    integral = (np.cos(phase[:-1]) - np.cos(phase[1:])) / wave_number
    density = case["density"] + case["amplitude"] * integral / np.diff(nodes)

    velocity = np.full_like(density, case["velocity"])
    pressure = np.full_like(density, case["pressure"])
    return np.column_stack((density, velocity, pressure))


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
        process = subprocess.run(
            [str(bin_dir / "godunov_reference")], input=" ".join(map(str, args)),
            text=True, capture_output=True,
        )

        if process.returncode:
            reason = process.stderr.strip() or f"код выхода {process.returncode}"
            raise RuntimeError(f"Ошибка расчёта эталона в {folder}: {reason}")

        exact = np.loadtxt(process.stdout.splitlines(), delimiter=",", ndmin=2)

    else:
        initial = entropy_profile(nodes, case, 0)
        final = entropy_profile(nodes, case, case["time"])
        energy = final[:, 2] / ((gamma - 1) * final[:, 0])
        exact = np.column_stack((final, energy))

    save_csv(folder / "initial_state.csv", initial, ("rho", "u", "P"))
    save_csv(folder / "reference.csv", exact, PROFILE_FIELDS)


def solver_config(directory, inputs, case, suite, module, cfl):
    boundary = {"type": case["boundary"], "params": {}}
    time = {"t_end": case["time"], "CFL": cfl, "latest_step_only": True}
    solver = {"name": module}
    solver_options = suite.get("solver_options", {})
    options = solver_options.get(module)
    if module in ("eno3", "weno5"):
        solver["name"] = "eno"
        options = dict(options or {})
        options["weighted"] = "true" if module == "weno5" else "false"
    if options:
        solver["options"] = options

    return {
        "type": "gd1d",
        "path": str(directory),
        "mesh": str(inputs / "mesh.csv"),
        "initial_state": str(inputs / "initial_state.csv"),
        "boundary": {"left": boundary, "right": boundary},
        "time": time,
        "modules": {
            "solver": solver,
            "eos": "ideal_gas",
            "eos_params": {"gamma": case["gamma"]},
            "riemann_solver": suite.get("riemann_solver", "exact"),
            "riemann_params": suite.get("riemann_params", []),
        },
    }


def select_cfl_values(spec, group, scheme, n, selected_series):
    
    if "CFL_by_N" in group:
        return [group["CFL_by_N"][str(n)]], None

    cfl_by_solver = group.get("CFL_by_solver", {})

    if scheme in cfl_by_solver:
        values = cfl_by_solver[scheme]
        if isinstance(values, dict):
            return [values[str(n)]], None
        return values, None

    if "CFL" in group:
        return group["CFL"], None

    if "CFL" in spec:
        return spec["CFL"], None

    source = group.get("CFL_from")
    if source and source["series"] in selected_series:
        return [None], source

    return [DEFAULT_CFL.get(scheme, 1.0)], None


def plan_series(name, spec, suite, selected_series):
    
    runs = []
    for group in spec["runs"]:
        
        cfl_by_solver = group.get("CFL_by_solver", {})
        
        for test in group["tests"]:
            
            reference_case = "entropy_wave" if test == "smooth_variable_cfl" else test
            
            for scheme in suite["solvers"]:
                scheme_cfl = cfl_by_solver.get(scheme)
                variable_cfl = "CFL_by_N" in group or isinstance(scheme_cfl, dict)
                base = Path(name) / test / scheme

                for n in group["N"]:
                    values, source = select_cfl_values(spec, group, scheme, n, selected_series)
                    reference = Path("inputs") / reference_case / f"n{n}" / "reference.csv"

                    for value in values:
                        run = {
                            "test": test,
                            "scheme": scheme,
                            "N": n,
                            "variable_cfl": variable_cfl,
                            "reference": reference.as_posix(),
                        }
                        if source is None:
                            run["CFL"] = float(value)
                            directory = base / f"n{n}_cfl{run['CFL']}"
                        else:
                            run["CFL_from"] = source
                            directory = base / f"n{n}_cfl_from_{source['series']}"

                        run["directory"] = directory.as_posix()
                        runs.append(run)
    return runs


def prepare_riemann(root, folder, checks, cases, suite, bin_dir):
    prepared = []
    for check in checks:
        item = check.copy()
        program = bin_dir / check["executable"]
        if not program.is_file():
            raise FileNotFoundError(f"Программа не собрана: {program}")

        if "case" in check:
            directory = folder
            case = cases[check["case"]]
            mesh = Mesh1d(*suite["domain"], 100)
            mesh.write(directory)
            states = {}
            for side in ("left", "right"):
                states[side] = dict(zip(PROFILE_FIELDS[:3], case[side]))
            task = RiemannProblem(
                mesh=directory / "mesh.csv",
                states=states,
                time={"t_end": case["time"], "N": 3},
                modules={"eos_params": {"gamma": case["gamma"]}},
            )
            item["calculation"] = Calculation(directory, task)
        else:
            directory = folder / program.name
            directory.mkdir()

        relative_directory = directory.relative_to(root)
        item["directory"] = relative_directory.as_posix()
        prepared.append(item)
    return prepared


def prepare(config, root, bin_dir, names):

    suite = read_json(config)
    series = suite["series"]

    if names:
        selected = {}
        for name, spec in series.items():
            if name in names:
                selected[name] = spec
        series = selected

    cases = load_cases(suite)

    plans = []
    inputs = {}
    for name, spec in series.items():
        plan = {"name": name, "settings": spec}
        if spec["kind"] != "checks":
            plan["runs"] = plan_series(name, spec, suite, series)
            for run in plan["runs"]:
                folder = (root / run["reference"]).parent
                inputs[folder] = (run["test"], run["N"])
        plans.append(plan)

    if inputs and not (bin_dir / "gd1d").is_file():
        raise FileNotFoundError(f"Программа не собрана: {bin_dir / 'gd1d'}")

    # Один комплект входных файлов на задачу и сетку для всех серий.
    for folder, (test, n) in inputs.items():
        prepare_reference(folder, n, cases[test], suite, bin_dir)

    for plan in plans:
        spec = plan["settings"]
        folder = root / plan["name"]
        folder.mkdir(parents=True)

        if spec["kind"] == "checks":
            plan["checks"] = prepare_riemann(root, folder, spec["checks"], cases, suite, bin_dir)
            continue

        for run in plan["runs"]:
            directory = root / run["directory"]
            directory.mkdir(parents=True)
            inputs_folder = (root / run["reference"]).parent
            settings = solver_config(directory, inputs_folder, cases[run["test"]], suite,
                                     run["scheme"], run.get("CFL"))
            write_json(directory / "config.json", settings)
            run["config"] = settings

    return plans
