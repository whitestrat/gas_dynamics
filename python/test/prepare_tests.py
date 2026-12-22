import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from calculation import Calculation, read_json
from gd1d import initial_state_points
from mesh_1d import Mesh1d
from riemann_problem import RiemannProblem

TORO = Path("python/test/toro.json")
SMOOTH_CASES = ("smooth_variable_cfl", "smooth_fixed_cfl", "smooth_timing")
PROFILE_FIELDS = ("density", "velocity", "pressure", "internal_energy")

DEFAULT_CFL = {
    "godunov_kolgan": 0.4, "eno3": 0.4, "weno5": 0.4,
    "maccormack": 0.8, "semenov": 0.4, "semenov_sim": 0.4,
}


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
    for item in toro.get("riemann_comparison", []):
        cases[item["name"]] = {
            "left": item["left"], "right": item["right"], "time": item["t_end"],
            "discontinuity": item["x0"], "gamma": gamma, "boundary": "zero_gradient",
        }
    cases["entropy_wave"] = dict(suite["entropy_wave"], gamma=gamma, boundary="periodic")
    for name in SMOOTH_CASES:
        cases[name] = cases["entropy_wave"]
    return cases


def entropy_profile(nodes, case, time):
    wave_number = 2 * np.pi / (nodes[-1] - nodes[0])
    phase = wave_number * (nodes - nodes[0] - case["velocity"] * time)

    integral = (np.cos(phase[:-1]) - np.cos(phase[1:])) / wave_number
    density = case["density"] + case["amplitude"] * integral / np.diff(nodes)

    velocity = np.full_like(density, case["velocity"])
    pressure = np.full_like(density, case["pressure"])
    return np.column_stack((density, velocity, pressure))


def riemann_calculation(directory, mesh, case, x0):
    states = {}
    for side in ("left", "right"):
        states[side] = dict(zip(PROFILE_FIELDS[:3], case[side]))
    task = RiemannProblem(
        mesh=mesh,
        states=states,
        time={"t_end": case["time"]},
        modules={"eos_params": {"gamma": case["gamma"]}},
        discontinuity=x0,
    )
    return Calculation(directory, task)


def prepare_reference(folder, n, case, suite, bin_dir):
    domain = suite["domain"]
    gamma = case["gamma"]
    mesh = Mesh1d(*domain, n)
    mesh.write(folder)
    nodes = mesh.nodes
    layout = suite.get("initial_state_layout", "cells")
    points = initial_state_points(nodes, layout)

    if "left" in case:
        x0 = case.get("discontinuity", suite["discontinuity"])
        initial = np.where(points[:, None] < x0, case["left"], case["right"])

        with TemporaryDirectory() as directory:
            calc = riemann_calculation(directory, folder / "mesh.csv", case, x0)
            process = calc.run(bin_dir, check=False, capture_output=True)
            if process.returncode:
                raise RuntimeError(f"Ошибка расчёта эталона в {folder}: {process.stderr.strip()}")
            profile = calc.load_layer()
            final = np.column_stack([profile[name] for name in PROFILE_FIELDS[:3]])

    else:
        if layout == "points":
            phase = 2 * np.pi * (points - nodes[0]) / (nodes[-1] - nodes[0])
            density = case["density"] + case["amplitude"] * np.sin(phase)
            velocity = np.full_like(density, case["velocity"])
            pressure = np.full_like(density, case["pressure"])
            initial = np.column_stack((density, velocity, pressure))
        else:
            initial = entropy_profile(nodes, case, 0)
        final = entropy_profile(nodes, case, case["time"])

    energy = final[:, 2] / ((gamma - 1) * final[:, 0])
    exact = np.column_stack((final, energy))
    save_csv(folder / "initial_state.csv", initial, ("rho", "u", "P"))
    save_csv(folder / "reference.csv", exact, PROFILE_FIELDS)


def prepare_transport(folder, n, test):
    mesh = Mesh1d(0, 1, n)
    mesh.write(folder)

    left = mesh.nodes[:-1]
    right = mesh.nodes[1:]
    dx = right - left

    if test == "lin_sine":
        integral = (np.cos(2 * np.pi * left) - np.cos(2 * np.pi * right)) / (2 * np.pi)
    else:
        integral = np.maximum(0, np.minimum(right, 0.3) - np.maximum(left, 0.1))

        a = np.clip(left - 0.45, 0, 0.5)
        b = np.clip(right - 0.45, 0, 0.5)
        integral += (b - a) / 2 - (np.sin(4 * np.pi * b) - np.sin(4 * np.pi * a)) / (8 * np.pi)

    # После целого числа периодов точные средние совпадают с начальными.
    for file in ("initial_state.csv", "reference.csv"):
        save_csv(folder / file, integral / dx, ("u",))


def prepare_cross(folder, n, case, suite, bin_dir):
    mesh = Mesh1d(*suite["domain"], n)
    mesh.write(folder)
    samples = 32
    x0 = case.get("discontinuity", suite["discontinuity"])

    with TemporaryDirectory() as temporary:
        fine = Mesh1d(*suite["domain"], samples * n)
        fine.write(Path(temporary))
        calc = riemann_calculation(temporary, Path(temporary) / "mesh.csv", case, x0)
        process = calc.run(bin_dir, capture_output=True, check=False)
        if process.returncode:
            raise RuntimeError(f"Ошибка расчёта эталона в {folder}: {process.stderr.strip()}")
        layer = calc.load_layer()

    exact = [layer[name].reshape(n, samples).mean(axis=1) for name in PROFILE_FIELDS[:3]]
    save_csv(folder / "reference.csv", np.column_stack(exact), PROFILE_FIELDS[:3])


def transport_config(directory, inputs, run):
    scheme = run["scheme"]
    solver = {"name": scheme}
    if scheme == "upwind":
        solver["name"] = "ugoloc"
    if scheme.startswith("tvd_"):
        solver = {"name": "tvd", "options": run["solver_options"]}
    boundary = {"type": "periodic", "params": {}}
    return {
        "type": "transfer", "path": str(directory), "mesh": str(inputs / "mesh.csv"),
        "initial_state": str(inputs / "initial_state.csv"), "transfer_velocity": 1.0,
        "boundary": {"left": boundary, "right": boundary},
        "time": {"t_end": 1.0 if run["test"] == "lin_sine" else 5.0,
                 "CFL": run["CFL"], "latest_step_only": True},
        "modules": {"solver": solver},
    }


def cross_config(directory, inputs, case, suite, run):
    states = {}
    for side in ("left", "right"):
        states[side] = dict(zip(PROFILE_FIELDS[:3], case[side]))
    return {
        "type": "cross_test", "path": str(directory), "mesh": str(inputs / "mesh.csv"),
        "states": states, "discontinuity": case.get("discontinuity", suite["discontinuity"]),
        "time": {"t_end": case["time"], "CFL": run["CFL"], "latest_step_only": True},
        "modules": {"solver": {"name": "cross", "options": {"energy": run["energy_form"]}},
                    "eos": "ideal_gas", "eos_params": {"gamma": case["gamma"]}},
        "viscosity": {"type": run["solver_options"]["viscosity"]},
    }


def solver_config(directory, inputs, case, suite, run):
    module = run["scheme"]
    cfl = run.get("CFL")
    boundary = {"type": case["boundary"], "params": {}}
    time = {"t_end": case["time"], "CFL": cfl, "latest_step_only": True}
    solver = {"name": module}
    options = run.get("solver_options")
    if module in ("eno3", "weno5"):
        solver["name"] = "eno"
        options = dict(options or {})
        options["weighted"] = "true" if module == "weno5" else "false"
    if module in ("semenov", "semenov_sim"):
        solver["name"] = "godunov_kolgan"
        options = dict(options or {})
        options["use_max_reconstruction"] = "semenov" if module == "semenov" else "simultaneous_tilt"
    if options:
        solver["options"] = options

    modules = {
        "solver": solver,
        "eos": "ideal_gas",
        "eos_params": {"gamma": case["gamma"]},
    }
    if run["riemann_solver"] != "none":
        modules["riemann_solver"] = run["riemann_solver"]
        modules["riemann_params"] = run["riemann_params"]

    return {
        "type": "gd1d",
        "path": str(directory),
        "mesh": str(inputs / "mesh.csv"),
        "initial_state": str(inputs / "initial_state.csv"),
        "initial_state_layout": suite.get("initial_state_layout", "cells"),
        "boundary": {"left": boundary, "right": boundary},
        "time": time,
        "modules": modules,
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

# CHECK: RUN_SERIES
def plan_series(name, spec, suite, selected_series):
    default_flux = suite.get("riemann_solver", "exact")
    default_params = suite.get("riemann_params", [])
    flux_by_solver = spec.get("riemann_by_solver", suite.get("riemann_by_solver", {}))
    runs = []

    for group in spec["runs"]:
        fluxes = group.get("riemann_solvers", spec.get("riemann_solvers"))
        # Настройки группы имеют приоритет над настройками серии.
        solver_options = suite.get("solver_options", {}).copy()
        solver_options.update(spec.get("solver_options", {}))
        solver_options.update(group.get("solver_options", {}))
        schemes = group.get("solvers", spec.get("solvers", suite["solvers"]))
        cfl_power = group.get("CFL_power")
        cfl_by_solver = group.get("CFL_by_solver", {})

        choices = []
        for scheme in schemes:
            if fluxes is None:
                flux = flux_by_solver.get(scheme, default_flux)
                params = default_params if flux == default_flux else []
                choices.append((scheme, flux, params))
            else:
                for flux, params in fluxes.items():
                    choices.append((scheme, flux, params))

        for test in group["tests"]:
            reference_case = "entropy_wave" if test in SMOOTH_CASES else test
            if spec["kind"] == "cross":
                reference_case = test + "_cross"

            for scheme, flux, params in choices:
                scheme_cfl = cfl_by_solver.get(scheme)
                variable_cfl = cfl_power is not None or "CFL_by_N" in group or isinstance(scheme_cfl, dict)
                base = Path(name) / test / scheme
                if spec["kind"] == "cross":
                    base /= group["energy_form"]
                if fluxes is not None:
                    base /= flux

                for n in group["N"]:
                    values, source = select_cfl_values(spec, group, scheme, n, selected_series)
                    reference = Path("inputs") / reference_case / f"n{n}" / "reference.csv"

                    for value in values:
                        run = {
                            "test": test,
                            "scheme": scheme,
                            "riemann_solver": flux,
                            "riemann_params": params,
                            "N": n,
                            "variable_cfl": variable_cfl,
                            "reference": reference.as_posix(),
                        }
                        if spec["kind"] == "cross":
                            run["energy_form"] = group["energy_form"]
                        if scheme in solver_options:
                            run["solver_options"] = solver_options[scheme]
                        if source is None:
                            cfl = float(value)
                            if cfl_power is not None:
                                left, right = suite["domain"]
                                dx = (right - left) / n
                                cfl *= dx**cfl_power
                            run["CFL"] = cfl
                            directory = base / f"n{n}_cfl{run['CFL']}"
                        else:
                            run["CFL_from"] = source
                            directory = base / f"n{n}_cfl_from_{source['series']}"

                        run["directory"] = directory.as_posix()
                        runs.append(run)
    return runs


def prepare_conservation(directory, suite):

    mesh = Mesh1d(*suite["domain"], 100)
    mesh.write(directory)
    nodes = mesh.nodes
    layout = suite.get("initial_state_layout", "cells")
    points = initial_state_points(nodes, layout)
    phase = 2 * np.pi * (points - nodes[0]) / (nodes[-1] - nodes[0])

    state = np.column_stack((1 + 0.2 * np.sin(phase),
                             0.5 + 0.1 * np.cos(phase),
                             1 + 0.1 * np.sin(phase)))

    save_csv(directory / "initial_state.csv", state, ("rho", "u", "P"))

    case = {"boundary": "periodic", "gamma": read_json(TORO)["gamma"], "time": 0.1}

    run = {"scheme": "godunov", "CFL": 0.4, "riemann_solver": "exact", "riemann_params": [1e-8, 100]}

    config = solver_config(directory, directory, case, suite, run)
    write_json(directory / "config.json", config)

    return Calculation.from_config(directory, config)


def prepare_riemann(root, folder, checks, cases, suite, bin_dir):
    prepared = []
    for check in checks:
        item = check.copy()
        program = bin_dir / check["executable"]
        if not program.is_file():
            raise FileNotFoundError(f"Программа не собрана: {program}")

        if check.get("conservation"):
            directory = folder / "conservation"
            item["calculation"] = prepare_conservation(directory, suite)
        else:
            directory = folder / check["case"]
            case = cases[check["case"]]
            mesh = Mesh1d(0, 1, 100)
            mesh.write(directory)
            x0 = case.get("discontinuity", suite["discontinuity"])
            item["calculation"] = riemann_calculation(directory, directory / "mesh.csv", case, x0)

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
                inputs[folder] = (run["test"], run["N"], spec["kind"])
        plans.append(plan)

    for folder, (test, n, kind) in inputs.items():
        if kind == "transfer":
            prepare_transport(folder, n, test)
        elif kind == "cross":
            prepare_cross(folder, n, cases[test], suite, bin_dir)
        else:
            prepare_reference(folder, n, cases[test], suite, bin_dir)

    for plan in plans:
        spec = plan["settings"]
        kind = spec["kind"]
        folder = root / plan["name"]
        folder.mkdir(parents=True)

        if kind == "checks":
            plan["checks"] = prepare_riemann(root, folder, spec["checks"], cases, suite, bin_dir)
            continue

        for run in plan["runs"]:
            directory = root / run["directory"]
            directory.mkdir(parents=True)
            inputs_folder = (root / run["reference"]).parent
            if kind == "transfer":
                run_config = transport_config(directory, inputs_folder, run)
            elif kind == "cross":
                run_config = cross_config(directory, inputs_folder, cases[run["test"]], suite, run)
            else:
                run_config = solver_config(directory, inputs_folder, cases[run["test"]], suite, run)
            write_json(directory / "config.json", run_config)
            run["config"] = run_config

    return plans
