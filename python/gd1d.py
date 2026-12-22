from pathlib import Path

import numpy as np


def default_density(x):
    return 0.1


def default_velocity(x):
    return 0.0


def default_pressure(x):
    return 1.0


def initial_state_points(nodes, layout):
    centers = (nodes[:-1] + nodes[1:]) / 2
    if layout == "cells":
        return centers
    if layout != "points":
        raise ValueError(f"Неизвестный формат начальных данных: {layout}")

    shift = np.sqrt(3 / 5) * np.diff(nodes) / 2
    points = np.empty(4 * len(centers) + 1)
    points[::4] = nodes
    points[1::4] = centers - shift
    points[2::4] = centers
    points[3::4] = centers + shift
    return points


class gd1d:
    """Класс задания параметров одномерной задачи газодинамики"""
    type = "gd1d"

    def __init__(
        self,
        mesh="mesh",
        initial_state=(default_density, default_velocity, default_pressure),
        boundary=None,
        time=None,
        modules=None,
        initial_state_layout="cells",
    ):
        if boundary is None:
            boundary = {
                "left": {"type": "zero_gradient", "params": {}},
                "right": {"type": "zero_gradient", "params": {}},
            }
        if time is None:
            time = {"t_end": 0.012, "CFL": 0.5, "out_time_interval": 0.01}
        if modules is None:
            modules = {
                "solver": {"name": "godunov"},
                "eos": "ideal_gas",
                "eos_params": {"gamma": 1.4},
                "riemann_solver": "exact",
                "riemann_params": {"eps": 1.0e-6, "max_iter": 100},
            }

        mesh_path = Path(mesh)
        self.mesh = str(mesh_path.resolve())
        self.initial_state = None if initial_state is None else list(initial_state)
        self.initial_state_path = None
        self.initial_state_layout = initial_state_layout
        self.boundary = boundary
        self.time = time
        self.modules = modules

    @classmethod
    def open(cls, config):
        boundary = config["boundary"] if "boundary" in config else config["states"]
        task = cls(
            mesh=config["mesh"],
            initial_state=None,
            boundary=boundary,
            time=config["time"],
            modules=config["modules"],
            initial_state_layout=config.get("initial_state_layout", "cells"),
        )
        task.initial_state_path = config["initial_state"]
        return task

    def params(self):
        if self.initial_state_path is None:
            raise RuntimeError("Файл начальных условий не создан")
        modules = self.modules.copy()
        if isinstance(modules["solver"], str):
            modules["solver"] = {"name": modules["solver"]}
        return {
            "mesh": self.mesh,
            "initial_state": self.initial_state_path,
            "initial_state_layout": self.initial_state_layout,
            "boundary": self.boundary,
            "time": self.time,
            "modules": modules,
        }

    def write_auxiliary_files(self, path):
        if self.initial_state is None:
            return

        folder = Path(path).resolve()
        initial_state_path = folder / "initial_state.csv"
        nodes = np.loadtxt(self.mesh, delimiter=",", skiprows=1, usecols=0, ndmin=1)
        points = initial_state_points(nodes, self.initial_state_layout)

        values = []
        for quantity in self.initial_state:
            # Постоянная функция может вернуть одно число на всю сетку.
            values.append(np.broadcast_to(quantity(points), points.shape))
        state = np.column_stack(values)

        np.savetxt(initial_state_path, state, header="rho,u,P", comments="", delimiter=",")
        self.initial_state_path = str(initial_state_path)


Problem = gd1d
