from pathlib import Path

import numpy as np


def default_density(x):
    return 0.1


def default_velocity(x):
    return 0.0


def default_pressure(x):
    return 1.0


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
        centers = (nodes[1:] + nodes[:-1]) / 2

        values = []
        for quantity in self.initial_state:
            # Постоянная функция может вернуть одно число на всю сетку.
            values.append(np.broadcast_to(quantity(centers), centers.shape))
        state = np.column_stack(values)

        np.savetxt(initial_state_path, state, header="rho,u,P", comments="", delimiter=",")
        self.initial_state_path = str(initial_state_path)


Problem = gd1d
