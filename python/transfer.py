from pathlib import Path

import numpy as np


def default_initial_state(x):
    return np.sin(2 * np.pi * x)


class Transfer:
    """Начальные данные для одномерного уравнения переноса."""
    type = "transfer"

    def __init__(
        self,
        mesh="mesh.csv",
        initial_state=default_initial_state,
        transfer_velocity=1.0,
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
            time = {"t_end": 0.2, "CFL": 0.5, "latest_step_only": True}
        if modules is None:
            modules = {"solver": {"name": "ugoloc"}}

        self.mesh = str(Path(mesh).resolve())
        self.initial_state = initial_state
        self.initial_state_path = None
        self.transfer_velocity = transfer_velocity
        self.boundary = boundary
        self.time = time
        self.modules = modules

    @classmethod
    def open(cls, config):
        task = cls(
            mesh=config["mesh"],
            initial_state=None,
            transfer_velocity=config["transfer_velocity"],
            boundary=config["boundary"],
            time=config["time"],
            modules=config["modules"],
        )
        task.initial_state_path = config["initial_state"]
        return task

    def params(self):
        return {
            "mesh": self.mesh,
            "initial_state": self.initial_state_path,
            "transfer_velocity": self.transfer_velocity,
            "boundary": self.boundary,
            "time": self.time,
            "modules": self.modules,
        }

    def write_auxiliary_files(self, path):
        if self.initial_state is None:
            return

        nodes = np.loadtxt(self.mesh, delimiter=",", skiprows=1, usecols=0, ndmin=1)
        centers = (nodes[:-1] + nodes[1:]) / 2
        values = np.broadcast_to(self.initial_state(centers), centers.shape)
        file = Path(path).resolve() / "initial_state.csv"
        np.savetxt(file, values, header="u", comments="", delimiter=",")
        self.initial_state_path = str(file)


Problem = Transfer
