from pathlib import Path


class RiemannProblem:
    """Класс задания параметров задачи о распаде произвольного разрыва"""
    type = "riemann_problem"

    def __init__(self, mesh="mesh.csv", states=None, time=None, modules=None):
        if states is None:
            states = {
                "left": {"density": 1.0, "velocity": 0.0, "pressure": 1.0},
                "right": {"density": 0.125, "velocity": 0.0, "pressure": 0.1},
            }
        if time is None:
            time = {"t_end": 0.012, "N": 100}
        if modules is None:
            modules = {"solver": "exact", "eos": "ideal", "eos_params": {"gamma": 1.4}}

        mesh_path = Path(mesh)
        self.mesh = str(mesh_path.absolute())
        self.states = states
        self.time = time
        self.modules = modules

    @classmethod
    def open(cls, config):
        return cls(
            mesh=config["mesh"],
            states=config["states"],
            time=config["time"],
            modules=config["modules"],
        )

    def params(self):
        return {"mesh": self.mesh, "states": self.states, "time": self.time, "modules": self.modules}

    def write_auxiliary_files(self, _path=None):
        pass


Problem = RiemannProblem
