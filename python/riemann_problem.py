from pathlib import Path


class RiemannProblem:
    """Распад разрыва. Профиль в центрах ячеек в момент t_end."""
    type = "riemann_problem"

    def __init__(self, mesh="mesh.csv", states=None, time=None, modules=None, discontinuity=0.0):
        if states is None:
            states = {
                "left": {"density": 1.0, "velocity": 0.0, "pressure": 1.0},
                "right": {"density": 0.125, "velocity": 0.0, "pressure": 0.1},
            }
        if time is None:
            time = {"t_end": 0.2}

        self.mesh = str(Path(mesh).absolute())
        self.states = states
        self.time = time
        self.discontinuity = discontinuity
        self.modules = {
            "eos": "ideal_gas",
            "eos_params": {"gamma": 1.4},
            "riemann_solver": "exact",
            "riemann_params": {"eps": 1e-12, "max_iter": 100},
        }
        self.modules.update(modules or {})
        if self.modules["eos"] == "ideal":
            self.modules["eos"] = "ideal_gas"

    @classmethod
    def open(cls, config):
        if "states" in config:
            states = config["states"]
        else:
            states = {"left": config["left"], "right": config["right"]}
        return cls(
            mesh=config["mesh"],
            states=states,
            time=config["time"],
            modules=config["modules"],
            discontinuity=config.get("discontinuity", 0.0),
        )

    def params(self):
        return {
            "mesh": self.mesh,
            "left": self.states["left"],
            "right": self.states["right"],
            "time": self.time,
            "discontinuity": self.discontinuity,
            "modules": self.modules,
        }

    def write_auxiliary_files(self, _path=None):
        pass


Problem = RiemannProblem
