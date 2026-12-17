from pathlib import Path
import numpy as np

class gd1d:
    """Класс задания параметров одномерной задачи газодинамики"""
    type = "gd1d"
    def __init__(self, mesh = "mesh",
                 initial_state = [lambda x: 0.1, lambda x: 0.0, lambda x: 1.0], #density, velocity, pressure
                 boundary = {"left": {"type": "zero_gradient",
                                      "params": {}
                                    },
                           "right": {"type": "zero_gradient",
                                      "params": {}
                                    },
                        },
                 time = {"t_end": 0.012,
                         "CFL": 0.5,
                        "out_time_interval": 0.01},
                 modules = {
                     "solver": {"name": "godunov"},
                     "eos": "ideal_gas",
                     "eos_params": {"gamma": 1.4},
                     "riemann_solver": "exact",
                     "riemann_params": {"eps": 1.0e-6, "max_iter": 100},
                 }):
        mesh = Path(mesh)
        self.mesh = str(mesh.resolve())
        self.initial_state = initial_state
        self.initial_state_path = None
        self.boundary = boundary
        self.time = time
        self.modules = modules
    #TO_DO Проверка введённых значений
    
    #Загрузка параметров задачи из файла
    @classmethod
    def open(cls, config):
        task = cls(mesh=config["mesh"],
                   initial_state = None,
                   boundary=config["boundary"] if "boundary" in config else config["states"],
                   time=config["time"],
                   modules=config["modules"])
        task.initial_state_path = config["initial_state"]
        return task
    #Возвращаем словарь для записи параметров задачи в json
    def params(self):
        if self.initial_state_path is None:
            raise RuntimeError("Файл начальных условий не создан")
        modules = self.modules.copy()
        if isinstance(modules["solver"], str):
            modules["solver"] = {"name": modules["solver"]}
        return {"mesh": self.mesh, "initial_state": self.initial_state_path,
                "boundary": self.boundary, "time": self.time, "modules": modules}

    def write_auxiliary_files(self, path):
        if self.initial_state is None:
            return

        in_st_path = Path(path).resolve() / "initial_state.csv"
        nodes = np.loadtxt(self.mesh, delimiter=",", skiprows=1, usecols=0, ndmin=1)
        centers = 0.5*(nodes[1:] + nodes[:-1])
        values = np.column_stack([
            np.broadcast_to(quant(centers), centers.shape) for quant in self.initial_state
        ])
        np.savetxt(in_st_path, values, header="rho,u,P", comments='', delimiter=',')
        self.initial_state_path = str(in_st_path)
    
Problem = gd1d