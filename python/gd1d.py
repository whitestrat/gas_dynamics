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
                     "solver": "godunov",
                     "eos": "ideal_gas",
                     "eos_params": {"gamma": 1.4},
                     "riemann_solver": "exact",
                     "riemann_params": {},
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
                   boundary=config["states"],
                   time=config["time"],
                   modules=config["modules"])
        task.initial_state_path = config.resolve().parent / "initial_state.csv"
        return task
    #Возвращаем словарь для записи параметров задачи в json
    def params(self):
        if type(self.initial_state) != type("path"):
            RuntimeError("Файл начальных условий не создан")
        return {"mesh": self.mesh, "initial_state": self.initial_state_path,
                "boundary": self.boundary, "time": self.time, "modules": self.modules}
    def write_auxiliary_files(self, path):
        in_st_path = Path(path) / "initial_state.csv"
        if self.initial_state_path == None:
            nodes = np.loadtxt(Path(self.mesh), skiprows=1)
            centers = 0.5*(nodes[1:] + nodes[:-1])
            values = np.column_stack([quant(centers) for quant in self.initial_state])
            np.savetxt(in_st_path, values, header="rho,u,P", comments='', delimiter=',')
        self.initial_state_path = str(in_st_path)
    
Problem = gd1d