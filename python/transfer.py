from pathlib import Path
import numpy as np

class transfer:
    """Класс задания параметров одномерной задачи переноса"""
    type = "transfer"

    def __init__(self, mesh = "mesh",
                 initial_state = lambda x: 0.1,
                 transfer_velocity = 1.0,
                 boundary = {"left": {"type": "zero_gradient",
                                      "params": {}
                                    },
                             "right": {"type": "zero_gradient",
                                       "params": {}
                                     },
                            },
                 time = {"t_end": 1.0,
                         "CFL": 0.5,
                         "out_time_interval": 0.1},
                 modules = {"solver": {"name": "ugoloc"}}):

        mesh = Path(mesh)
        self.mesh = str(mesh.resolve())
        self.initial_state = initial_state
        self.initial_state_path = None
        self.transfer_velocity = transfer_velocity
        self.boundary = boundary
        self.time = time
        self.modules = modules

    #TO_DO Проверка введённых значений

    #Загрузка параметров задачи из файла
    @classmethod
    def open(cls, config):
        task = cls(mesh=config["mesh"],
                   initial_state=None,
                   transfer_velocity=config["transfer_velocity"],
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

        return {"mesh": self.mesh,
                "initial_state": self.initial_state_path,
                "transfer_velocity": self.transfer_velocity,
                "boundary": self.boundary,
                "time": self.time,
                "modules": modules}

    #Записываем начальные значения в центрах ячеек
    def write_auxiliary_files(self, path):
        if self.initial_state is None:
            return

        in_st_path = Path(path).resolve() / "initial_state.csv"
        nodes = np.loadtxt(self.mesh, delimiter=",", skiprows=1, usecols=0, ndmin=1)
        centers = 0.5*(nodes[1:] + nodes[:-1])

        values = np.broadcast_to(self.initial_state(centers), centers.shape)

        np.savetxt(in_st_path, values, header="u", comments='', delimiter=',')
        self.initial_state_path = str(in_st_path)


Problem = transfer