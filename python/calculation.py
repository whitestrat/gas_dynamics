import csv
import importlib
import json
import subprocess
from pathlib import Path

import numpy as np


DEFAULT_BIN = Path("build/release/bin")


def read_json(path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise ValueError(f"{path}: {error}") from error


class Calculation:
    """Запуск расчёта и чтение его результатов."""

    def __init__(self, path, task, create=True):
        self.path = Path(path)
        self.task = task
        self.quantities = {}
        if create:
            self.path.mkdir(parents=True, exist_ok=True)
            task.write_auxiliary_files(self.path)
            config = {"type": task.type, "path": str(self.path.resolve())}
            config.update(task.params())
            config_path = self.path / "config.json"
            with config_path.open("w", encoding="utf-8") as file:
                json.dump(config, file, indent=4, ensure_ascii=False)

    def run(self, bin_dir=None, *, check=True, capture_output=False, cwd=None):
        if bin_dir is None:
            bin_dir = DEFAULT_BIN

        executable = Path(bin_dir).resolve() / self.task.type
        config = (self.path / "config.json").resolve()
        process = subprocess.run(
            [str(executable), str(config)],
            cwd=cwd,
            check=check,
            capture_output=capture_output,
            text=True,
            errors="replace",
        )
        if process.returncode == 0:
            self.find_quantities_csv()
        return process

    def find_quantities_csv(self):
        self.quantities = {}
        files = {
            "c": self.path / "c.csv",
            "f_x": self.path / "f_x.csv",
            "f_t": self.path / "f_t.csv",
        }
        layers = self.layer_paths()
        if layers:
            files["f_xt"] = layers[0]

        for kind, file in files.items():
            if not file.is_file():
                continue

            with file.open(encoding="utf-8") as stream:
                columns = next(csv.reader(stream), [])

            # У f_xt один набор столбцов для всех временных слоёв.
            path = file.parent if kind == "f_xt" else file
            for i, name in enumerate(columns):
                name = name.strip()
                if kind == "f_xt" and name == "velicity":
                    name = "velocity"
                if not name:
                    continue
                if name in self.quantities:
                    raise ValueError(f"Повторяется величина: {name}")
                self.quantities[name] = {"type": kind, "path": path, "column": i}

    @classmethod
    def from_config(cls, path, config):
        module = importlib.import_module(config["type"])
        task = module.Problem.open(config)
        return cls(path, task, create=False)

    @classmethod
    def open(cls, path):
        path = Path(path)
        config = read_json(path / "config.json")
        calc = cls.from_config(path, config)
        calc.find_quantities_csv()
        return calc

    @staticmethod
    def read_csv(path):
        return np.genfromtxt(path, delimiter=",", names=True, ndmin=1)

    def layer_paths(self):
        def layer_number(file):
            return int(file.stem)

        folder = self.path / "f_xt"
        layers = folder.glob("*.csv")
        return sorted(layers, key=layer_number)

    def load_layer(self, index=-1):
        layers = self.layer_paths()
        if not layers:
            raise ValueError(f"{self.path}: нет слоёв расчёта")
        layer = self.read_csv(layers[index])
        # В старых CSV скорость записывалась под именем velicity.
        if "velicity" in layer.dtype.names and "velocity" not in layer.dtype.names:
            layer.dtype.names = tuple("velocity" if name == "velicity" else name
                                      for name in layer.dtype.names)
        return layer

    def load(self, name):
        if name not in self.quantities:
            raise ValueError(f"Величина '{name}' не найдена")

        info = self.quantities[name]
        options = dict(delimiter=",", skiprows=1, usecols=info["column"], ndmin=1)

        if info["type"] == "f_xt":
            values = []
            for file in self.layer_paths():
                values.append(np.loadtxt(file, **options))
            data = np.array(values)
        else:
            data = np.loadtxt(info["path"], **options)

        if name.isidentifier() and name not in dir(self):
            setattr(self, name, data)

        return data
