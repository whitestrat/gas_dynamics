from pathlib import Path

import numpy as np


class Mesh1d:
    """Равномерная одномерная сетка."""

    def __init__(self, x_left, x_right, N, left_b_name="left", right_b_name="right"):
        self.nodes = np.linspace(x_left, x_right, N + 1)
        left_nodes = np.arange(N, dtype=np.int64)
        self.cells = np.column_stack((left_nodes, left_nodes + 1))
        self.boundary = [[left_b_name, x_left, -1], [right_b_name, x_right, 1]]

    def write(self, path):
        path = Path(path)
        path.mkdir(parents=True, exist_ok=True)
        np.savetxt(path / "mesh.csv", self.nodes, header="x", comments="", delimiter=",")
