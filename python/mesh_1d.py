from pathlib import Path
import numpy as np
import csv

class Mesh1d:
    """Создание одномерной сетки:
        файл с узлами: nodes.csv
        файл с ячейками: cells.csv
        файл с границами: boundary.csv"""
    
    def __init__(self, x_left, x_right, N, left_b_name = "left", right_b_name="right"):
        self.nodes = np.linspace(x_left, x_right, N+1)
        self.cells = np.column_stack([np.arange(0, N, dtype=np.int64), np.arange(1, N+1, dtype=np.int64)])
        self.boundary = [[left_b_name, x_left, -1],
                         [right_b_name, x_right, 1]]
    
    # def write(self, path):
    #     path = Path(path)
    #     path = path / "mesh/"
    #     path.mkdir(parents=True, exist_ok=True)
    #     np.savetxt(path / "nodes.csv", self.nodes[:, np.newaxis],
    #                header = "x", comments='', delimiter=',')
    #     np.savetxt(path / "cells.csv", self.cells,
    #                header = "left,right", comments='', delimiter=',', fmt='%d')
    #     with open(path/ 'boundary.csv', 'w', encoding='utf-8') as f:
    #         writer = csv.writer(f)
    #         writer.writerows(self.boundary)

    def write(self, path):
        path = Path(path)
        path.mkdir(parents=True, exist_ok=True)
        np.savetxt(path / "mesh.csv", self.nodes[:, np.newaxis], header = "x", comments='', delimiter=',')
    