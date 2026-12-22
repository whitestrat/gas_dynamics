import argparse
import csv
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "test"))

from run_tests import DEFAULT_CONFIG
from plots_tests import plot
from calculation import read_json
from execute_tests import write_result_table
from prepare_tests import plan_series


def postprocess(root):

    root = root.resolve()
    output = root.parent.parent
    prefix = root.relative_to(output)

    config = root / "suite.json"
    suite = read_json(config if config.is_file() else DEFAULT_CONFIG)
    series = {name: settings for name, settings in suite["series"].items()
              if (root / name / "summary.csv").is_file()}

    table = []
    plots = []

    for name, settings in series.items():

        if settings["kind"] == "checks":
            continue

        # План хранит признак переменного CFL для графиков.
        planned = {row["directory"]: row["variable_cfl"]
                   for row in plan_series(name, settings, suite, series)}
        rows = []
        limits = {}

        summary = root / name / "summary.csv"
        with summary.open(encoding="utf-8", newline="") as stream:
            for record in csv.DictReader(stream):

                if record["status"] != "skipped":
                    table.append(record)

                directory = Path(record["directory"]).relative_to(prefix)
                directory = directory.as_posix()
                scheme = "godunov_kolgan" if record["scheme"] == "gk" else record["scheme"]
                row = dict(record, directory=directory, scheme=scheme, test=record["case"],
                           N=int(record["N"]), variable_cfl=planned[directory])

                row["reference"] = Path(record["reference"]).relative_to(prefix)

                for key in ("CFL", "epsilon", "L1", "cpu_s"):
                    if row[key]:
                        row[key] = float(row[key])

                if record["CFLmax"]:
                    limits[(row["test"], row["scheme"], row["N"])] = float(record["CFLmax"])

                rows.append(row)

        plots.append((settings, rows, limits))

    if not table:
        raise ValueError(f"{root}: нет результатов расчётов")

    plot(root, output, plots)
    write_result_table(output / "table.csv", table)
    machine = root / "machine.txt"

    if machine.is_file():
        (output / "compare").mkdir(exist_ok=True)
        shutil.copyfile(machine, output / "compare" / "machine.txt")

    print(f"Таблица и графики записаны в {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=Path)
    postprocess(parser.parse_args().run)
