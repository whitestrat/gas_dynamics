"""Проверка решателя на пяти тестах Торо."""

import argparse
import csv
import json
from math import isfinite
from pathlib import Path
from subprocess import CalledProcessError

from calculation import Calculation
from riemann_problem import RiemannProblem

TORO = Path(__file__).resolve().parents[1] / "tests/riemann/toro"
FIELDS = ("p_star", "u_star", "rho_star_left", "rho_star_right")
GUESSES = ("linear", "two_rarefactions", "two_shocks")


def run_case(case, config, solver, bin_dir):
    task = RiemannProblem(
        mesh=TORO / config["mesh"],
        states=case["states"],
        time={"t_end": case["t_end"], "N": config["time_layers"]},
        modules={"solver": solver, "eos": "ideal", "eos_params": {"gamma": config["gamma"]}},
    )
    calc = Calculation(TORO / f"test_{case['test']}", task).run(bin_dir=bin_dir)
    with (calc.path / "c.csv").open(encoding="utf-8") as stream:
        values = {name: float(value) for name, value in next(csv.DictReader(stream), {}).items()}
    if not all(isfinite(value) for value in values.values()):
        raise ValueError(f"Некорректные значения в {calc.path / 'c.csv'}")

    row = {"test": case["test"]}
    passed = True
    for name in FIELDS:
        value, reference = values[name], case["reference"][name]
        error = abs(value - reference)
        tolerance = case["tolerance"][name]
        row.update({
            name: value,
            f"{name}_reference": reference,
            f"{name}_absolute_error": error,
            f"{name}_relative_error": error / abs(reference) if reference else "",
            f"{name}_absolute_tolerance": tolerance,
        })
        passed = passed and error <= tolerance

    for side in ("left", "right"):
        row[f"{side}_wave"] = "shock" if values[f"{side}_is_shock"] else "rarefaction"
        for edge in ("shock", "head", "tail"):
            key = f"{side}_{edge}_speed"
            row[key] = values.get(key, "")
    for name in ("contact_speed", "p_lin", "p_initial", "newton_iterations",
                 "damped_steps", "relative_change", "residual"):
        row[name] = values[name]
    row["GUESSP"] = GUESSES[int(values["guess_type"])]
    row["passed"] = passed
    print(f"Торо {case['test']}: {'ПРОЙДЕН' if passed else 'НЕ ПРОЙДЕН'}", flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", choices=("exact",), help="решатель задачи Римана")
    parser.add_argument("--bin-dir", type=Path, help="каталог с собранной программой")
    args = parser.parse_args()

    try:
        config = json.loads((TORO / "config.json").read_text(encoding="utf-8"))
        if not config["cases"]:
            raise ValueError("В config.json нет тестов")
        rows = [run_case(case, config, args.solver, args.bin_dir) for case in config["cases"]]
        with (TORO / "comparison.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    except (OSError, ValueError, KeyError, CalledProcessError) as error:
        parser.exit(1, f"Ошибка тестов Торо: {error}\n")

    passed = sum(row["passed"] for row in rows)
    print(f"Пройдено {passed} из {len(rows)}. Таблица: {TORO / 'comparison.csv'}")
    return int(passed != len(rows))


if __name__ == "__main__":
    raise SystemExit(main())
