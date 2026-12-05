import argparse
import csv
import json
from pathlib import Path

import numpy as np

from calculation import Calculation
from riemann_problem import RiemannProblem

FIELDS = ("p_star", "u_star", "rho_star_left", "rho_star_right")
STATE_FIELDS = ("density", "velocity", "pressure")
GUESSES = ("linear", "two_rarefactions", "two_shocks")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("solver", choices=("exact",))
    parser.add_argument("--bin-dir", type=Path)
    args = parser.parse_args()

    # Пути к входным данным и итоговой таблице.
    project = Path(__file__).resolve().parents[1]
    toro = project / "tests" / "riemann" / "toro"
    config_path = toro / "config.json"
    summary_path = toro / "comparison.csv"

    try:
        config = json.loads(config_path.read_text(encoding="utf-8"))
    except OSError as error:
        parser.exit(1, f"Не удалось прочитать конфиг {config_path}: {error.strerror}\n")

    mesh = (toro / config["mesh"]).resolve()
    try:
        with mesh.open("rb"):
            pass
    except OSError as error:
        parser.exit(1, f"Не удалось открыть файл сетки {mesh}: {error.strerror}\n")

    cases = config["cases"]

    # Данные для расчета
    initial_values = np.empty((len(cases), 7))
    references = np.empty((len(cases), 4))
    tolerances = np.empty((len(cases), 4))
    for i, case in enumerate(cases):
        left = [case["states"]["left"][name] for name in STATE_FIELDS]
        right = [case["states"]["right"][name] for name in STATE_FIELDS]
        initial_values[i] = left + right + [case["t_end"]]
        references[i] = [case["reference"][name] for name in FIELDS]
        tolerances[i] = [case["tolerance"][name] for name in FIELDS]

    def run_test(initial, directory):
        left = dict(zip(STATE_FIELDS, initial[:3].tolist()))
        right = dict(zip(STATE_FIELDS, initial[3:6].tolist()))
        task = RiemannProblem(
            mesh=mesh,
            states={"left": left, "right": right},
            time={"t_end": float(initial[6]), "N": config["time_layers"]},
            modules={"solver": args.solver, "eos": "ideal", "eos_params": {"gamma": config["gamma"]}},
        )

        # Calculation создаёт папку и конфиг, затем запускает решатель.
        calculation = Calculation(directory, task)
        try:
            calculation.run(bin_dir=args.bin_dir)
        except OSError as error:
            parser.exit(1, f"Не удалось выполнить расчёт в {directory}: {error}\n")
        return np.genfromtxt(directory / "c.csv", delimiter=",", names=True, max_rows=1)

    header = ["test"]
    for name in FIELDS:
        header.extend([
            name, f"{name}_reference", f"{name}_absolute_error",
            f"{name}_relative_error", f"{name}_absolute_tolerance",
        ])
    for side in ("left", "right"):
        header.extend([
            f"{side}_wave", f"{side}_shock_speed",
            f"{side}_head_speed", f"{side}_tail_speed",
        ])
    header.extend(["contact_speed", "GUESSP", "newton_iterations", "passed"])

    passed_count = 0
    with summary_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)

        for i, case in enumerate(cases):
            number = case["test"]
            directory = toro / f"test_{number}"
            result = run_test(initial_values[i], directory)

            # Сравниваем четыре числа с эталонами.
            values = np.array([result[name] for name in FIELDS])
            errors = np.abs(values - references[i])
            passed = bool(np.all(errors <= tolerances[i]))
            passed_count += passed
            status = "ПРОЙДЕН" if passed else "НЕ ПРОЙДЕН"
            print(f"Торо {number}: {status}")

            row = [number]
            for name, value, reference, error, tolerance in zip(
                FIELDS, values, references[i], errors, tolerances[i]
            ):
                relative = error / abs(reference) if reference else ""
                relative_text = f"{relative:.6g}" if reference else "—"
                print(
                    f"  {name}: расчёт {value:.10g}, эталон {reference:g}, "
                    f"абс. ошибка {error:.6g}, отн. ошибка {relative_text}, допуск {tolerance:g}"
                )
                row.extend([value, reference, error, relative, tolerance])

            for side in ("left", "right"):
                if result[f"{side}_is_shock"]:
                    speed = float(result[f"{side}_shock_speed"])
                    print(f"  {side}: ударная волна, скорость {speed:.10g}")
                    row.extend(["shock", speed, "", ""])
                else:
                    head = float(result[f"{side}_head_speed"])
                    tail = float(result[f"{side}_tail_speed"])
                    print(f"  {side}: разрежение, скорость головы {head:.10g}, хвоста {tail:.10g}")
                    row.extend(["rarefaction", "", head, tail])

            contact = float(result["contact_speed"])
            guess = GUESSES[int(result["guess_type"])]
            iterations = int(result["newton_iterations"])
            print(f"  Скорость контакта {contact:.10g}, GUESSP: {guess}, итераций Ньютона: {iterations}",
                  flush=True)
            row.extend([contact, guess, iterations, passed])
            writer.writerow(row)

    print(f"Пройдено {passed_count} из {len(cases)}. Таблица: {summary_path}")
    return int(passed_count != len(cases))


if __name__ == "__main__":
    raise SystemExit(main())
