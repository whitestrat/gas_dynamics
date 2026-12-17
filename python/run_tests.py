import argparse
import subprocess
import sys
from datetime import datetime
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
ROOT = SCRIPTS.parent
DEFAULT_CONFIG = ROOT / "tests/suite.json"
DEFAULT_BIN = ROOT / "build/release/archive7/bin"
RESULTS = ROOT / "tests/results"


def main():
    parser = argparse.ArgumentParser(description="Запуск тестовых серий газодинамики")
    parser.add_argument("series", nargs="*")
    parser.add_argument("--bin-dir", type=Path, default=DEFAULT_BIN)
    parser.add_argument("--results-dir", type=Path, default=RESULTS)
    parser.add_argument("--solver-format", choices=("current", "archive7"), default="archive7")
    args = parser.parse_args()

    selection = []
    for number in args.series or ["1"]:
        if number == "1":
            selection.append("riemann")
        elif number in {"2", "3", "4", "5"}:
            selection.append(f"part{number}")
        else:
            parser.error("Используйте номера серии от 1 до 5")

    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    directory = args.results_dir.resolve() / timestamp
    directory.mkdir(parents=True)

    print(f"Прогон тестов: {directory}", flush=True)

    prepare_args = [
        "--config", str(DEFAULT_CONFIG), "--bin-dir", str(args.bin_dir.resolve()),
        "--solver-format", args.solver_format,
    ]

    prepare_args.extend(["--series", *selection])
    commands = [("prepare_tests.py", prepare_args), ("execute_tests.py", [])]
    if any(name != "riemann" for name in selection):
        commands.append(("plots_tests.py", []))

    status = 0
    for script, extra in commands:
        result = subprocess.run(
            [sys.executable, "-B", str(SCRIPTS / script), "--run-dir", str(directory), *extra],
            check=False,
        )
        if script == "prepare_tests.py" and result.returncode:
            return result.returncode
        status = status or result.returncode
    return status


if __name__ == "__main__":
    raise SystemExit(main())
