import argparse
import subprocess
import sys
from datetime import datetime
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
ROOT = SCRIPTS.parent
DEFAULT_CONFIG = ROOT / "tests/suite.json"
DEFAULT_BIN = ROOT / "build/release/bin"
RESULTS = ROOT / "tests/results"


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("series", nargs="*")
    parser.add_argument("--bin-dir", type=Path, default=DEFAULT_BIN)
    args = parser.parse_args()

    selection = []
    for number in args.series:
        if number == "1":
            selection.append("riemann")
        elif number in {"2", "3", "4", "5"}:
            selection.append(f"part{number}")
        else:
            parser.error("Используйте номера серии от 1 до 5")

    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    directory = RESULTS / timestamp
    directory.mkdir(parents=True)

    print(f"Прогон тестов: {directory}", flush=True)

    prepare_args = ["--config", str(DEFAULT_CONFIG), "--bin-dir", str(args.bin_dir.resolve())]

    # добавляем, какие серии расчетов запускаются
    if selection:
        prepare_args.extend(["--series", *selection])

    # prepare_args нужны только первому скрипту
    commands = [
        ("prepare_tests.py", prepare_args),
        ("execute_tests.py", []),
        ("plots_tests.py", []),
    ]

    for script, extra in commands:
        subprocess.run(
            [sys.executable, str(SCRIPTS / script), "--run-dir", str(directory), *extra],
            check=(script == "prepare_tests.py"),
        )


if __name__ == "__main__":
    main()
