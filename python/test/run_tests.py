import argparse
import shutil
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from calculation import DEFAULT_BIN
from execute_tests import execute
from prepare_tests import prepare
from plots_tests import plot

DEFAULT_CONFIG = Path("python/test/suite.json")
RESULTS = Path("results")

def run(numbers=(), bin_dir=DEFAULT_BIN, output=RESULTS, config=DEFAULT_CONFIG,
        *, run_name=None, calculate_only=False):

    try:
        selection = []
        for arg in numbers:
            number = int(arg)
            if number == 1:
                selection.append("riemann")
            else:
                selection.append(f"part{number}")

        if run_name is None:
            run_name = datetime.now().strftime("%Y%m%d-%H%M%S")

        output = Path(output).resolve()
        root = output / "runs" / run_name
        bin_dir = Path(bin_dir).resolve()
        config = Path(config).resolve()
        
        print(f"Прогон тестов: {root}")

        root.mkdir(parents=True)
        if calculate_only:
            shutil.copyfile(config, root / "suite.json")
        plans = prepare(config, root, bin_dir, selection)
        plots, summary, failed = execute(root, plans, bin_dir, output, calculate_only=calculate_only)

        if plots and not calculate_only:
            plot(root, output, plots)

        message = "Прогон завершён."
        if summary:
            message += f" {summary}."
        print(message)

    except (OSError, ValueError, KeyError, RuntimeError) as error:
        print(f"Прогон прерван: {error}", file=sys.stderr)
        return 1

    return int(failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("numbers", nargs="*")
    parser.add_argument("--bin-dir", type=Path, default=DEFAULT_BIN)
    parser.add_argument("--output", type=Path, default=RESULTS)
    parser.add_argument("--run-name")
    parser.add_argument("--calculate-only", action="store_true")
    args = parser.parse_args()
    sys.exit(run(args.numbers, bin_dir=args.bin_dir, output=args.output,
                 run_name=args.run_name, calculate_only=args.calculate_only))
