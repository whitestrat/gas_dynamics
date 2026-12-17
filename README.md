# gas_dynamics

Расчёт одномерных течений газа схемами Годунова, Годунова–Колгана
и Годунова–Колгана–Родионова.

## Установка

Для сборки в Linux или WSL нужны GCC с поддержкой C++20, CMake 3.21 и новее
и Ninja. Для тестов нужны Python 3.9 и NumPy. Matplotlib нужен для графиков серий 2–5.

```bash
sudo apt update
sudo apt install g++ cmake ninja-build python3-venv
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib
```

## Сборка

```bash
cmake --preset release -DPython3_EXECUTABLE="$VIRTUAL_ENV/bin/python"
cmake --build --preset release --parallel
```

Первая команда настраивает сборку и выбирает Python из виртуального
окружения. Вторая компилирует программы в `build/release/archive7/bin/`, а модули
в `build/release/archive7/modules/`.

Для отладочной сборки выполните:

```bash
cmake --preset debug -DPython3_EXECUTABLE="$VIRTUAL_ENV/bin/python"
cmake --build --preset debug --parallel
```

## Запуск

Сборка выпускает программу `riemann_problem` и шесть подключаемых модулей. Для
запуска на своей постановке передайте путь к `config.json`. Программа сохраняет
CSV рядом с ним.

```bash
./build/release/archive7/bin/riemann_problem /путь/к/config.json
```

Подготовить постановку и запустить программу из Python можно так.

```bash
PYTHONPATH=python .venv/bin/python - <<'PYTHON'
from pathlib import Path
from tempfile import mkdtemp
from calculation import Calculation
from riemann_problem import RiemannProblem

folder = Path(mkdtemp(prefix="gas-riemann-"))
task = RiemannProblem(mesh=folder / "mesh.csv")
Calculation(folder, task).run()
print(folder)
PYTHON
```

## Тесты

```bash
ctest --preset release
.venv/bin/python python/run_tests.py 1
```

Обе команды запускают проверку задачи Сода из `tests/toro.json` на
`riemann_problem`. Проверяются давление и скорость в звёздной области, сетка,
времена и содержимое слоёв CSV. Запуск `run_tests.py` без номера выбирает
серию 1. CTest сохраняет результаты в `build/release/tests/results/`, прямой
запуск сохраняет их в `tests/results/`. Выходной каталог можно указать через
`--results-dir`. Для конфигурации Debug передайте `--bin-dir build/debug/archive7/bin`
при прямом запуске или используйте `ctest --preset debug`.

`gd1d`, три схемы и `test_riemann.cpp` требуют исправления интерфейсов C++.
Серии 2–5 зависят от `gd1d` и `godunov_reference`. Исходник эталона
`tests/reference/exact_reference.cpp` отсутствует. `riemann_problem` линейно
интерполирует состояния внутри веера разрежения. Её профили подходят для
проверки вывода и демонстрации, а численные эталоны серий 2–5 требуют точного решения.

По умолчанию тестовые конфиги задают `modules.solver.name` и
`time.latest_step_only`. Строковые опции конкретной схемы можно задать
в `solver_options` в `suite.json`, например
`"solver_options": {"godunov_kolgan": {"reconstruction": "minmod"}}`.
Флаг `--solver-format current` выбирает прежний формат входа.

`run_tests.py` последовательно запускает `prepare_tests.py` для
подготовки конфигов и эталонов, `execute_tests.py` для расчётов и таблиц,
затем `plots_tests.py` для построения графиков.

| Серия | Что проверяется |
| --- | --- |
| `part2` | Профили плотности, скорости, давления и внутренней энергии на пяти тестах Торо |
| `part3` | Перебор CFL, ошибка плотности, лишняя полная вариация и таблица `cfl_limits.csv` |
| `part4` | Ошибки и порядок сходимости на тестах Торо и гладкой энтропийной волне |
| `part5` | Ошибка от времени счёта и разбивка времени шага по этапам. CFL берётся из `part3`, если серия включена в прогон |
| `riemann` | Запуск задачи Сода и проверка численных результатов и CSV |

В [suite.json](tests/suite.json) список `solvers` задаёт схемы для всех
расчётных серий. В каждой серии блок `runs` задаёт постановки, сетки и CFL.
`CFL_by_solver` задаёт особые CFL для отдельной схемы. Начальные состояния
Торо берутся из `tests/toro.json`.

Для новой схемы с тем же форматом входа и выхода добавьте имя собранного
модуля `gd1d` в общий список `solvers`.

### Результаты тестов

У каждого прогона свой каталог `tests/results/<прогон>/`. Пример запуска
схемы внутри него: `part2/toro_1/gkr/n200_cfl0.45/`. В папке запуска лежат
`config.json`, `reference.csv`, файлы решателя, `run.log`, `result.json`
и `profile.csv` для построения графика. В каждой серии есть `summary.csv`,
а графики расчётных серий лежат в `plots/`. В серии 5 разбивка по этапам
берётся из накопленных значений в `c.csv`. Диаграмма `step_times_n*.png`
показывает миллисекунды на один шаг для каждой схемы.
В режиме `archive7` при отсутствии накопленных замеров график ошибки
строится по `wall_seconds`, времени запуска программы, расчёта и записи.
Этот замер включает ввод-вывод. Без счётчика шагов и сумм по этапам
диаграммы среднего времени шага не строятся.

Явно заданный `CFL` или `CFL_by_solver` имеет приоритет. Если CFL не указан
и серия из `CFL_from` включена в прогон, она должна идти раньше серии замеров.
Второй этап подставляет найденный `CFLmax` в готовый конфиг. Если перебор
выполнился и допустимого CFL нет, замер получает статус `skipped`.

Если серия перебора не включена, берётся значение из `prepare_tests.py`.
Для ГК это 0.4 по результатам прежнего перебора на Торо 1 при N=400.
Для остальных схем используется 1.0.

Разрушения схем записываются как `breakdown` и учитываются при исследовании
устойчивости. При ошибке подготовки остальные этапы пропускаются. Статусы
расчётов и проверок остаются в `summary.csv` и журналах.
