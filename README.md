# gas_dynamics

Команды выполняются из корня проекта в Linux или WSL. Для сборки нужны GCC с поддержкой C++20, CMake 3.21 и новее и Make.

## Виртуальное окружение

```bash
sudo apt install g++ cmake make python3-venv
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib
```

## Сборка

Если в `build/release` или `build/debug` остался кэш Ninja, перенесите соответствующий каталог перед настройкой CMake.

```bash
cmake --preset release && cmake --build --preset release --parallel

cmake --preset debug && cmake --build --preset debug --parallel
```

Бинарники находятся в `build/release/bin/` или `build/debug/bin/`, модули — в соседней папке `modules/`.

## Отдельный расчёт

```bash
./build/release/bin/gd1d /путь/к/config.json
```

Пример `config.json`:

```json
{
  "type": "gd1d",
  "path": "results/my_run",
  "mesh": "mesh.csv",
  "initial_state": "initial_state.csv",
  "boundary": {
    "left": {"type": "zero_gradient", "params": {}},
    "right": {"type": "zero_gradient", "params": {}}
  },
  "time": {"t_end": 0.1, "CFL": 0.4, "latest_step_only": true},
  "modules": {
    "solver": {"name": "godunov"},
    "eos": "ideal_gas",
    "eos_params": {"gamma": 1.4},
    "riemann_solver": "exact",
    "riemann_params": {"eps": 1e-6, "max_iter": 100}
  }
}
```

- `path` — каталог результатов. Укажите новый каталог без результатов предыдущего расчёта.
- `mesh` — CSV с колонкой `x` и `N + 1` возрастающими координатами узлов.
- `initial_state` — CSV с колонками `rho,u,P`. По умолчанию формат `cells` содержит `N` строк. Для формата с пятью точками укажите `"initial_state_layout": "points"`.
- `boundary` — условия слева и справа. Доступны `zero_gradient`, `wall` и `periodic`.
- `time` — конечное время `t_end` и число Куранта `CFL`. Для записи промежуточных слоёв вместо `latest_step_only` задайте `out_time_interval` или `out_step_interval`.
- `modules` — схема, уравнение состояния и решатель Римана с параметрами. Схемы: `godunov`, `godunov_kolgan`, `gkr`, `eno` и `maccormack`. Плотность, давление, `t_end` и `CFL` должны быть положительными, для идеального газа `gamma > 1`.

Для ENO3 и WENO5 задайте `"solver": {"name": "eno", "options": {"weighted": "false"}}` или `"weighted": "true"` соответственно. Нужна равномерная сетка. Для реконструкции в консервативных переменных добавьте в `options` `"reconstruction_variables": "conservative"`. По умолчанию используется характеристическая реконструкция.

Для `godunov_kolgan` и `gkr` в `solver.options` можно задать `reconstruction` (`minmod` по умолчанию, `vanLeer` или `godunov`), а также `use_max_reconstruction` (`semenov` или `simultaneous_tilt`).

Для Мак-Кормака укажите `"solver": {"name": "maccormack"}`. Решатель Римана можно опустить. В `options` задаются `pattern` (`forward_backward` по умолчанию, `backward_forward` или `alternating`) и `viscosity` (строка с коэффициентом или `"None"`).

Пути в конфиге задаются относительно текущего рабочего каталога. Результаты записываются в каталог `path`.

### Формат начальных данных с пятью точками

В `initial_state.csv` на ячейку записываются левая грань, левая точка Гаусса, центр, правая точка Гаусса и правая грань. Общие грани записываются один раз, всего `4*N+1` строк. Мак-Кормак берёт значение в центре. Остальные схемы вычисляют средние консервативные величины по трём внутренним точкам.

`RiemannProblem` запускает `riemann_problem`. В конфиге указываются `left`
и `right`, координата разрыва `discontinuity` и конечное время `time.t_end`.
Программа записывает один слой в центрах ячеек.

### Перенос и схема «крест»

```bash
./build/release/bin/transfer /путь/к/config.json
./build/release/bin/cross_test /путь/к/config.json
```

Для переноса задайте `"type": "transfer"`, положительную `transfer_velocity`, равномерную сетку и CSV начальных данных с колонкой `u`, одной строкой на ячейку. Класс `Transfer` в Python подготавливает такой файл. Имена модулей: `ugoloc`, `lax_friedrichs`, `lax_wendroff`, `beam_warming`, `tvd`. Для `tvd` укажите `solver.options.limiter`: `minmod`, `vanLeer`, `superbee` или `MC`.

Для «креста» задайте `"type": "cross_test"`, узловую сетку `mesh` (CSV или объект с `x_min`, `x_max`, `N`), координату разрыва `discontinuity` и `states.left`, `states.right` с полями `density`, `velocity`, `pressure`. В `modules` укажите `solver.name = "cross"`, `eos = "ideal_gas"`, `eos_params.gamma` и `solver.options.energy`: `nondivergent`, `divergent` или `weighted`. В `viscosity.type` доступны `nothing`, `linear`, `quadratic` и `total`. Пути для «креста» отсчитываются от каталога конфига.

## Запуск тестов

Сначала соберите Release и активируйте окружение.

```bash
ctest --preset all
```

Команда запускает все серии и строит графики в `results/`. Общая таблица расчётов записывается в `results/table.csv`.

Для отдельных серий укажите их номера:

```bash
python python/test/run_tests.py 1 2 3
```

1. Точный решатель Римана на Соде и пяти задачах Торо, сохранение массы, импульса и полной энергии.
2. Профили Сода при N=200 и Торо 1–5 при N=100 и 200. Ширина фронтов Сода записывается в `results/sod/sod/widths.csv`.
3. Подбор CFL.
4. Сходимость на Соде и гладкой волне. Графики и средний порядок на Соде находятся в `results/convergence/`.
5. Сравнение времени цикла без вывода (`cpu_s`) при заданной погрешности. Графики и характеристики машины находятся в `results/compare/`.
6. Сравнение пяти решателей Римана на Соде и Торо 1–5 при N=100.
7. Линейный перенос. Сходимость на синусоиде, перенос составного профиля за пять периодов и изменение полной вариации. Графики в `results/linear/`.
8. Схема «крест». Сод и Торо 3 с четырьмя режимами вязкости и тремя формами уравнения энергии. Графики в `results/cross/`.

### Запуск через Slurm

На кластере с разделом `compute` выполните команду.

```bash
bash python/cluster/submit.sh
```

На узле нужны CMake, Make, компилятор C++20 и Python 3 с NumPy и Matplotlib.
Первое задание собирает Release и выполняет серии. После его успешного
завершения Slurm запускает обработку с зависимостью `afterok`. Она создаёт
`results/table.csv` и графики. Журналы записываются в `logs/slurm-<JOBID>.out`.

Графики и таблицу можно построить повторно по сохранённому прогону.

```bash
python3 python/cluster/postprocess.py results/runs/20261221-210316
```

## Настройка тестов

Для Сода и Торо эталон берётся в центрах ячеек из `riemann_problem`.
Для гладкой волны средние по ячейкам вычисляются аналитически в Python.

Настройки находятся в `python/test/suite.json`, начальные условия задач Торо — в `python/test/toro.json`.

Для Торо в `suite.json` указаны контрольные центры на сетке из 100 ячеек на [0,1]. Каждая строка `samples` содержит индекс ячейки от нуля и эталонные `rho, u, p`.

- `solvers` — схемы для расчётов. `semenov` и `semenov_sim` запускают Годунова–Колгана с соответствующей реконструкцией. `solver_options` задаёт параметры схемы, `initial_state_layout` — формат начальных данных.
- `riemann_solver` — общий решатель Римана, по умолчанию `exact`. Его параметры задаются в `riemann_params`. `riemann_by_solver` задаёт решатель отдельно для схемы, `riemann_solvers` — набор решателей с параметрами для перебора.
- Для `hll` параметры `[0]`, `[1]`, `[2]` выбирают оценки Дэвиса, Эйнфельдта и по давлению. Для `hllc` доступны `[1]` и `[2]`. Для Ошера `[1]` задаёт P-порядок, `[-1]` — O-порядок.
- `series` — настройки серий. В `runs` указываются задачи `tests`, числа ячеек `N` и числа Куранта `CFL`.
- `CFL_by_solver` задаёт CFL для отдельных схем, `CFL_by_N` — по одному CFL для каждой сетки. `CFL_power` умножает заданный CFL на степень шага сетки. Для WENO5 на гладкой волне показатель 2/3 даёт шаг по времени пропорциональный Δx^(5/3).
- `CFL_from` позволяет серии 5 использовать CFL из серии 3 при совместном запуске. Серия 3 должна идти раньше в `suite.json`.
- `entropy_wave` задаёт параметры гладкой волны.
