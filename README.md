# gas_dynamics

Команды выполняются из корня проекта в Linux или WSL. Для сборки нужны GCC с поддержкой C++20, CMake 3.21 и новее и Ninja.

## Виртуальное окружение

```bash
sudo apt install g++ cmake ninja-build python3-venv
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib
```

## Сборка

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
- `initial_state` — CSV с колонками `rho,u,P` и `N` строками начальных условий.
- `boundary` — условия слева и справа. Доступны `zero_gradient`, `wall` и `periodic`.
- `time` — конечное время `t_end` и число Куранта `CFL`. Для записи промежуточных слоёв вместо `latest_step_only` задайте `out_time_interval` или `out_step_interval`.
- `modules` — схема, уравнение состояния и решатель Римана с параметрами. Схемы: `godunov`, `godunov_kolgan`, `gkr` и `eno`. Плотность, давление, `t_end` и `CFL` должны быть положительными, для идеального газа `gamma > 1`.

Для ENO3 и WENO5 задайте `"solver": {"name": "eno", "options": {"weighted": "false"}}` или `"weighted": "true"` соответственно. Нужна равномерная сетка. Для реконструкции в консервативных переменных добавьте в `options` `"reconstruction_variables": "conservative"`. По умолчанию используется характеристическая реконструкция.

Пути в конфиге задаются относительно текущего рабочего каталога. Результаты записываются в каталог `path`.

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

Серия 1 проверяет точный решатель Римана, серия 2 — профили, серия 3 — CFL, серия 4 — сходимость, серия 5 — время расчёта.

## Настройка тестов

Настройки находятся в `python/test/suite.json`, начальные условия задач Торо — в `python/test/toro.json`.

- `solvers` — схемы для расчётов: `godunov`, `godunov_kolgan`, `gkr`, `eno3`, `weno5`.
- `riemann_solver` — модуль решателя Римана. По умолчанию используется `exact`. Его параметры задаются в `riemann_params`.
- `series` — настройки серий. В `runs` указываются задачи `tests`, числа ячеек `N` и числа Куранта `CFL`.
- `CFL_by_solver` задаёт CFL для отдельных схем, `CFL_by_N` — по одному CFL для каждой сетки.
- `CFL_from` позволяет серии 5 использовать CFL из серии 3 при совместном запуске. Серия 3 должна идти раньше в `suite.json`.
- `entropy_wave` задаёт параметры гладкой волны.
