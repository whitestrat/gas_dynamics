# gas_dynamics

Команды выполняются из корня проекта в Linux или WSL. Нужны компилятор C++20, CMake 3.21+, Make и Python 3.9+.

## Окружение

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib
```

## Сборка

```bash
cmake --preset release && cmake --build --preset release --parallel
cmake --preset debug && cmake --build --preset debug --parallel
```

Бинарники лежат в `build/release/bin/` и `build/debug/bin/`.

## Отдельный расчёт

```bash
./build/release/bin/gd1d /путь/к/config.json
```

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


- `path` — новый каталог результатов. Пути в конфиге `gd1d` отсчитываются от рабочего каталога.
- `mesh` — CSV с колонкой `x` и `N+1` возрастающими координатами узлов.
- `initial_state` — CSV с колонками `rho,u,P`. Формат `cells` содержит `N` строк. Для `"initial_state_layout": "points"` нужны `4*N+1` строк: грани, центры и две внутренние точки Гаусса каждой ячейки. Общие грани записываются один раз.
- `boundary` — `zero_gradient`, `wall` или `periodic` на каждой границе. `time` задаёт конец расчёта, CFL и частоту вывода. Вместо `latest_step_only` можно задать `out_time_interval` или `out_step_interval`.
- `modules` — схема, уравнение состояния и решатель Римана. Схемы `godunov`, `godunov_kolgan`, `gkr`, `eno`, `maccormack`. Для ENO3 и WENO5 у `eno` задаётся `options.weighted` со значением `"false"` или `"true"`. Для Мак-Кормака решатель Римана можно опустить.

Для переноса запустите `build/release/bin/transfer config.json`. Укажите `type = "transfer"`, положительную `transfer_velocity`, равномерную сетку и начальные данные в колонке `u`. Схемы `ugoloc`, `lax_friedrichs`, `lax_wendroff`, `beam_warming`, `tvd`. У TVD параметр `solver.options.limiter` принимает `minmod`, `vanLeer`, `superbee` или `MC`.

Для «креста» запустите `build/release/bin/cross_test config.json`. Укажите `type = "cross_test"`, узловую сетку `mesh`, разрыв `discontinuity`, состояния `states.left` и `states.right`, схему `cross` и уравнение состояния. Форму энергии задаёт `solver.options.energy`, вязкость — `viscosity.type`. Пути отсчитываются от каталога конфига.

## Тесты

```bash
ctest --preset all
python python/test/run_tests.py 1 2 3
```

Первая команда выполняет все серии и строит графики в `results/`. Вторая запускает выбранные серии.

1. Точный решатель Римана и законы сохранения.
2. Профили Сода и Торо.
3. Подбор CFL.
4. Сходимость.
5. Сравнение времени и погрешности.
6. Сравнение решателей Римана.
7. Линейный перенос.
8. Схема «крест».

Таблица записывается в `results/table.csv`. Настройки серий находятся в python/test/suite.json, условия задач Торо — в python/test/toro.json. В `runs` задаются задачи, схемы, сетки и CFL. Через `solver_options`, `riemann_by_solver` и `riemann_solvers` задаются параметры схем и решатели Римана.

## Slurm

```bash
bash python/cluster/submit.sh
```

На узле раздела `compute` нужны компилятор C++20, CMake, Make, Python, NumPy и Matplotlib. Скрипт ставит в очередь сборку и расчёты. Обработка запускается через `afterok`. Журналы находятся в `logs/`.

Повторная обработка сохранённого прогона

```bash
python python/cluster/postprocess.py results/runs/<имя_прогона>
```
