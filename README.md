# gas_dynamics

Расчёт одномерных течений газа схемами Годунова, Годунова–Колгана
и Годунова–Колгана–Родионова.

## Установка

Для сборки в Linux или WSL нужны GCC с поддержкой C++20, CMake 3.21 и новее
и Ninja. Для тестов и графиков нужны Python 3, NumPy и Matplotlib.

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
окружения. Вторая компилирует программы в `build/release/bin/`, а модули
в `build/release/modules/`. 

Для отладочной сборки выполните:

```bash
cmake --preset debug -DPython3_EXECUTABLE="$VIRTUAL_ENV/bin/python"
cmake --build --preset debug --parallel
```

## Запуск расчёта

```bash
./build/release/bin/gd1d путь/к/config.json
```

Конфиг задаёт сетку, начальные и граничные условия, время, CFL, схему
и путь для записи. Пример постановки есть в `python/test1d.ipynb`.

### Тесты

Проверка потоков Римана запускается через CTest. Для серий Торо, перебора
CFL, сходимости и замеров времени есть цель `godunov_tests`.

```bash
ctest --preset release
cmake --build --preset release --target godunov_tests
```

| Серия | Команда | Постановок |
| --- | --- | ---: |
| Профили пяти тестов Торо | `python python/run_godunov_tests.py 2` | 15 |
| Перебор CFL | `python python/run_godunov_tests.py 3` | 468 |
| Порядок точности | `python python/run_godunov_tests.py 4` | 213 |
| Вычислительные затраты | `python python/run_godunov_tests.py 5` | до 36 |

Команда `python python/run_godunov_tests.py all` выполняет эти серии по
порядку. По умолчанию программы берутся из `build/release/bin`. Для другой
сборки можно задать каталог через `--bin-dir`.

Начальные условия Торо заданы в `tests/godunov/toro.json`. Размеры сеток, CFL
и параметры гладкой волны находятся в начале `python/run_godunov_tests.py`.
На гладкой волне используются периодические границы и точные начальные
средние плотности по ячейкам.

### Результаты тестов

Результаты сохраняются в `tests/godunov/`. У каждого запуска своя папка,
например `tests/godunov/toro_1/part2/godunov/n200_cfl0.45/`.
При повторном запуске скрипт создаёт папку с `_run2` на конце и так далее.


