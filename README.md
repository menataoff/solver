# Одномерная газовая динамика

## Выбор задачи

[config.yaml](config.yaml) содержит каталог задач и настроек. При запуске `./run.sh config.yaml` по умолчанию решается задача Сода методом Годунова с HLLC. Профиль записывается в `results/manual.csv`. Для запуска другой задачи достаточно поменять верхнюю часть файла, сохранив разделы `tasks`, `schemes` и `solvers`.

```yaml
problem: {test: toro_3}
method: {scheme: rk3, solver: hllc, reconstruction: eno3}
grid: {cells: 100, cfl: 0.4}
output: {destination: file, mode: profile, file: results/toro3.csv, overwrite: true}
```

| Выбор | Откуда берутся параметры |
|---|---|
| `problem.test` | `tasks` задаёт модель, область, НУ, ГУ, сетку и время |
| `method.scheme` | `schemes` задаёт параметры численной схемы |
| `method.solver` | `solvers` задаёт параметры потока или скалярной модели |
| Верхние секции | Явно указанные значения имеют приоритет над настройками каталога |

Настройки метода объединяются в порядке `schemes → solvers → method`. Для HLL и HLLC в каталоге выбран `einfeldt`. В старом плоском YAML при отсутствии `wave_speeds` сохраняется `davis`. При сравнении результатов указывай одинаковую оценку скоростей.

Можно переопределять отдельные значения в `gas`, `domain`, `initial`, `boundary`, `cavity`, `grid` и `output`. Например, для Сода `initial: {left: {u: 0.3}}` меняет только левую скорость. При переходе с профиля на разрыв задай обе стороны и `domain.discontinuity`. Для периодичности укажи обе границы.

| Задача в каталоге | Пример method |
|---|---|
| `sod`, `toro_1` … `toro_5`, `custom` | `{scheme: gkr, solver: hllc}`, `{scheme: cross, energy: weighted}` или `{scheme: none, solver: exact}` |
| `smooth` | `{scheme: rk3, solver: hllc, reconstruction: weno5, time_step: weno_smooth}` |
| `lin_sine`, `combined` | `{scheme: upwind, solver: linear, speed: 1}` |
| `hopf` | `{scheme: maccormack, solver: hopf}` |
| `cavity` | `{scheme: maccormack_2d, solver: none}` |

При смене задачи замени весь блок `method`, чтобы не оставить прежний поток. Если `method.solver` пропущен, для скалярных задач он определяется по модели, для точного решения используется `exact`, для креста и газового Мак-Кормака — `none`.

Отдельные конфиги в `examples/` работают самостоятельно. В C++ после чтения YAML модель доступна через `config.problem.model`, проверки переноса и скалярной задачи — через `config.problem.linear()` и `config.problem.scalar()`.

## Участники и основные модули

| Автор в Git | Вклад |
|---|---|
| Alexey | Архитектура решателей, точное решение Римана, сетки, «крест», Мак-Кормак, серии расчётов и визуализация |
| nikitazilin0905-afk | ГК и ГКР, реконструкции Семёнова, ENO и WENO, характеристические переменные, SSP RK3, гладкая волна |
| PolonskiyMax | Модульный YAML, приближённые решатели Римана, схемы переноса и TVD, диагностика полной вариации и времени |

## Серии расчётов к зачёту

Из корня проекта в Linux или WSL достаточно одной команды.

```bash
./run.sh
```

Нужны Bash, CMake, компилятор C++17 и Python 3.10+ с venv и pip. При первом запуске нужен доступ к зависимостям CMake и PyPI. Скрипт собирает Release в `build/scripts`, запускает CTest, расчёты, строит таблицы, графики и PDF и проверяет численные допуски. Повторный запуск заменяет результаты серии. [Все ответы и ДЗ](otchety/README.md) · [Чек-лист](DONE.md).

Для PDF домашних заданий установите Tectonic (проверено с 0.15.0) или XeLaTeX с пакетами `amsmath`, `fontspec`, `graphicx`, `fancyhdr` и `geometry`. Генератор ищет Tectonic в `PATH` и рядом с Python в виртуальном окружении, затем XeLaTeX в `PATH`. При первом запуске Tectonic скачивает файлы TeX и сохраняет их в кеше. Кириллические шрифты DejaVu берутся из Matplotlib.

| Команда | Действие |
|---|---|
| `./run.sh test` | Сборка и CTest |
| `./run.sh calculate` | Тесты, расчёты и исходные CSV в `build/studies/` |
| `./run.sh reports` | Повторная обработка этих CSV без расчёта |
| `./run.sh scripts/check_results.py` | Проверка уже сохранённой `results/table.csv` |

В `configs/linear` лежат серии переноса, в `configs/gas` — Эйлер, крест и потоки, в `configs/homework` — четыре ДЗ. В `configs/riemann_exact_profiles` находятся отдельные конфиги точных решений. В описании серии каждая комбинация из списков задач, методов, сеток, CFL и вариантов даёт один запуск. `scripts/series.py` берёт условия из `tasks` в `config.yaml`, задаёт метод и сохраняет получившиеся YAML рядом с профилями. Для HLL и HLLC в серии используется значение по умолчанию плоского формата Davis.

В `build/studies/runs.csv` хранится список запусков, в `solutions.csv` — ячейки, в `stats.csv` — статистика. Связь по `run_id`. Для своей серии одномерных сеточных профилей можно добавить в `output` поля `tables: build/own` и `run_id: 1`. При каждом следующем запуске с той же папкой нужен новый номер, поскольку строки дописываются. Для обычного рисунка достаточно `output.file`.

## Собственная задача за два запуска

1. Скопируйте [examples/my_case.yaml](examples/my_case.yaml) в `examples/mine.yaml`. Измените `initial.left`, `initial.right`, `domain.discontinuity`, границы, метод, `grid.cells`, `grid.cfl` и `output.sample_time`. Задайте свободный путь `output.file`, например `build/mine/solution.csv`. При `overwrite: true` старый профиль по этому пути заменяется.
2. Выполните `./run.sh examples/mine.yaml`. Для запуска через C++ скопируйте [scripts/my_case.cpp](scripts/my_case.cpp) в `scripts/mine.cpp` и укажите свой YAML. В этом случае команда расчёта — `./run.sh scripts/mine.cpp`. CMake сам найдёт файл. Для нескольких вариантов добавьте вызовы с разными YAML и путями вывода.

```cpp
#include "mpz_solver/mpz_solver.hpp"

int main() {
    MPZSolver solver;
    solver.solve("examples/mine.yaml");
}
```

3. В [visualise/visualise.py](visualise/visualise.py) задайте путь к этому профилю, подпись и путь к картинке. Выполните `./run.sh visualise/visualise.py`.

```python
from visualiser import Visualiser

vis = Visualiser()
vis.plot_profile("build/mine/solution.csv", labels=["ГКР"], style="both",
                 save_path="build/mine/profile.png", show=False)
```

Для сравнения передайте список путей и столько же подписей. Режимы `points`, `line` и `both` показывают точки, линию или оба слоя. Одна точка соответствует одной ячейке. Готовый пример без правок запускается командами `./run.sh scripts/my_case.cpp` и `./run.sh visualise/visualise.py`. Результат — `build/my_case/profile.png`.

## Очередь Slurm

Из корня на общей файловой системе загрузите доступные на узлах модули GCC с C++17, CMake и Python с venv через `module load`. Имена и версии зависят от кластера, список показывает `module avail`. Окружение передаётся обеим задачам. На узлах без интернета заранее подготовьте зависимости. Команда `./scripts/cluster/submit.sh` ставит расчёт и обработку с зависимостью `afterok`. Выделяются четыре ядра для сборки, каждый расчёт однопоточный. Постановка в очередь и запуск на кластере не проверялись.

## Пример задачи Сода

```yaml
gas:
  gamma: 1.4

method:
  solver: exact
  scheme: none

domain:
  x_min: 0.0
  x_max: 1.0
  discontinuity: 0.5

initial:
  left:
    rho: 1.0
    u: 0.0
    p: 1.0
  right:
    rho: 0.125
    u: 0.0
    p: 0.1

# Эти условия применяются при расчёте на сетке
boundary:
  left:
    type: open
  right:
    type: open

output:
  destination: console
  mode: point
  file: output/sod.csv
  overwrite: false
  sample_x: 0.5
  sample_time: 0.25
  points: 1001
```

При положительном времени луч отбора определяется по формуле
`S = (output.sample_x - domain.discontinuity) / output.sample_time`.
В примере `S = 0`. Для проверки чтения параметров и вызова точного решателя ожидаются следующие значения с округлением до шести знаков.

| Величина | Значение |
|---|---:|
| Плотность | 0.426319 |
| Скорость газа | 0.927453 |
| Давление | 0.303130 |

Нулевое значение `S` означает, что точка наблюдения неподвижна на месте начального разрыва. Газ проходит через неё с ненулевой скоростью.

## Поля и типы

Структуры определены в [config.hpp](include/data_manager/config.hpp). Поле `method.solver` читается в `config.solver.riemann_solver`, а `method.scheme` — в `config.solver.solver`.

| Секция | Поле в C++ | Назначение |
|---|---|---|
| `gas` | `EnvironmentProperties gas` | Свойства газа, общие для обеих сторон |
| `method` | `SolverConfig solver` | Решатель локальной задачи и схема на сетке |
| `domain` | `DomainConfig domain` | Интервал и положение разрыва |
| `initial` | `InitialConfig initial` | Два поля типа `PrimitiveState`, по одному на сторону |
| `boundary` | `BoundaryConfig boundary` | Условия на внешних концах интервала |
| `output` | `OutputConfig output` | Место, время и способ вывода |

### Газ и начальные состояния

| Путь в YAML | Тип C++ | Назначение |
|---|---|---|
| `gas.gamma` | `double` | Показатель адиабаты, больше 1 |
| `initial.left.rho`, `initial.right.rho` | `double` | Плотность → `PrimitiveState::density` |
| `initial.left.u`, `initial.right.u` | `double` | Скорость вдоль оси x → `PrimitiveState::velocity` |
| `initial.left.p`, `initial.right.p` | `double` | Давление → `PrimitiveState::pressure` |

Используются типы из [state.hpp](include/state/state.hpp). После чтения конфигурации и до расчёта следует присвоить `env = config.gas`. Для текущей постановки обе начальные плотности и оба давления положительны. Вакуум может образоваться при распаде разрыва.

Все величины задаются в согласованных единицах. Допустимы безразмерные данные, как в примере Сода. Для размерных данных в СИ используются метры, секунды, кг/м³, м/с и Па.

### Метод расчёта

| Путь | Тип при чтении | Значение в примере | Смысл |
|---|---|---|---|
| `method.solver` | `std::string` | `exact` | Точный решатель локальной задачи Римана |
| `method.scheme` | `std::string` | `none` | Прямой отбор точного решения без шагов по времени на сетке |

Для сеточных схем локальная задача решается на каждой грани. В режиме `none` достаточно один раз вызвать `solve(left, right)`, затем вызывать `sample(solution, S)` для каждой точки наблюдения.

### Расчётная область

| Путь | Тип C++ | Назначение |
|---|---|---|
| `domain.x_min` | `double` | Левая граница интервала |
| `domain.x_max` | `double` | Правая граница интервала |
| `domain.discontinuity` | `double` | Абсолютная координата начального разрыва внутри интервала |

Слева от `discontinuity` действует `initial.left`, справа — `initial.right`. В режиме `none` интервал определяет участок наблюдения за решением на бесконечной прямой. Отражения от концов трубы в таком решении отсутствуют.

### Граничные условия

В режиме `none` секцию `boundary` можно опустить. Для сеточных схем задают `boundary.left` и `boundary.right` отдельно. Это позволит, например, задать разные фиксированные состояния на концах трубы.

| Значение `type` | Соответствие в [boundary.hpp](include/boundary/boundary.hpp) |
|---|---|
| `open` | `BoundaryType::Open` |
| `wall` | `BoundaryType::Wall` |
| `fixed` | `BoundaryType::Fixed` |
| `periodic` | `BoundaryType::Periodic` |
| `mixed` | `BoundaryType::Mixed` |

Для `fixed` нужно вложенное поле `state` с ключами `rho, u, p`, для `mixed` — числа `alpha` и `beta`. Правило заполнения для `mixed` пока не реализовано.

### Вывод результата

| Путь | Тип C++ | Когда используется |
|---|---|---|
| `output.destination` | `std::string` | `console` для терминала или `file` для файла |
| `output.file` | `std::string` | Путь к файлу при `destination: file`. При выводе в консоль игнорируется |
| `output.sample_time` | `double` | Момент наблюдения. Для автомодельного отбора требуется время больше нуля |
| `output.sample_x` | `double` | Абсолютная координата отдельной точки наблюдения |

При `overwrite: false` (по умолчанию) занятый путь `sod.csv` заменяется на `sod (1).csv`, затем `sod (2).csv` и т. д. При `overwrite: true` прежнее содержимое заменяется. Папки создаются автоматически.

Для прямой записи из C++ метод `manager.save_csv(path, data, overwrite)` принимает `std::vector<SolutionPoint>` и возвращает фактический путь к файлу.

## Варианты конфигурации

Следующие примеры заменяют или дополняют отдельные секции основного файла.

### Профиль вдоль трубы

По умолчанию `output.mode: point`. В режиме `profile` поле `points` типа `std::size_t` заменяет `sample_x`. По умолчанию выводится 1001 точка.

```yaml
output:
  mode: profile
  destination: file
  file: output/sod.csv
  sample_time: 0.25
  points: 1001
```

Число точек включает оба конца интервала и должно быть не меньше двух. Для `N = points` координаты равны `x_i = x_min + i * (x_max - x_min) / (N - 1)`, где `i` меняется от 0 до `N - 1`. При 1001 точке на отрезке [0, 1] расстояние между соседними точками равно 0.001. Число точек влияет только на детализацию вывода точного решения.

Столбцы CSV — `x,rho,u,p`.

### Параметры метода Ньютона

Эти поля задают параметры итераций для [RiemannSolver::solve](include/riemann_solver/riemann_solver.hpp). При отсутствии полей используются текущие значения по умолчанию.

```yaml
method:
  solver: exact
  scheme: none
  max_iterations_pressure: 16
  epsilon_pressure: 1.0e-6
```

- `max_iterations_pressure` — `std::size_t`, предельное число итераций поиска давления на контакте.
- `epsilon_pressure` — `double`, допуск для относительного изменения давления между итерациями.

### Схема Годунова

Класс [Grid](include/grid/grid.hpp) хранит физические и призрачные ячейки, координаты физических граней и по одному месту для потока на каждой грани. `cell(i)` обращается к физической ячейке `0…N−1`; `left_ghost(layer)` и `right_ghost(layer)` — к призракам, где слой `0` ближайший к области. `ghost_count` задаёт число призраков с каждой стороны. [EulerianSolver](include/solvers/eulerian.hpp) создаёт неподвижную сетку, задаёт начальные средние и заполняет призрачные ячейки. [GodunovSolver](include/solvers/godunov.hpp) вычисляет выбранные численные потоки на каждой грани и одновременно обновляет все физические ячейки.

```yaml
method:
  solver: exact
  scheme: godunov

grid:
  cells: 500
  ghost_layers: 2
  cfl: 0.9
```

Для всех сеточных схем секция `grid` обязательна: `cells` задаёт число физических ячеек, `ghost_layers` — число призрачных ячеек с каждой стороны (по умолчанию 2), `cfl` — коэффициент шага, не больше 1. При `scheme: none` сетка не нужна. Для вывода всего сеточного профиля задайте `output.mode: profile` и `output.destination: file`. Одномерный решатель сохраняет итоговый слой в указанный CSV. В режиме `profile` строки соответствуют центрам физических ячеек, а `output.points` на сеточное разрешение не влияет. Из ГУ для сетки сейчас доступны `open`, `wall`, `fixed` и `periodic`; `mixed` ещё не определено.

## Сеточные схемы и потоки

| Поле | Возможные значения |
|---|---|
| `method.scheme` для газа | `godunov`, `kolgan`, `gkr`, `rk3` |
| `method.solver` для газа | `exact`, `hll`, `hllc`, `roe`, `osher` |
| Без сетки | Только `solver: exact` вместе с `scheme: none` |

Каждая из этих сеточных схем газа работает с любым из пяти потоков.
Например, для ГКР с потоком HLLC в задаче Сода замените раздел `method` и добавьте `grid`.

```yaml
method: {solver: hllc, scheme: gkr}
grid: {cells: 200, ghost_layers: 2, cfl: 0.5}
```

[Solver](include/solvers/solver.hpp) ведёт общий цикл по времени, вызывает граничные условия и сохраняет каждый слой. Новая схема наследует [EulerianSolver](include/solvers/eulerian.hpp) или [LagrangeSolver](include/solvers/lagrange.hpp) и определяет `stable_dt()` и `update_grid(dt)`. Метод `get_solution()` собирает точку или профиль по текущим границам и состояниям ячеек.

[GodunovSolver](src/solvers/godunov.cpp) создаёт один [RiemannSolver](src/riemann_solver/riemann_solver.cpp) с настройками из конфигурации, на каждой грани вызывает `riemann.compute_flux(left, right)` и обновляет средние через разность потоков.
[KolganSolver](src/solvers/kolgan.cpp) восстанавливает значения на краях ячеек по приращениям `rho, u, p` с ограничителем minmod.
Для `kolgan` программа ограничивает фактический CFL значением 0.5 из-за осцилляций при больших шагах.
[GkrSolver](src/solvers/gkr.cpp) дополнительно прогнозирует состояние к середине шага, усредняя исходные и предсказанные примитивные переменные.
Методы `solve()` и `sample()` дают полное точное решение и его отбор. Выбор метода из конфигурации действует в `compute_flux()`.
При образовании вакуума поток Ошера использует точный отбор при S = 0.

### ENO-3 и WENO-5

Для `method.scheme: rk3` укажите реконструкцию `eno3` или `weno5` в `method.reconstruction`.
Значение `method.reconstruction_variables` по умолчанию — `characteristic`. Для ENO-3 можно выбрать `conservative`, чтобы реконструировать плотность, импульс и энергию по отдельности.

Чтобы сохранить номера шаблонов ENO и веса WENO, задайте путь к CSV в `output.reconstruction_file`. Программа записывает реконструкцию на слое `output.sample_time`. Правило `output.overwrite` применяется и к этому файлу.
Столбцы `x`, `face`, `cell` задают координату грани, индекс грани и индекс физической ячейки. `side` указывает сторону от общей грани, а `component` — характеристику `w1`–`w3` или одну из компонент `rho`, `momentum`, `energy`.
В `stencil` записывается номер шаблона ENO от 0 до 2. Столбцы `w0`, `w1`, `w2` содержат веса шаблонов. У ENO вес выбранного шаблона равен единице.
На периодической сетке стык записывается как грань 0 с двумя состояниями. На остальных внешних гранях записывается состояние физической ячейки.

Параметр `initial.profile: smooth` задаёт гладкую волну плотности `rho = 1 + 0.2 sin(2*pi*x)` при `u = p = 1`. В ячейки записываются точные средние. Пример использует периодические границы на отрезке `[0, 1]` и считает до `t = 1`. [Конфиг гладкой волны](examples/smooth.yaml)

Для проверки порядка WENO-5 на гладкой волне укажите `method.time_step: weno_smooth`. На равномерной сетке шаг равен `C * dx^(5/3) / max(|u| + c)`, где `C` задаётся в `grid.cfl`. При `dx > 1` шаг ограничен обычным CFL. Для сравнения при постоянном числе Куранта задайте `method.time_step: cfl`. Это значение используется по умолчанию. [Конфиг WENO-5 для гладкой волны](examples/smooth_rk3_weno5.yaml)

## Линейный перенос

[LinearSolver](src/solvers/linear.cpp) решает уравнение `q_t + speed * q_x = 0` на той же равномерной сетке.
Полный пример запускается командой `./run.sh examples/linear.yaml`.

```yaml
method: {solver: linear, scheme: tvd_minmod, speed: -1.0}
initial:
  left: {q: 1}
  right: {q: 0}
```

Скорость постоянна и может иметь любой знак. При нулевой скорости профиль сохраняется.
Для переноса секция `gas` не требуется. Выходные столбцы CSV — `x,q`.
Скаляр хранится в первой компоненте ячейки. На границах доступны `open`, парные `periodic` и `fixed` с `state: {q: 1}`.

| `method.scheme` | Минимум призрачных слоёв |
|---|---|
| `upwind`, `lax_friedrichs`, `lax_wendroff` | 1 |
| `beam_warming`, `tvd_minmod`, `tvd_vanleer`, `tvd_superbee`, `tvd_mc` | 2 |

Для проверки после сборки выполните `./run.sh test` из корня проекта.

### Реконструкция Семёнова

Для линейного переноса замените секцию `method` в `examples/linear.yaml`. Используйте `upwind` вместе с одной из реконструкций Семёнова.

```yaml
method:
  solver: linear
  scheme: upwind
  speed: 1.0
  reconstruction: semenov_sequential
  semenov_start: vanleer
```

Для газовой динамики эти же настройки реконструкции доступны в `kolgan` и `gkr`. В `reconstruction` задайте `semenov_sequential` для последовательного прохода или `semenov_simultaneous` для одновременного наклона.
В `semenov_start` доступны `zero` для нулевых наклонов, `minmod` по умолчанию и `vanleer` для начальных наклонов ван Лира. При одновременном наклоне начальные приращения ван Лира предварительно ограничиваются на общих гранях.
После расчёта программа выводит сумму проходов и максимум для одной скалярной реконструкции. Для газовой динамики сумма учитывает плотность, скорость и давление.

## Схема «крест»

[CrossSolver](src/solvers/cross.cpp) работает на подвижной сетке с одинаковой массой ячеек.
Пример Сода до t = 0.2 запускается командой `./run.sh examples/cross.yaml`.
В [примере](examples/cross.yaml) задано 200 ячеек. В CSV выводятся текущие координаты центров и средняя скорость соседних узлов.

```yaml
method:
  solver: none
  scheme: cross
  energy: internal
  nu1: 0.2
  nu2: 1.5
```

[Искусственная вязкость](src/viscosity/viscosity.cpp) включается при сближении границ ячейки.
Коэффициент `nu1` задаёт линейный член, `nu2` — квадратичный. Нулевое значение отключает соответствующий член. Чтобы отключить вязкость полностью, задайте оба коэффициента равными нулю. В примере указаны значения по умолчанию.

| `method.energy` | Обновление энергии по [§13](https://polinakozhurina.github.io/cfd-course/sem1/s1-13.html) |
|---|---|
| `internal` (по умолчанию) | Работа давления по (13.7). |
| `total` | Баланс полной энергии через потоки P·u по (13.10–11). |
| `weighted` | Согласованные веса 1/2 по (13.18). На каждом шаге выполняются четыре простые итерации. |

На границе `open` внешнее давление постоянно и равно начальному давлению газа с этой стороны. Стенка `wall` неподвижна, для `fixed` используется скорость поршня из `state.u`. Для `periodic` обе границы должны быть периодическими.

Шаг по времени равен `CFL × min(Δx / c)`. При пересечении узлов или недопустимой энергии расчёт повторяется с половинным шагом.
В вариантах `internal` и `total` скорость в CSV относится к полуцелому слою, а координаты, плотность и давление — к целому. В варианте `weighted` все величины относятся к целому слою.

## Одномерная схема Мак-Кормака

При `method.scheme: maccormack` один [решатель](src/solvers/maccormack.cpp) выполняет обе стадии по [§23](https://polinakozhurina.github.io/cfd-course/sem1/s1-27.html).

| Задача | `method.solver` | Пример |
|---|---|---|
| Газ, уравнения Эйлера | `none` | [Сод](examples/maccormack.yaml) |
| Перенос со скоростью `method.speed` | `linear` | [Синусоида](examples/maccormack_linear.yaml) |
| Уравнение Хопфа | `hopf` | [Гладкая волна](examples/maccormack_hopf.yaml) |

По умолчанию предиктор использует разности вперёд, корректор — назад. При `method.alternate: true` направления меняются после каждого шага. Для газа `method.kappa` задаёт коэффициент вязкости по давлению (по умолчанию 1, для отключения 0). При отрицательном давлении на прогнозе решатель выдаёт предупреждение и продолжает коррекцию. Недопустимое состояние после коррекции и вязкости останавливает расчёт.
