# Одномерная газовая динамика

[config.yaml](config.yaml) описывает один расчёт для совершенного газа. Начальные данные задаются двумя постоянными состояниями по сторонам разрыва. В первом режиме программа находит точное решение задачи Римана и выдаёт состояние газа в заданной точке или профиль вдоль трубы.

## Сборка и запуск

Нужны CMake от 3.14 и компилятор C++17. Если в системе нет yaml-cpp 0.8, CMake загрузит её при первой настройке.

```bash
cmake -S . -B build
cmake --build build --target solver -j
./build/solver config.yaml
```

Без аргументов программа читает `config.yaml` из текущей рабочей папки. Относительные пути вывода также считаются от неё. Таблица поступает в стандартный вывод или файл, сообщения — в отдельный поток `std::clog`.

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

Разделение этих полей позволит позднее использовать `solver: exact` вместе со `scheme: godunov`. Тогда локальная задача будет решаться на каждой грани ячеек. В режиме `none` достаточно один раз вызвать `solve(left, right)`, затем вызывать `sample(solution, S)` для каждой точки наблюдения.

### Расчётная область

| Путь | Тип C++ | Назначение |
|---|---|---|
| `domain.x_min` | `double` | Левая граница интервала |
| `domain.x_max` | `double` | Правая граница интервала |
| `domain.discontinuity` | `double` | Абсолютная координата начального разрыва внутри интервала |

Слева от `discontinuity` действует `initial.left`, справа — `initial.right`. В режиме `none` интервал определяет участок наблюдения за решением на бесконечной прямой. Отражения от концов трубы в таком решении отсутствуют.

### Граничные условия

В режиме `none` секцию `boundary` можно опустить. Для будущей сеточной схемы предлагается хранить `boundary.left` и `boundary.right` отдельно. Это позволит, например, задать разные фиксированные состояния на концах трубы.

| Значение `type` | Соответствие в [boundary.hpp](include/boundary/boundary.hpp) |
|---|---|
| `open` | `BoundaryType::Open` |
| `wall` | `BoundaryType::Wall` |
| `fixed` | `BoundaryType::Fixed` |
| `periodic` | `BoundaryType::Periodic` |
| `mixed` | `BoundaryType::Mixed` |

Для `fixed` нужно вложенное поле `state` с ключами `rho, u, p`, для `mixed` — числа `alpha` и `beta`. Граничные условия пока только читаются.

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

Эти поля соответствуют аргументам [RiemannSolver::solve](include/riemann_solver/riemann_solver.hpp). При отсутствии полей используются текущие значения по умолчанию.

```yaml
method:
  solver: exact
  scheme: none
  max_iterations_pressure: 16
  epsilon_pressure: 1.0e-6
```

- `max_iterations_pressure` — `std::size_t`, предельное число итераций поиска давления на контакте.
- `epsilon_pressure` — `double`, допуск для относительного изменения давления между итерациями.

### Будущее расширение (пока не поддерживается) — схема Годунова

```yaml
method:
  solver: exact
  scheme: godunov

grid:
  cells: 500
  cfl: 0.9
```

В будущей секции `grid` поле `cells` типа `std::size_t` задаёт число расчётных ячеек, а `cfl` типа `double` — коэффициент для выбора шага по времени. При `scheme: none` оба параметра не нужны.
