# Зачёт по разностным методам · 22 декабря 2026

[Требования][z] · [Модельные задачи][tests] · [Домашние задания][hw] · [Автопроверка][markers]

Галочка означает, что реализация есть в рабочей копии. **Частично** — указано, что осталось. Готовность к защите каждый отмечает на сайте самостоятельно.

В исходниках и тестах есть все 29 обязательных маркеров. Проверки чисел, отчётов и рисунков выполняются отдельно.

## Контрольные расчёты

Порядок вычислен по двум последним сеткам как log₂ отношения ошибок L₁. Указаны результаты локального запуска Release. Для газовых разрывов точный профиль усреднён по серединам 10 подынтервалов на ячейку при N = 100 и 5 при N = 200.

| Задача | Сетки | Полученный порядок |
|---|---|---|
| Гладкая волна | 80 → 160 | Годунов 0,927 · ГКР 1,838 · ENO-3 2,999 · WENO-5 5,016 · Мак-Кормак 2,000 |
| Перенос синуса | 160 → 320 | Уголок 0,978 · Лакс — Фридрихс 0,935 · Лакс — Вендрофф 2,000 · Бим — Уорминг 2,000 · Мак-Кормак 2,000 |
| Хопф | 160 → 320 | Мак-Кормак 1,974 |

| Ошибка L₁ | Торо 1 | Торо 2 | Торо 3 | Торо 4 | Торо 5 |
|---|---|---|---|---|---|
| ENO-3, N = 100 | 0,00564 | 0,01228 | 0,10494 | 0,33271 | 0,04196 |
| WENO-5, N = 100 | 0,00480 | 0,01032 | 0,09075 | 0,26285 | 0,03681 |
| Мак-Кормак, N = 200 | 0,00543 | 0,00826 | 0,14451 | 0,39838 | 0,09223 |

На Соде при N = 200 ошибка Мак-Кормака равна 0,00476 при κ = 1 и 0,02059 при κ = 0. Для Семёнова при N = 100 ошибки ступеньки и sin² составляют 0,04926 и 0,00597 со стартом minmod, 0,03643 и 0,00378 при одновременном наклоне. Прирост TV по всей истории отдельно не проверен.

## Обязательная часть

### 1. Репозиторий и запуск · [Сдача][howto] · [Структура][tree]

- [x] 1.1 В [README](README.md) указаны участники по истории Git, вклад и команды сборки, расчётов и отрисовки.
- [x] 1.2 [CMake](CMakeLists.txt) и C++17. Поддерживаются Debug и Release, проверка Release с `-Wall -Wextra`.
- [x] 1.3 [YAML][ini] задаёт начальные состояния, метод, сетку, CFL, время, γ и границы без перекомпиляции. `INPUT_PARSE`
- [ ] 1.4 Одной командой выполнить обязательные серии, записать таблицу и построить графики.
- [ ] 1.5 Создать [results/table.csv][csv] с одной строкой на расчёт. Поля — `scheme,flux,test,N,CFL,t_end,L1,Linf,cpu_s,steps,TV_growth`.
- [x] 1.6 [CTest](tests/check_solver.py) проверяет точный решатель на Торо 1–5 и сохранение массы, импульса, энергии на периодической сетке. `TEST_CONSERVATION`
- [ ] 1.7 Сборка и запуск на кластере через очередь, описание модулей и команд в README.
- [ ] 1.8 Единая обработка таблицы и рисунков после успешного расчёта, зависимость `afterok`.

### 2. Линейный перенос · [§5][5] · [§9][9] · [§10][10]

- [x] 2.1 [Реализованы](src/schemes/linear_schemes.cpp) уголок, Лакс — Фридрихс, Лакс — Вендрофф и Бим — Уорминг. `LIN_UPWIND` `LIN_LF` `LIN_LW` `LIN_BW`
- [x] 2.2 TVD с выбором minmod, Van Leer, Superbee или MC через [конфиг](examples/linear.yaml). `TVD_LIMITER`
- [ ] 2.3 Для готовых серий `lin_sine` при t = 1 и N = 20…320 внести подтверждённые порядки и ошибки в результаты.
- [ ] 2.4 Вывести измеренный за пять периодов максимум прироста TV на профиле «ступенька + sin²» в сводную таблицу.
- [ ] 2.5 Профили при N = 100 и 400 строятся. Добавить логарифмические графики ошибки от N с наклонами и опубликовать рисунки.

### 3. Схема «крест» · [§12][12] · [§13][13] · [§14][14]

- [x] 3.1 Реализованы массовые координаты, скорость в узлах, остальные величины в ячейках и шаг по §14. `CROSS_STEP`
- [x] 3.2 При сжатии включать линейную, квадратичную или смешанную вязкость. [§13.5][13] `ART_VISC`
- [x] 3.3 Реализованы две формы уравнения энергии и консервативную схему с весами. Баланс полной энергии проверен на стенках. [§13.7–8][13] `CROSS_ENERGY`
- [ ] 3.4 **Частично.** Расчёты проверены, осталось оформить сравнение и таблицу. Сод и Торо 3 при N = 200 с тремя вязкостями и без них. Вернуться к эйлеровым координатам и сравнить с точным решением.

### 4. Задача Римана · [§16][16]

- [x] 4.1 [Точное решение](src/riemann_solver/riemann_solver.cpp) — начальное давление, Ньютон, вакуум и отбор по S. [§15][15] `RIEMANN_EXACT`
- [x] 4.2 [Роу](src/riemann_solver/roe.cpp) — осреднение, три волны, энтропийная поправка. [§17][17] `RIEMANN_ROE` `ENTROPY_FIX`
- [x] 4.3 [Ошер](src/riemann_solver/osher.cpp) — путь по трём волнам. [§18][18] `RIEMANN_OSHER`
- [x] 4.4 [HLL](src/riemann_solver/hll.cpp) — оценки скоростей крайних волн. [§19][19] `RIEMANN_HLL`
- [x] 4.5 [HLLC](src/riemann_solver/hll.cpp) — скорость контакта и звёздные состояния. [§20][20] `RIEMANN_HLLC`
- [x] 4.6 [RiemannSolver](include/riemann_solver/riemann_solver.hpp) выбирает метод из YAML и вычисляет поток через `compute_flux()`. `RIEMANN_FACTORY`
- [ ] 4.7 Для пяти потоков на Соде и Торо 1–5 при N = 100 оформить ошибки и время. Разобрать отказ Роу на Торо 2.

### 5. Уравнения Эйлера

- [x] 5.1 [Годунов](src/solvers/godunov.cpp) — потоки первого порядка на гранях. [§15][15] `GODUNOV_STEP`
- [x] 5.2 [Годунов — Колган](src/solvers/kolgan.cpp) — линейная реконструкция с minmod. [§15а][15a] `KOLGAN_RECON`
- [x] 5.3 [ГКР](src/solvers/gkr.cpp) — предиктор без локального решения Римана. Порядок проверить в 6.1. [§15а][15a] `GKR_PREDICTOR`
- [x] 5.4 Предельная реконструкция Семёнова и одновременный наклон. [§15б.5 и .10][15b] `SEMENOV_LIMIT`
- [x] 5.5 ENO-3 — выбирать шаблон по разделённым разностям. [§21.10][21] `ENO3_RECON`
- [x] 5.6 WENO-5 — вычислять показатели гладкости и нелинейные веса. [§22.3–4][22] `WENO5_WEIGHTS`
- [x] 5.7 SSP RK3 — заново выполнять реконструкцию на каждой из трёх стадий. [§21, формула 21.10][21] `RK3_SSP`
- [x] 5.8 Реконструировать ENO и WENO в характеристических переменных. [§21.12][21] `CHAR_VARS`
- [x] 5.9 Мак-Кормак — предиктор, корректор и вязкость с датчиком давления. [§23, формулы 23.11 и 23.17–18][23] `MACCORMACK_STEP` `MACCORMACK_VISC`
- [x] 5.10 Шаг по CFL и укороченный последний шаг до заданного времени. [§15][15] `CFL_DT`
- [x] 5.11 [Призрачные ячейки](src/solvers/eulerian.cpp), свободный выход, стенка и периодичность для текущих схем. [§15а][15a] `BOUNDARY`

### 6. Расчёты и сравнение · [Параметры][tests] · [Что построить][compare]

В таблице использовать `godunov, gk, gkr, semenov, eno3, weno5, maccormack`. В YAML проекта `gk` называется `kolgan`. Без решателя Римана ставить `flux=none`. Для L1 и Linf сравнивать средние по ячейке с точными, квадратура минимум по пяти точкам. Нумерацию Торо брать из [§22.9][22].

- [ ] 6.1 `smooth` — перенести гладкую волну плотности до t = 1 на N = 20, 40, 80, 160. Проверить порядки Годунова 1, ГКР 2, ENO 3, WENO 5, Мак-Кормака 2. Для WENO учесть специальный шаг из [§22.8][22].
- [ ] 6.2 Сод при t = 0.2 и N = 200. Сравнение семи схем строится. Измерить ширину ударной волны и контактного разрыва, опубликовать результаты.
- [ ] 6.3 Торо 1–5 при N = 100 и 200. Сравнить ρ, u и p с точными профилями для всех семи схем. [§22.9][22] · [§23.17][23]
- [ ] 6.4 Сод при N = 50, 100, 200, 400, 800. Построить ошибку от N и вычислить средний порядок. [§2][2]
- [ ] 6.5 Измерить `cpu_s` без ввода-вывода в Release на одном потоке. Записать параметры машины в `results/compare/machine.txt`.
- [ ] 6.6 Построить L1 от времени в логарифмических осях. Сохранить `results/compare/work_precision_smooth.png` и `work_precision_sod.png`.
- [ ] 6.7 В `results/compare/conclusions.md` сравнить точность при одинаковой сетке и одинаковом времени, объяснить различия.

### 7. Четыре групповых ДЗ · [Условия и допуски][hw]

Для каждого ДЗ добавить строки в `results/table.csv`, рисунки в `results/hw/<имя>/`, PDF в `hw/`. Один участник загружает отчёт в профиль группы.

- [ ] 7.1 ENO-3 — гладкая волна и пять задач Торо. `hw/eno3.pdf` · [§21][21] · [ДЗ 1][eno]
- [ ] 7.2 WENO-5 — повторить серию и сравнить с ENO-3. `hw/weno5.pdf` · [§22][22] · [ДЗ 2][weno]
- [ ] 7.3 Семёнов — реконструкция синуса, перенос ступеньки и sin², газовая динамика. `hw/semenov.pdf` · [§15б][15b] · [ДЗ 3][semenov]
- [ ] 7.4 Мак-Кормак — перенос, Хопф, Сод с вязкостью и без неё, Торо. `hw/maccormack.pdf` · [§23][23] · [ДЗ 4][maccormack]

### 8. Конспекты и защита · [Правила][rules]

- [ ] 8.1 Каждому добавить `docs/konspekt/Фамилия.pdf` с конспектом [§1][1]–[§6][6] и [§7][7]–[§24][24].
- [x] 8.2 В истории три автора. Вклад по модулям указан в README.
- [ ] 8.3 После публикации запустить автопроверку. Каждому подготовиться объяснять любой обязательный пункт, изменить код и повторить расчёт на защите.

## Дополнительно · [По выбору группы][optional]

### 9. [Входной файл][ini]

- [ ] 9.1 **Частично.** Добавить выбор реконструкции, интегратора, моментов и формата вывода, произвольные кусочно-постоянные данные. `INPUT_OPTIONS`
- [ ] 9.2 **Частично.** Есть проверки параметров. Отклонять неизвестные ключи, сообщать ключ и строку для всех ошибок. `INPUT_VALIDATE`
- [ ] 9.3 Сохранять конфиг, хеш коммита, дату, компилятор и флаги запуска. `RUN_META`
- [ ] 9.4 Задавать серии по N, CFL, схемам и потокам одним файлом. `RUN_SERIES`

### 10. [Контрольные точки][B]

- [ ] 10.1 Периодически записывать двоичную копию состояния. `CHECKPOINT_WRITE`
- [ ] 10.2 Восстанавливать расчёт и получить `max_diff = 0` в `results/restart/check.txt`. `CHECKPOINT_READ`
- [ ] 10.3 Хранить последние K копий с записью через временный файл. `CHECKPOINT_ROTATE`

### 11. [Кластер][Q]

- [ ] 11.1 Запускать серии массивом задач с отдельной строкой таблицы для каждой.
- [ ] 11.2 Сохранять журналы этапов, шагов, предупреждений и ошибок.

### 12. [Обработка результатов][P]

- [ ] 12.1 Строить все графики отдельной командой из сохранённых данных.
- [ ] 12.2 Экспортировать VTK или HDF5 и приложить `results/paraview.png`. `OUTPUT_VTK`
- [ ] 12.3 Сделать GIF для Сода и Торо 4 в `results/`.
- [ ] 12.4 Автоматически собирать PDF или HTML с таблицей и графиками.

### 13. [Анализ программы][A]

- [ ] 13.1 Измерить доли времени реконструкции, потока и шага через perf или gprof. Сохранить в `results/profile/`.
- [ ] 13.2 Сравнить стоимость шага на ячейку в наносекундах.
- [ ] 13.3 Проверить память и неопределённое поведение санитайзерами или Valgrind.
- [ ] 13.4 Настроить сборку и CTest в GitHub Actions при каждом коммите.
- [ ] 13.5 Документировать интерфейсы методов через Doxygen или аналог.

### 14. [Параллельные расчёты][M]

- [ ] 14.1 Распараллелить грани и ячейки через OpenMP, сохранить последовательную сборку. `OMP_LOOP`
- [ ] 14.2 MPI — разбиение области, неблокирующий обмен призраками и общий шаг. `HALO_EXCHANGE` `GLOBAL_DT`
- [ ] 14.3 Подтвердить `max_diff ≤ 1e-12` в `results/parallel/verification.txt`.
- [ ] 14.4 Построить графики сильной и слабой масштабируемости в `results/parallel/`.

### 15. [Дополнительные методы и задачи][W]

- [ ] 15.1 Сравнить FCT и TVD на ступеньке. [§24][24] · [§10][10] `FCT`
- [ ] 15.2 Шу — Ошер при N = 200 для ENO-3, WENO-5 и ГКР, эталон N = 3200. [§21][21] · [§22][22]
- [ ] 15.3 Взрывные волны Вудворда — Колеллы со стенками. Сравнить плотности при t = 0.038.
- [ ] 15.4 Ограничитель Чжана — Шу для ENO/WENO на Торо 2 без уменьшения шага. [§22][22] `POSITIVITY`
- [ ] 15.5 Роу без поправки на Торо 1 и 2. Показать скачок разрежения и отрицательное давление. [§17][17]
- [ ] 15.6 Двумерная схема с расщеплением Странга и своим CFL. Проверить на одномерном решении. `CFL_2D` `STRANG`
- [ ] 15.7 Каверна Мак-Кормака при Re = 100, 400, 1000. Сопоставить осевые профили с таблицами Ghia. [§23.18][23]

[1]: https://polinakozhurina.github.io/cfd-course/sem1/s1-01.html
[10]: https://polinakozhurina.github.io/cfd-course/sem1/s1-10.html
[12]: https://polinakozhurina.github.io/cfd-course/sem1/s1-12.html
[13]: https://polinakozhurina.github.io/cfd-course/sem1/s1-13.html
[14]: https://polinakozhurina.github.io/cfd-course/sem1/s1-14.html
[15]: https://polinakozhurina.github.io/cfd-course/sem1/s1-15.html
[15a]: https://polinakozhurina.github.io/cfd-course/sem1/s1-15a.html
[15b]: https://polinakozhurina.github.io/cfd-course/sem1/s1-15b.html
[16]: https://polinakozhurina.github.io/cfd-course/sem1/s1-18.html
[17]: https://polinakozhurina.github.io/cfd-course/sem1/s1-19.html
[18]: https://polinakozhurina.github.io/cfd-course/sem1/s1-20.html
[19]: https://polinakozhurina.github.io/cfd-course/sem1/s1-21.html
[2]: https://polinakozhurina.github.io/cfd-course/sem1/s1-02.html
[20]: https://polinakozhurina.github.io/cfd-course/sem1/s1-22.html
[21]: https://polinakozhurina.github.io/cfd-course/sem1/s1-25.html
[22]: https://polinakozhurina.github.io/cfd-course/sem1/s1-26.html
[23]: https://polinakozhurina.github.io/cfd-course/sem1/s1-27.html
[24]: https://polinakozhurina.github.io/cfd-course/sem1/s1-28.html
[5]: https://polinakozhurina.github.io/cfd-course/sem1/s1-05.html
[6]: https://polinakozhurina.github.io/cfd-course/sem1/s1-06.html
[7]: https://polinakozhurina.github.io/cfd-course/sem1/s1-07.html
[9]: https://polinakozhurina.github.io/cfd-course/sem1/s1-09.html
[A]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#blk-A
[B]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#blk-B
[M]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#blk-M
[P]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#blk-P
[Q]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#blk-Q
[W]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#blk-W
[compare]: https://polinakozhurina.github.io/cfd-course/sem1/zachet-hw.html#compare
[csv]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#csv
[eno]: https://polinakozhurina.github.io/cfd-course/sem1/zachet-hw.html#eno
[howto]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#howto
[hw]: https://polinakozhurina.github.io/cfd-course/sem1/zachet-hw.html
[ini]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#ini
[maccormack]: https://polinakozhurina.github.io/cfd-course/sem1/zachet-hw.html#maccormack
[markers]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#markers
[optional]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#optional
[rules]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#rules
[semenov]: https://polinakozhurina.github.io/cfd-course/sem1/zachet-hw.html#semenov
[tests]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#tests
[tree]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html#tree
[weno]: https://polinakozhurina.github.io/cfd-course/sem1/zachet-hw.html#weno
[z]: https://polinakozhurina.github.io/cfd-course/sem1/zachet.html
