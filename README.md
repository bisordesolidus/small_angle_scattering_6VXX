# 6VXX · Практикум по малоугловому рассеянию

Проверка от 12 декабря 2026 г. · 227 файлов без README · [Ноутбук обработки](proc.ipynb) · [Реконструкции](step8_volumes)

**Две требуемые карты DENSS тримера с усреднением C3 пока не получены.** В параметрах первый шаг симметрии равен 3000. Расчёты закончились на шагах 1185 и 783. Для сравнения формы эти карты можно использовать как дополнительные реконструкции без усреднения C3.

`m` — мономер, `o` — тример. Цифра 4 или 7 обозначает число каналов. P1 — без ограничения симметрии, P3 — задана циклическая симметрия C3. Все пути отсчитываются от папки `6VXX`.

## Пункты 1–7 · От координат к профилям

| Пункт | Файлы и папки | Содержание |
|---|---|---|
| 1. Структуры | [monomer.pdb](monomer.pdb) · [oligomer.pdb](oligomer.pdb) | Цепь A и сборка.
| 2. CRYSOL | [Мономер](l-variable_monomer) · [Тример](l-variable_oligomer) | В `l10`–`l50` лежат кривые `.int` по 256 точек. Для дальнейших расчётов использованы `l40`. Наложения сохранены в ноутбуке. |
| 3. Шум | [m_full.dat](noise/m_full.dat) · [o_full.dat](noise/o_full.dat) · [Графики](noise) | По 255 точек при q > 0. Столбцы q, Iнабл, σ. Данные воспроизводятся с `default_rng(42)`. |
| 4. Гинье | [4step](4step) | В `*_ginie.png` показаны подгонка и остатки, в `*_rg_I(0).png` — диапазон и параметры RAW. |
| 5. Выбор Dmax | [6 расчётов GNOM](4step/gnom_runs) · [Таблица](gnom_step5_results/gnom_step5.csv) · [Графики](gnom_step5_results) · [Другой вариант графиков](5step%2C%20dmax%20est) | Выбраны 153,28 Å и 152,85 Å для мономера и тримера соответственно. |
| 6. Котельников | [Мономер, 4 и 7](6step_kotelnikov/kotelnikov4%2C7monomer.png) · [Тример, 4 и 7](6step_kotelnikov/kotelnikov4%2C7oligomer.png) | Другие пары каналов в [6step_kotelnikov](6step_kotelnikov) и [step6](step6) оставлены для сравнения. |
| 7. Отсечки | [SNR мономера](step7_results/m_snr.png) · [SNR тримера](step7_results/o_snr.png) · [Файлы GNOM](step7_results) | В каждой форме осталось 57 точек для K = 4 и 100 для K = 7. |

### Какие файлы подавать на вход

| Профиль | Последнее q, Å⁻¹ | GNOM для ATSAS | Копия для DENSS |
|---|---:|---|---|
| m4 | 0,081588 | [m4.out](step7_results/m4.out) | [m4_denss.out](step7_results/m4_denss.out) |
| m7 | 0,143137 | [m7.out](step7_results/m7.out) | [m7_denss.out](step7_results/m7_denss.out) |
| o4 | 0,081812 | [o4.out](step7_results/o4.out) | [o4_denss.out](step7_results/o4_denss.out) |
| o7 | 0,143529 | [o7.out](step7_results/o7.out) | [o7_correced_for_denss.out](step7_results/o7_correced_for_denss.out) |

Все четыре числовых профиля [m4.dat](step7_results/m4.dat), [m7.dat](step7_results/m7.dat), [o4.dat](step7_results/o4.dat) и [o7.dat](step7_results/o7.dat) соответствуют отсечкам полных данных. Варианты `*denss.out` содержат расчётную строку I(0). У обычных и адаптированных файлов GNOM совпадают все пять столбцов в измеренных точках. Разные запуски GNOM дают небольшие различия в оценках погрешностей.

## Пункты 8–9 · Модели и подгонки

В таблице 13 сохранённых моделей с учётом повторов. В столбце χ² приведены значения из журналов и сводок RAW. Для DAMMIN m7 значение округлено по заголовку `.fir`. Метка P3 в названии папки сама по себе не подтверждает усреднение.

| Вариант | Метод | Файл для совмещения | Для графика | χ² | Состояние |
|---|---|---|---|---:|---|
| m4 P1 | DENSS | [monomer_q4_p1_denss_01.mrc](step8_volumes/monomer/q4_denss/monomer_q4_p1_denss_01.mrc) | [map.fit](step8_volumes/monomer/q4_denss/monomer_q4_p1_denss_01_map.fit) | [0,5646](step8_volumes/monomer/q4_denss/monomer_q4_p1_denss_01.log) | Готово |
| m7 P1 | DAMMIN | [m7-1.pdb](step8_volumes/monomer/q7_P1/dammin/m7-1.pdb) | [m7.fir](step8_volumes/monomer/q7_P1/dammin/m7.fir) | [0,565](step8_volumes/monomer/q7_P1/dammin/m7.fir) | Готово |
| m7 P1 | GASBORI | [monomer_q7_P1_gas.pdb](step8_volumes/monomer/q7_P1/gasberi/monomer_q7_P1_gas.pdb) | [monomer_q7_P1_gas.fir](step8_volumes/monomer/q7_P1/gasberi/monomer_q7_P1_gas.fir) | [0,5750](step8_volumes/monomer/q7_P1/gasberi/monomer_q7_P1_gas.log) | Готово |
| m7 P1 | DENSS | [monomer_q7_P1_denss_01.mrc](step8_volumes/monomer/q7_P1/denss/monomer_q7_P1_denss_01.mrc) | [map.fit](step8_volumes/monomer/q7_P1/denss/monomer_q7_P1_denss_01_map.fit) | [0,5791](step8_volumes/monomer/q7_P1/denss/monomer_q7_P1_denss_01.log) | Готово |
| o7 P1 | DAMMIN | [o7-1.pdb](step8_volumes/oligomer/q7_P1/dammin/o7-1.pdb) | [o7.fir](step8_volumes/oligomer/q7_P1/dammin/o7.fir) | [0,8687](step8_volumes/oligomer/q7_P1/dammin/o7.log) | Готово |
| o7 P1 | GASBORI | [o7_P1_gas.pdb](step8_volumes/oligomer/q7_P1/gasberi/o7_P1_gas.pdb) | Нет .fir | [журнал](step8_volumes/oligomer/q7_P1/gasberi/o7_P1_gas.log) | Прерван на шаге 58 |
| o7 P1 | DENSS | [o7_P1denss_01.mrc](step8_volumes/oligomer/q7_P1/denss/o7_P1denss_01.mrc) | [map.fit](step8_volumes/oligomer/q7_P1/denss/o7_P1denss_01_map.fit) | [0,8877](step8_volumes/oligomer/q7_P1/denss/o7_P1denss_01.log) | Готово |
| o4 (исходный) | DENSS | [oligomer_q4_p3_denss_01.mrc](step8_volumes/oligomer/q4_denss/oligomer_q4_p3_denss_01.mrc) | [map.fit](step8_volumes/oligomer/q4_denss/oligomer_q4_p3_denss_01_map.fit) | [0,8681](step8_volumes/oligomer/q4_denss/oligomer_q4_p3_denss_01.log) | Без усреднения C3 |
| o4 step800 | DENSS | [o4_denss_step800_01.mrc](step8_volumes/oligomer/q4_denss_800step/o4_denss_step800_01.mrc) | [map.fit](step8_volumes/oligomer/q4_denss_800step/o4_denss_step800_01_map.fit) | [0,79466](step8_volumes/oligomer/q4_denss_800step/o4_denss_step800_denss_results.csv) | [Шаг 1185, без C3](step8_volumes/oligomer/q4_denss_800step/o4_denss_step800_01.log) |
| o7 P3 | DAMMIN | [o7-1.pdb](step8_volumes/oligomer/q7_P3/dammin/o7-1.pdb) | Нет .fir | [1,026](step8_volumes/oligomer/q7_P3/dammin/o7.dat) | Проверить сборку |
| o7 P3 | GASBORI | [oligomer_q7_P3_gas.pdb](step8_volumes/oligomer/q7_P3/gasberi/oligomer_q7_P3_gas.pdb) | [oligomer_q7_P3_gas.fir](step8_volumes/oligomer/q7_P3/gasberi/oligomer_q7_P3_gas.fir) | [0,8917](step8_volumes/oligomer/q7_P3/gasberi/oligomer_q7_P3_gas.log) | Готово |
| o7 (исходный) | DENSS | [oligomer_q7_P3_denss_01.mrc](step8_volumes/oligomer/q7_P3/denss/oligomer_q7_P3_denss_01.mrc) | [map.fit](step8_volumes/oligomer/q7_P3/denss/oligomer_q7_P3_denss_01_map.fit) | [0,8921](step8_volumes/oligomer/q7_P3/denss/oligomer_q7_P3_denss_01.log) | Без усреднения C3 |
| o7 step800 | DENSS | [o7_denss_step800_01.mrc](step8_volumes/oligomer/q7_P3/denss_800step/o7_denss_step800_01.mrc) | [map.fit](step8_volumes/oligomer/q7_P3/denss_800step/o7_denss_step800_01_map.fit) | [0,89863](step8_volumes/oligomer/q7_P3/denss_800step/o7_denss_step800_denss_results.csv) | [Шаг 783, без C3](step8_volumes/oligomer/q7_P3/denss_800step/o7_denss_step800_01.log) |

### Графики пункта 9 в Jupyter

В [proc.ipynb](proc.ipynb) нходится ячейка с функцией `denss_status`. Она работает отдельно от предыдущих пунктов. По умолчанию выводятся 12 рисунков — семь DENSS, два DAMMIN, два завершённых GASBORI и один предварительный GASBORI. Для каждого расчёта слева показаны наблюдения с погрешностями и модель, справа — нормированные остатки.

- `only_800 = True` выводит лишь две серии `step800`. Статус C3 читается из журнала.
- `show_gas_step58 = False` исключает прерванный расчёт.
- `save_dir = None` оставляет результаты в ноутбуке. Для экспорта укажи `save_dir = Path("step9_new")`.
- [step9_plots](step9_plots) содержит десять рисунков предыдущей версии. Файлы с меткой P3 для DENSS в этой папке не подтверждают фактическое усреднение. Актуальные графики встроены в ноутбук.


### Как читать результаты

- **DAMMIN** — частица в `*-1.pdb`, растворитель в `*-0.pdb`. [o7.dat в папке DAMMIN](step8_volumes/oligomer/q7_P3/dammin/o7.dat) — журнал o7 P3. Одноимённый [o7.dat в step7_results](step7_results/o7.dat) — профиль. Отдельный журнал DAMMIN m7 в текущем архиве отсутствует.
- **GASBORI** — папки называются `gasberi` (смешнее звучит).
- **DENSS** — итоговая карта `*_01.mrc`, маска `*_01_support.mrc`, промежуточная карта `*_01_current.mrc`. В каждой папке лежат PDF с графиками RAW и CSV с параметрами. [Старый журнал ошибки 55/56](step7_results/o7_P3_01.log) относится к предыдущей попытке.
- **Графики пункта 9** — в `.fir` и `*_01_map.fit` четыре столбца q, Iнабл, σ, Iмод. Остатки равны (Iнабл − Iмод)/σ. Во всех 11 таблицах проверены сетка q, наблюдения и σ с учётом масштаба DENSS. Трёхколоночные `.fit` ATSAS не содержат σ.

<details>
<summary>Проверка карт DENSS и объёмов масок</summary>

| Вариант | Шаг | Rg, Å | Объём маски, Å³ |
|---|---:|---:|---:|
| m4 P1 | 1205 | 43,39 | 584 057 |
| m7 P1 | 1876 | 43,97 | 385 908 |
| o7 P1 | 911 | 48,72 | 1 010 110 |
| o4 исходный, без C3 | 847 | 49,18 | 1 022 971 |
| o4 step800, без C3 | 1185 | 49,13 | 954 258 |
| o7 исходный, без C3 | 1206 | 48,61 | 895 467 |
| o7 step800, без C3 | 783 | 49,68 | 1 076 618 |

Проверен 21 файл MRC, сетка 64³, значения конечные. Семь итоговых карт различны. Интеграл плотности каждой карты равен заданным 10 000 с точностью округления. Объёмы из числа ненулевых вокселей маски согласуются с журналами в пределах 1 Å³. Объём маски зависит от порога и служит характеристикой реконструкции.

### Замечание от автора
Данный ридми и часть кода (не весь) мне благосклонно помогал писать гпт. Все остальные манипуляции (в т.ч и весь цикл работы с предложенным софтом) проводились чисто человеческими усилиями.

</details>

<details>
<summary>Воспроизведение расчётов и расхождения с методичкой</summary>

- В [monomer00.log](monomer00.log) и [oligomer00.log](oligomer00.log) значения Rg по наклону равны 44,99 и 48,86 Å. По формуле задания `Envelope diameter + 6 Å` получается D₀ = 168,8 и 168,1 Å. В обработке использовано `2 × Envelope radius + 6 Å`, то есть 191,60 и 191,06 Å. Поэтому −20 % в таблице относится к использованным D₀. Относительно значений из диаметра отклонения составляют −9,19 % и −9,07 %.
- Серии CRYSOL рассчитаны на общей для каждой формы сетке до 0,365 и 0,366 Å⁻¹. Для L = 10 и 20 параметр сетки Фибоначчи равен 17, для остальных — 18.
- В `proc.ipynb` сохранена ошибка `SystemExit` при разборе аргументов командной строки. В Jupyter следует пропустить вызов `main()` с `argparse`. Для повторения пункта 6 в `plot_form` заменить 1 и 17 на 4 и 7.
- Наличие файла и согласие с одномерной кривой сами по себе не подтверждают сходство с атомной структурой. В архиве не найдены отдельные файлы совмещения и снимки в трёх проекциях для пункта 9.

</details>
