# AmyloDB 032. Условия образования фибрилл

Этап дополняет 12 наблюдений из condition_review.tsv этапа 031. Единица разметки — исход amyloid_fibrils для конкретного образца. В conditions.tsv хранятся условия и исход по каждому образцу, в sources.tsv — DOI, PMID, проверенные разделы, сведения о доступности приложений и ссылки. Данные вносятся в новый снимок final-032.sqlite.

## Воспроизведение

Из корня amylodb после копирования этого каталога в scripts/stage032 выполните команды в одном терминале.

```zsh
run="$PWD/data/mining_v3/run-009-010-uugT4A"
db030="$run/stage-030-integrated-huDFb6/result/final-030.sqlite"
counts031="$run/stage-031-folds-PlCXN0/counts"
stage032=$(mktemp -d "$run/stage-032-conditions-XXXXXX")
db032="$stage032/final-032.sqlite"
python scripts/stage032/integrate_conditions.py --db "$db030" --counts "$counts031" --out "$db032"
sqlite3 -readonly -header -column "$db032" 'SELECT review_status, count(*) AS n FROM fibril_conditions_032 GROUP BY review_status;'
sqlite3 -readonly -header -column "$db032" 'SELECT fold, label, count(*) AS n FROM fibril_conditions_032 GROUP BY fold,label ORDER BY fold,label;'
```

Скрипту достаточно стандартной библиотеки Python 3. Он проверяет контрольную сумму базы по summary.json этапа 031, идентификаторы очереди, источники, метки, принадлежность к блокам и целостность SQLite. Выходной файл должен быть новым. При повторном запуске укажите другой путь.

## Чтение результата

Представление fibril_conditions_032 возвращает 68 строк, по одной на наблюдение с исходом amyloid_fibrils. В пяти частях по 12 положительных примеров и соответственно 3, 2, 1, 1, 1 условно отрицательных. Поля original_conditions и review_status позволяют отличить исходный текст от проверенных параметров. Вне очереди осталось 56 строк; их условия на этом этапе не пересматривались.

| review_status | Число | Интерпретация |
|---|---:|---|
| sample_protocol_verified | 10 | Установлены условия получения образца in vitro. Отдельные параметры могут оставаться неизвестными. |
| tissue_origin_verified | 2 | Фибриллы выделены из ткани. Лабораторная инкубация для получения этих фибрилл неприменима. |
| outside_032_queue | 56 | Наблюдения за пределами очереди 031. |

Температура и концентрация относятся к получению фибрилл или соответствующему отрицательному опыту. Концентрации представлены в исходных единицах. Для 9FH3 значение приблизительное, комнатная температура передана текстом. Поле time_evidence сохраняет смысл времени — например, срок появления олигомеров и окно измерения красителя. Поле separate_procedure описывает другие процедуры статьи. Значения NULL в числовых полях никогда не означают ноль.

Для выборки условий используйте столбцы от ph до time_evidence. Включение observation_evidence, locator, идентификаторов и review_status в признаки модели может раскрыть метку или источник. Деление на части наследуется из fold_assignments.tsv этапа 031.

```sql
SELECT observation_id, sample_context, ph, ph_description, temperature_c,
       temperature_description, concentration, concentration_unit,
       concentration_qualifier, medium_or_material, time_evidence
FROM fibril_conditions_032
WHERE review_status != 'outside_032_queue'
ORDER BY observation_id;
```

## Открытые источниковедческие вопросы

В трех строках LALBA учтены методы, результаты и подписи к рисункам 2–4 из Goers et al. (DOI 10.1021/bi0262698, с. 12547–12549). Для кислой ветви поля концентрации и времени привязаны к кинетике интактного белка на рис. 3. Для нейтральных ветвей концентрация белка при инкубации не указана. Для апоформы состав среды записан по подписи к рис. 3 с оговоркой о соли в общем протоколе.

Для B2M в Ivanova et al. основная статья позволяет установить отрицательный исход и расписание измерений с красителями. Отдельная дополнительная таблица 2 осталась непроверенной. Окно измерений с красителями нельзя трактовать как дату электронной микроскопии.
