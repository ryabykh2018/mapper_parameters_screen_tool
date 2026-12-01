#!/bin/bash

##############################################
# Usage message
# ./mv_ziro_contacts.sh /mnt/scratch/rnachrom/ryabykh2018/grid_pig/bwa_full_params_a_2/mappers.conf
##############################################

config_file="$1"
shift

if [[ ! -f "$config_file" ]]; then
    echo "Error: config file '$config_file' not found."
    exit 1
fi

source "$config_file"

# Задаём пути (можно изменить)
RAW_CONTACTS="$WORK_DIR/raw_contacts"
FILTERED_CONTACTS="$WORK_DIR/filtered_contacts"
RAW_ZIRO="$WORK_DIR/raw_contacts_ziro"
FILTERED_ZIRO="$WORK_DIR/filtered_contacts_ziro"

echo "DEBUG: WORK_DIR = $WORK_DIR"
echo "DEBUG: RAW_CONTACTS = $RAW_CONTACTS"
echo "DEBUG: FILTERED_CONTACTS = $FILTERED_CONTACTS"

# Создаём папки для перемещения, если их нет
mkdir -p "$RAW_ZIRO"
mkdir -p "$FILTERED_ZIRO"

# Обходим все подпапки в raw_contacts
for dir in "$RAW_CONTACTS"/*; do
    echo "DEBUG: обработка $dir"
    # Проверяем, что это действительно директория (на случай, если нет совпадений)
    [ -d "$dir" ] || continue

    # Извлекаем имя папки (без пути)
    dir_name=$(basename "$dir")
    echo "DEBUG: dir_name = $dir_name"

    # Проверяем, что имя начинается с dna_ или rna_
    if [[ "$dir_name" == dna_* ]] || [[ "$dir_name" == rna_* ]]; then
        # Формируем путь к проверяемому файлу
        target_file="$dir/raw_contacts_Unique_RNA.tab.rc"
        echo "DEBUG: target_file = $target_file"

        # Проверяем, существует ли файл
        if [ -f "$target_file" ]; then
            # Подсчитываем количество строк
            lines=$(wc -l < "$target_file")
            if [ "$lines" -eq 1 ]; then
                echo "Перемещаем $dir_name (файл содержит 1 строку)"

                # Перемещаем папку из raw_contacts
                mv "$dir" "$RAW_ZIRO/" 2>/dev/null || echo "Ошибка перемещения $dir"

                # Соответствующая папка в filtered_contacts (если существует)
                filtered_dir="$FILTERED_CONTACTS/$dir_name"
                if [ -d "$filtered_dir" ]; then
                    mv "$filtered_dir" "$FILTERED_ZIRO/" 2>/dev/null || echo "Ошибка перемещения $filtered_dir"
                else
                    echo "Предупреждение: $filtered_dir не найдена, пропускаем."
                fi
            fi
        fi
    fi
done

echo "Готово."