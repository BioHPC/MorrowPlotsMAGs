#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"
DB="${1:-$REVISION/databases/eggnog_mapper_2.1.13}"
URL="https://downloads.eggnogdb.org/emapper/emapperdb-5.0.2"
mkdir -p "$DB"
for name in eggnog.db eggnog_proteins.dmnd; do
    [[ -s "$DB/$name" ]] && continue
    wget -c -O "$DB/$name.gz.part" "$URL/$name.gz"
    gzip -t "$DB/$name.gz.part"
    gzip -dc "$DB/$name.gz.part" > "$DB/$name.tmp"
    mv "$DB/$name.tmp" "$DB/$name"
done
if [[ ! -s "$DB/eggnog.taxa.db" ]]; then
    wget -c -O "$DB/eggnog.taxa.tar.gz.part" "$URL/eggnog.taxa.tar.gz"
    tar -xzf "$DB/eggnog.taxa.tar.gz.part" -C "$DB"
fi
