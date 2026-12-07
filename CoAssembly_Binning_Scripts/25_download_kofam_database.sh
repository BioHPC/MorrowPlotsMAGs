#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config/_study.sh"
DB="${1:?Usage: bash 25_download_kofam_database.sh NEW_DATABASE_DIRECTORY}"
URL="https://www.genome.jp/ftp/db/kofam"
mkdir -p "$DB"
for name in ko_list.gz profiles.tar.gz; do
    wget -c -O "$DB/$name.part" "$URL/$name"
    gzip -t "$DB/$name.part"
done
gzip -dc "$DB/ko_list.gz.part" > "$DB/ko_list"
tar -xzf "$DB/profiles.tar.gz.part" -C "$DB"
# KOfam is a rolling database: retain its downloaded version for reproducibility.
sha256sum "$DB/ko_list.gz.part" "$DB/profiles.tar.gz.part" > "$DB/download_sha256.txt"
