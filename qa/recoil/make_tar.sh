#!/bin/bash
# make_tar.sh <sample>: tarballs/images_<sample>.tar of images/<sample>/ (files at the top level, as v3)
set -euo pipefail
V=/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03
cd "$V/images/$1"
ls -f | grep '\.root$' | sort -V > "$V/tarballs/.images_$1.list"
tar -cf "$V/tarballs/.images_$1.tar.part" -T "$V/tarballs/.images_$1.list"
n=$(tar -tf "$V/tarballs/.images_$1.tar.part" | wc -l)
[[ $n -eq $(wc -l < "$V/tarballs/.images_$1.list") ]] || { echo "ERROR: tar has $n files"; exit 1; }
mv "$V/tarballs/.images_$1.tar.part" "$V/tarballs/images_$1.tar"; rm "$V/tarballs/.images_$1.list"
echo "images_$1.tar: $n files"
