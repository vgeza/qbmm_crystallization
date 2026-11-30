#!/bin/sh
cd ${0%/*} || exit 1

cases=${*:-growth1 growth2 growth3 growth4 nucleation1 nucleation2 nucleation3 nucleation4 dissolution1 dissolution2 dissolution3 dissolution4 validation1 validation2 validation3 validation4}

for c in $cases; do
    dir="0D-$c"
    if [ -d "$dir" ]; then
        echo "$dir" exists, skipping
        continue
    fi
    if [ ! -f "0D-case/$c.yaml" ]; then
        echo "$c.yaml" missing, skipping
        continue
    fi
    echo "=== $c $dir"
    (
        cp -r 0D-case "$dir" && cd "$dir" || exit 1
        ./Allclean && ./Allrun "$c.yaml"
    )
done
