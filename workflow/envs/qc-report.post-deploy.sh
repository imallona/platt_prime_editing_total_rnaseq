#!/bin/sh
set -eu
source_dir="$CONDA_PREFIX/lib/R/library/fontLiberation/fonts/liberation-fonts"
mkdir -p "$CONDA_PREFIX/fonts"
ln -sf "$source_dir"/LiberationSans-*.ttf "$CONDA_PREFIX/fonts/"
if command -v fc-cache > /dev/null; then
    fc-cache -f "$CONDA_PREFIX/fonts" > /dev/null
fi
