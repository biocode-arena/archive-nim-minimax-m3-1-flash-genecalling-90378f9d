#!/bin/sh
DIR=$(cd "$(dirname "$0")" && pwd)
if [ ! -x "$DIR/geneweaver" ]; then
    "$DIR/build.sh" >&2
fi
exec "$DIR/geneweaver" "$1" "$2" "${3:-1}"
