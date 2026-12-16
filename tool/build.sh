#!/bin/sh
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
g++ -O2 -std=c++17 -pthread -o "$DIR/geneweaver" "$DIR/src/main.cpp"
