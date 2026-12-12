#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
g++ -std=c++17 -O3 -DNDEBUG -pthread -fPIC -shared -Wall -Wextra call.cpp -o caller.so
