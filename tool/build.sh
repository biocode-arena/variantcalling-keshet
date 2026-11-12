#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
g++ -O3 -std=c++17 -Wall -Wextra -pedantic "$script_dir/keshet.cpp" -o "$script_dir/keshet"
