#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
cmake -S "$root" -B "$root/build/release" -G Ninja -DCMAKE_BUILD_TYPE=Release "$@"
cmake --build "$root/build/release"
echo "Built: $root/build/release/InterferometerFilterQt"
