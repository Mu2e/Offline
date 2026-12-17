#!/bin/bash
# From a built Offline Muse environment, pass one Run 1A antiproton-mixed
# digi file. Build the checks separately so they never become production plugins.
set -euo pipefail
input=${1:?supply an MDC2025be_best_v2_0 antiproton digi file}
src=$(cd "$(dirname "$0")" && pwd)
out="$MUSE_BUILD_DIR/TrkPatRec/test"
mkdir -p "$out"

includes=(-I"$MUSE_WORK_DIR")
for dir in $MUSE_BACKING; do includes+=(-I"$dir"); done
IFS=: read -ra paths <<< "$MUSE_VIEW_INC"
for dir in "${paths[@]}"; do includes+=(-I"$dir"); done
IFS=: read -ra paths <<< "$MUSE_LIBRARY_PATH"
libs=(-L"$ROOTSYS/lib")
export LD_LIBRARY_PATH="$ROOTSYS/lib:$MUSE_LIBRARY_PATH:${LD_LIBRARY_PATH:-}"
for dir in "${paths[@]}"; do libs+=(-L"$dir"); done

g++ -std=c++20 "${includes[@]}" "$src/JointHelixFit_test.cc" "${libs[@]}" \
    -lcetlib_except -lCLHEP -o "$out/JointHelixFit_test"
"$out/JointHelixFit_test"

g++ -std=c++20 "${includes[@]}" -fPIC -shared "$src/JointSeedCheck_module.cc" \
    "${libs[@]}" -lmu2e_RecoDataProducts -lart_Framework_Core -lart_Framework_Principal \
    -lcanvas -lfhiclcpp -lcetlib_except -o "$out/libmu2e_TrkPatRec_JointSeedCheck_module.so"
export CET_PLUGIN_PATH="$out:$CET_PLUGIN_PATH"
mu2e -c "$src/jointSeedCheck.fcl" -s "$input" -n 1000
