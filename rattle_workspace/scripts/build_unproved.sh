#!/usr/bin/env bash
# Fast unproved native x86-64-v3 Linux build using bootstrapped Rattle CLI
# Skips AnTT proof checking (~45 min) for rapid iteration while using the same MIR -> x86-64-v3 -O3 backend.
set -euo pipefail

RATTLE_ROOT="${RATTLE_ROOT:-../rattle/rattle}"
RATTLE_BIN="${RATTLE_BIN:-$RATTLE_ROOT/build/rattle}"

if [[ ! -x "$RATTLE_BIN" ]]; then
  echo "Error: Rattle compiler binary not found at $RATTLE_BIN" >&2
  echo "Bootstrap Rattle first on x86_64-linux (AVX2+): (cd $RATTLE_ROOT && ./bootstrap.sh)" >&2
  exit 1
fi

mkdir -p build

echo "[1/3] Building Rattle stdlib .rti interfaces..."
(cd "$RATTLE_ROOT" && bazel build --output_groups=code //library/{core,os,access,heap,global,alloc,std})

STDLIB_ARGS=()
for c in core os access heap global alloc std; do
  STDLIB_ARGS+=("$c=$RATTLE_ROOT/bazel-bin/library/$c/$c.rti")
done

echo "[2/3] Compiling veltrix CLI (-O3, x86-64-v3 AVX2)..."
"$RATTLE_BIN" build --unproved -O3 \\
  --crate-name veltrix_cli \\
  --output build/veltrix \\
  --library-crates core,os,access,heap,global,alloc,std,veltrix_core,veltrix_lang \\
  "${STDLIB_ARGS[@]}" \\
  veltrix_core=crates/veltrix_core/src/lib.rt,core,std \\
  veltrix_lang=crates/veltrix_lang/src/lib.rt,core,std,veltrix_core \\
  veltrix_cli=crates/veltrix_cli/src/main.rt,core,std,veltrix_core,veltrix_lang

echo "[3/3] Compiling veltrix-mcp stdio server (-O3)..."
"$RATTLE_BIN" build --unproved -O3 \\
  --crate-name veltrix_mcp \\
  --output build/veltrix-mcp \\
  --library-crates core,os,access,heap,global,alloc,std,veltrix_core,veltrix_lang \\
  "${STDLIB_ARGS[@]}" \\
  veltrix_core=crates/veltrix_core/src/lib.rt,core,std \\
  veltrix_lang=crates/veltrix_lang/src/lib.rt,core,std,veltrix_core \\
  veltrix_mcp=crates/veltrix_mcp/src/main.rt,core,std,veltrix_core,veltrix_lang

echo "Built build/veltrix and build/veltrix-mcp successfully."
