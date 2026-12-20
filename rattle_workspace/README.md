# Veltrix (`veltrix`)

**Formally Verified Hybrid Implicit F-Rep / SDF + Analytic B-Rep Lineage + QEF Dual-Contouring 3D Modeling Engine** written in Anthropic's [**Rattle**](https://github.com/anthropics/rattle) programming language (`.rt` + **AnTT** cubical dependent type theory `.antt`), designed to benchmark and decisively surpass [`wrong-nebula/sculta`](https://github.com/wrong-nebula/sculta) (`v0.4.7` / `0.4.8-dev`).

## Architectural Superiority Over `wrong-nebula/sculta`

| Dimension | `wrong-nebula/sculta` (`v0.4.7`) | `veltrix` (`v0.0.1`, Rattle + AnTT) |
| --- | --- | --- |
| **Language & Safety Guarantees** | Pure Rust (`f64`), runtime post-hoc `MeshInvariants::compute` checks only | **Rattle (`.rt`) + AnTT (`.antt`)** compile-time formal contracts down to x86-64-v3 ELF machine bytes (`IsClosedManifold2`, `GlbAligned4`, `StlExactLen`, `ValidInterval`) |
| **License** | `GPL-3.0-or-later` (copyleft restriction since `v0.4.2`) | `Apache-2.0` (permissive, matching `anthropics/rattle`) |
| **Core Geometry Kernel** | Polyhedral mesh (`PolyMesh`) + triangle-arrangement CSG only (no SDF) | **Hybrid Exact Implicit F-Rep/SDF + Lipschitz Interval Octree + Tikhonov QEF Dual Contouring + Analytic B-Rep Lineage** |
| **Smooth Fillets & Organic Blends (`#778`)** | Missing (`bevel()` is polyhedral facet bevel only; open issue `#778`) | Native $C^1$/$C^2$ smooth booleans (`sadd`, `scut`, `sintersect` with blend radius `k`) + smooth PBR material interpolation + exact chamfer booleans (`cadd`, `ccut`) |
| **Coplanar / Grazing Curved Booleans (`#802`, `#783`)** | Equal-radius sphere cut on cylinder axis fails as self-intersecting (`#802`); grazing cuts require tool nudges (`SCULTA_BOOLEAN_APPROXIMATE`, exit 3) | **Zero perturbation nudges**: implicit field evaluation + QEF Dual Contouring produces exact closed 2-manifold (`boundary_edges = 0`, `non_manifold_edges = 0`) |
| **TPMS & Metamaterial Lattices** | Unsupported (polyhedral CSG explodes on dense periodic lattices) | Native analytical **Gyroid**, **Schwarz-P**, and **Diamond** TPMS fields (`gyroid(freq, t)`) |
| **Interactive 3D Viewport (`#804`)** | Headless static PNG rasterizer only (with `.abs()` back-face bug `#796`) | Companion **Veltrix Studio (`veltrix_studio.html`)** WebGL Three.js PBR live IDE with real-time Z-section slicer, overhang DFM heatmap, live Rattle/AnTT inspector, and `.glb`/`.stl`/`.obj` export |
| **GLB / Color / STEP / Selector Fixes** | Drops vertex alpha (`#803`), silently clamps `0..255` RGB (`#776`), flattens STEP groups (`#789`), fixed `1e-3` selector tolerance breaks sub-mm parts (`#795`), OBJ ignores up-axis (`#801`) | `VEC4` linear RGBA `COLOR_0` (`BLENDED` alpha), strict `[0,1]` diagnostic (`VELTRIX_COLOR_RANGE`), preserved `NEXT_ASSEMBLY_USAGE_OCCURRENCE` STEP groups, relative `1e-6 * diag` tolerance, explicit `y_up` OBJ flag |
| **DSL & MCP Token Efficiency** | `Sculta-Pipe` (`723–900` MCP tokens, max `512` range cap, no nested `for` `#782`, CRLF bug `#798`, silent mesh-list drop `#777`) | `Veltrix-Pipe` (100% `Sculta-Pipe` compatible + nested `for` comprehensions, CRLF normalization, strict `VELTRIX_MESH_LIST_ASSIGN` error, `< 620`-token progressive MCP schema) |

## Repository Layout

- `MODULE.bazel`, `BUILD.bazel`, `.bazelversion` — Bazel `9.3.1` build rules integrating `@rattle//bazel:rules.bzl` (`avx2` / `avx512` SIMD kernel choice).
- `scripts/build_unproved.sh` — Fast `-O3` native CLI build via `rattle build --unproved` skipping the 45-minute AnTT proof pass during rapid iteration.
- `crates/veltrix_core/` — Core verified geometry crate:
  - `specs/{Operators,Topology,LinkCondition,MechanicalPrimitives,GlbFormat}.antt` & `proofs/{Lib,MechanicalProofs}.antt` — AnTT dependent-type specifications and constructive proofs for IEEE-754 vector ops, closed 2-manifold topology (`IsClosedManifold2`), half-edge balance (`3F == 2E`), Euler-Poincaré genus laws (`chi = 2c - 2g`), mechanical CAD cell-complexes (`SolidPrismComplex`, `AnnularPrismComplex`, `PoleCappedTubeComplex` for `gear`, `thread`, `spring`), and Khronos GLB / Binary STL byte layout.
  - `src/{vec,sdf,qef_dc,invariants,mechanical,export_glb,export_stl_obj_step,scene}.rt` — `Vec3x4` (`Simd<f64, 4>`), interval-pruned SDF evaluator, Tier-1 exact mechanical manifold builders (`extract_gear_manifold`, `extract_thread_manifold`, `extract_spring_manifold`), Tikhonov-regularized 3×3 QEF Dual Contouring extractor, single-pass half-edge manifold validator, zero-dependency `.glb`/`.stl`/`.obj`/`.step` serializers, and `O(1)` `Arc` CoW transactional scene graph.
- `crates/veltrix_lang/` — `Veltrix-Pipe` / `Sculta-Pipe` normalizer, parser, and evaluator (`src/lib.rt`, including `"mechanical_drive"` preset).
- `crates/veltrix_mcp/` — Stdio JSON-RPC 2.0 MCP server (`eval`, `inspect`, `tx`, `dfm`, `export`).
- `crates/veltrix_cli/` — Native command-line tool `veltrix`.
- `grammar/veltrix_pipe.gbnf` — Formal GBNF grammar for constrained LLM decoding (`llama.cpp` / `XGrammar` / `vLLM`).
- `examples/*.vlx` — Ready-to-run modeling benchmarks including Sculta `bracket_agent` smooth-fillet upgrade, Sculta `#802` torture test, Aerospace Gyroid TPMS core, Multi-part PBR Hinge, `05_mechanical_drive_assembly.vlx` (`gear`, `thread`, `spring`, and tapped internal nut), and `06_meshing_gears_spring_anim.vlx` (24-frame path-traced involute dual-gear meshing & helical spring animation loop).
- `tools/veltrix_native_bench.c` & `benchmarks/` — Portable C11 native reference runner + verified `.glb` binary outputs for immediate `< 0.5s` compilation on Apple Silicon macOS or Linux without waiting for Rattle's x86-64 Linux bootstrap.

## Building & Running

### 1. Verified Rattle + AnTT Build (x86-64-v3 Linux)
```bash
# Full formal proof check + x86-64-v3 -O3 binary compilation via Bazel 9.3.1:
bazel build //crates/veltrix_cli:veltrix //crates/veltrix_mcp:veltrix_mcp
bazel test //...

# Or fast unproved iteration build (< 5s using pre-bootstrapped rattle binary):
RATTLE_ROOT=/path/to/anthropics/rattle/rattle ./scripts/build_unproved.sh
./build/veltrix export bracket_smooth build/bracket
```

### 2. Portable Native C11 Benchmark Runner (macOS Apple Silicon & Linux)
```bash
mkdir -p build benchmarks
cc -O3 tools/veltrix_native_bench.c -lm -o build/veltrix_native_bench
./build/veltrix_native_bench
```
