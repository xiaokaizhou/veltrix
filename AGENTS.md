# AGENTS.md — Veltrix 0.0.1 (`veltrix`) AI Coding Agent Guide

This document defines repository conventions, hard geometric/topological invariants, verification commands, and known pitfalls for AI coding agents modifying **Veltrix 0.0.1**.

## 1. Repository Map

| Path | Role | Tech Stack |
| --- | --- | --- |
| `native/veltrix.c` | Production dual-tier CLI modeling engine (`Tier-1` 2.5D/revolve + `Tier-2` sparse block QEF-DC + Link-Condition decimation + exporters) | Portable C11 (`-O3`, AVX2/FMA on `x86_64`), zero external deps |
| `native/veltrix_mcp.c` | Compact stdio JSON-RPC 2.0 MCP server (`~210 tokens` schema) | C11 |
| `rattle_workspace/` | Formally verified engine specs & crates (`IsClosedManifold2`, `GlbAligned4`, `StlExactLen`, `LinkCondition`) | Anthropic Rattle (`.rt`), AnTT (`.antt`), Bazel `9.3.1` |
| `studio/veltrix_studio.html` | Self-contained browser CAD IDE with 31 presets (`26` benchmark tasks + `5` flagship showcases), Z-clipper, live `.rt`/`.antt` transpiler, `.glb`/`.stl`/`.obj` export | Single-file HTML + inline JS + Three.js r128 + Tailwind CDN |
| `bench/run_tri_engine_suite.py` | Automated 26-task + 10-feature-gate verifier vs. `sculta v0.4.7` and Blender 5.3.0 `ref_meshes_blender_5_3/*.glb` | Python 3, NumPy, SciPy |
| `bench/tri_engine_verified_report.json` | Canonical empirically verified benchmark output — **never edit numbers manually** | JSON |

## 2. Hard Invariants (Never Violate)

Every geometry change in `native/`, `rattle_workspace/`, or `studio/veltrix_studio.html` must preserve:

1. **Watertight Closed 2-Manifold**: `boundary_edges == 0`, `non_manifold_edges == 0`, `non_finite_vertices == 0`, and signed tetrahedral `volume > 0` (CCW outward winding) on **all 26 benchmark tasks** (`native`) and **all 31 presets** (`studio/veltrix_studio.html`).
2. **Sharp-Feature Preservation (Tier-2 QEF-DC)**:
   - Never replace active-edge 4-step bracketed secant-bisection root-finding + sub-voxel tetrahedral SDF gradients (`heps = 1e-4 * hMin`) with coarse `2h` grid finite differences — coarse differences smear across 90° edges and turn CAD corners into jagged chamfers.
   - Keep **3×3 Jacobi SVD pseudo-inverse** QEF centered at the edge-intersection mass point with singular-value cutoff (`cutoff = 0.10 * lMax` in Studio).
   - **Disable post-QEF Newton surface pull** whenever `isSharp === true` (`minDot < 0.90`, normal divergence > 25.8°). Applying Newton pull on creases displaces sharp corner vertices according to voxel phase.
   - Maintain **isotropic cubic voxels** (`sx === sy === sz`) and feature-adaptive resolution boosting for small cylindrical bores.
3. **Multi-Hole 2.5D Extrusion (Tier-1B)**:
   - Use **Eberly horizontal-ray + reflex-cone visibility bridges** with golden-ratio angular phase offsets (`((hIdx * 0.6180339887) % 1.0)`) to break horizontal Y collinearity ties across regular grids (such as `plate100_batch` and `flange72_batch`).
   - Top and bottom caps **must reuse identical bridge indices** so opposing caps remain topologically symmetric.
4. **Cusp Unpinching (`#802`)**: Keep `O(1)` Sheet-B midpoint unpinching on 4-incident cusp edges so equal-radius sphere-on-cylinder tangent booleans stay strictly 2-manifold without perturbation nudges.
5. **Single-File Studio Constraint**: Keep `studio/veltrix_studio.html` 100% self-contained (zero local file imports, zero backend calls, zero `alert()`/`confirm()`/`prompt()`, `localStorage` wrapped in `try/catch`). Always keep `Rattle/AnTT` transpiler tabs, `BENCH_META`, and all 31 `#presetSelect` options working on click.
6. **GLB Export Compliance (`#803`)**: Emit `VEC4` linear RGBA `COLOR_0` with 4-byte aligned binary chunks and `alphaMode: "BLEND"` when alpha < 1.0.

## 3. Standard Verification Commands

Run the relevant checks after any edit:

```bash
# 1. Build & smoke-test native C11/AVX2 CLI and MCP server
make -C native clean all test

# 2. Run the automated 26-task + 10-gate benchmark suite (requires numpy/scipy; optional SCULTA_BIN)
SCULTA_BIN=/path/to/sculta python3 bench/run_tri_engine_suite.py

# 3. Verify Bazel / Rattle formal workspace (on x86-64 Linux with Rattle bootstrap)
(cd rattle_workspace && bazel test //...)
```

For `studio/veltrix_studio.html`, verify headlessly in Node.js before committing:
- Extract Sections 1–4 of the inline `<script>` (`PRESETS`, `compileVeltrixScript`, `extractManifoldDualContour`) and assert **31/31 presets** pass `boundary === 0 && nonManifold === 0 && nonFinite === 0 && volume > 0` at `res = 64`.
- Confirm sharp 3-plane box corner reconstruction error stays `< 1e-4` (baseline: `6.468e-8`).
- Confirm WebGL viewport visually renders flat multi-hole plates mirror-flat (area-weighted `28°` crease-group normals) and small bores smooth with zero console errors.

## 4. Coding Conventions & Known Gotchas

- **Zero Fabrication Rule**: Never invent, extrapolate, or hand-edit benchmark timings, IoU values, or binary sizes in `README.md`, `BENCH_META`, or `tri_engine_verified_report.json`. Re-run `bench/run_tri_engine_suite.py` to regenerate metrics.
- **License Discipline**: Project code is `Apache-2.0` (matching `anthropics/rattle`). Do **not** copy GPL-3.0 code from `wrong-nebula/sculta`.
- **Segment Count Preservation**: When raising default circle/hole segment counts in Studio or parser, preserve explicit low-polygon counts (e.g., `segs=6` on `a08_hex_nut`).
- **Large Multi-Hole Ear-Clipping Performance**: Always keep the rotating cursor and pre-tagged reflex-vertex filter inside `earClip2D` so high-segment 100-hole caps stay fast in the browser.
- **Keep Binaries Out of Git**: Never commit compiled `native/veltrix`, `native/veltrix-mcp`, or temporary benchmark renders (`*.png`, `*.svg`, `*.stl`, etc.); only `bench/ref_meshes_blender_5_3/*.glb` are tracked as ground-truth reference assets.
- **Right-Panel Layout Hygiene**: In `studio/veltrix_studio.html`, keep metric labels (`shrink-0 whitespace-nowrap`) separate from truncated/wrapped values so badges never break awkwardly inside narrow side panels.
