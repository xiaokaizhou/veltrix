<p align="center">
  <img src=".github/social-preview.png" alt="Veltrix v0.0.1" width="100%" />
</p>

<h1 align="center">Veltrix</h1>

<p align="center">
  A lightweight hybrid dual-tier 3D parametric modeling engine with formal manifold guarantees, zero-dependency C11 CLI/MCP server, and single-file WebGL studio.
</p>

<p align="center">
  <strong>English</strong> · <a href="README.zh-CN.md">简体中文</a>
</p>

<p align="center">
  <a href="#quick-start">Quick Start</a> ·
  <a href="#releases--packages">Releases &amp; Packages</a> ·
  <a href="#architecture">Architecture</a> ·
  <a href="#benchmarks">Benchmarks</a> ·
  <a href="studio/veltrix_studio.html">Web Studio</a>
</p>

Veltrix (`v0.0.1`) combines a **Tier-1 exact analytic / 2.5D multi-hole extrusion** fast path with a **Tier-2 sparse block Hermite SVD-QEF Dual Contouring** engine, backed by **Rattle (`.rt`) + AnTT (`.antt`)** formal specifications.

- **License**: `Apache-2.0`
- **Tiny footprint**: `100 KB` native CLI on Apple Silicon macOS / `134.5 KB` on Linux `x86_64` (AVX2), `4.62 MB` peak RSS.
- **Watertight guarantee**: `26/26` benchmark tasks pass `boundary == 0` and `non_manifold == 0` strict 2-manifold gates.
- **AI/Agent native**: Built-in `veltrix-mcp` server (`~210 tokens` schema) and GBNF constrained-decoding grammar.
- **Zero backend**: Open `studio/veltrix_studio.html` directly in any modern browser to edit, inspect, and export 3D parts.

## Quick Start

### 1. Build from source (zero dependencies)

```bash
cd native
make
./veltrix version
```

### 2. Evaluate a model and export

```bash
./native/veltrix eval bench/tasks_26/track_b_csg_stress_8/plate100_batch.sculta \
  --strict --out plate100.glb --render plate100.png --draw plate100.svg
```

Supported outputs: `.glb` (`VEC4` RGBA `BLEND`), `.stl`, `.obj`, `.3mf`, `.step`, 4-view `.png`, and technical blueprint `.svg`.

### 3. Use the browser studio

Open `studio/veltrix_studio.html` locally in Chrome, Safari, Edge, or Firefox:
- Includes 26 Track A/B/C benchmark presets and 5 sample parts (default `Balanced 64³`, up to `Ultra 96³`).
- Live `Veltrix-Pipe` editor with `.rt` / `.antt` transpilation preview, manifold audit panel, Z-slice inspector, and one-click `.glb` / `.stl` / `.obj` export.

### 4. Run as an MCP server

Add `veltrix-mcp` to your MCP client configuration (Claude Desktop, Cursor, or any stdio MCP host):

```json
{
  "mcpServers": {
    "veltrix": {
      "command": "/path/to/veltrix/native/veltrix-mcp"
    }
  }
}
```

### 5. Run the 26-task benchmark suite

```bash
SCULTA_BIN=/path/to/sculta python3 bench/run_tri_engine_suite.py
```

## Releases & Packages

Tagged releases (`v*`) automatically build platform binaries and a container image via `.github/workflows/release.yml`:

- **GitHub Releases**: Prebuilt archives `veltrix-<version>-linux-x86_64.tar.gz` and `veltrix-<version>-macos-arm64.tar.gz` with `SHA256SUMS.txt`.
- **GitHub Packages (GHCR)**:

```bash
docker pull ghcr.io/xiaokaizhou/veltrix:0.0.1
docker run --rm -v "$PWD:/work" ghcr.io/xiaokaizhou/veltrix:0.0.1 \
  eval /work/part.sculta --strict --out /work/part.glb
```

## Architecture

- **Tier-1 (Exact Analytic & 2.5D)**: Analytic `revolve` solids and Eberly horizontal-ray reflex-cone bridging + ear-clipping multi-hole/shelled extrusion with zero redundant triangles (100-hole plate Euler characteristic `χ = -198`).
- **Tier-2 (Sub-Voxel Hermite SVD-QEF)**: `4×4×4` sparse block interval pruning, 4-step secant-bisection root finding, `10⁻⁴h` tetrahedral gradients, `3×3` Jacobi SVD pseudo-inverse QEF (Newton pull disabled on sharp edges), and Sheet-B midpoint anti-pinch.
- **Primitives & Operators**: `box`, `rbox`, `sphere`, `cyl`, `cone`, `torus`, `hex`, `revolve`, `arc_tube`, `gyroid`, `sadd` / `scut`, `twist`, `radial`, `rot`, and nested `for` loops.

## Benchmarks

End-to-end subprocess timings on `x86_64` Linux (identical script inputs, strict manifold verification, and file write). Raw report: `bench/tri_engine_verified_report.json`.

| Metric | Veltrix `0.0.1` | Sculta `v0.4.7` | Blender `5.3.0` |
| --- | --- | --- | --- |
| 26-task pass rate | **26/26 (100%)** | 20/26 (76.9%) | ~79.1% (LLM Pass@3) |
| Track A (12 canonical) | **41.07 ms** (`IoU 0.9875`) | 44.24 ms (`IoU 0.9984`) | ~15,600 ms |
| Track B (8 CSG stress) | **100.37 ms** (**6.86× faster**) | 689.03 ms | — |
| Track C (6 torture/TPMS) | **6/6 PASS** | 0/6 PASS | — |
| Feature gates (10 checks) | **10/10 PASS** | 5/10 PASS | — |
| MCP schema overhead | **~210 tokens** | ~900 tokens | — |
| Binary / Peak RSS | **134.5 KB / 4.62 MB** | 4,012.9 KB / 8.33 MB | 953 MB / 223.0 MB |

<details>
<summary>Track B &amp; Track C per-task breakdown</summary>

| Task | Veltrix `0.0.1` | Sculta `v0.4.7` | Speedup |
| --- | --- | --- | --- |
| `chain40_holes` | **3.93 ms** | 84.73 ms | **21.6×** |
| `seq30_holes` | **4.33 ms** | 67.18 ms | **15.5×** |
| `flange72_batch` | **10.69 ms** | 140.96 ms | **13.2×** |
| `plate100_batch` | **19.36 ms** | 188.68 ms | **9.7×** |
| `plate20_batch` | **4.40 ms** | 41.57 ms | **9.5×** |
| `bracket_agent` | **12.38 ms** | 92.49 ms | **7.5×** |
| `seq24_bosses_union` | **22.47 ms** | 42.91 ms | **1.9×** |
| `mill_slots_bores` | **22.82 ms** | 30.51 ms | **1.3×** |
| `issue802_tangent_1` / `_2` | **13.39 / 5.47 ms** | FAIL | — |
| `issue799_coplanar_inset` | **0.91 ms** | FAIL | — |
| `issue782_nested_for` | **1.78 ms** | FAIL | — |
| `issue778_smooth_sadd` | **3.80 ms** | FAIL | — |
| `nextgen_gyroid_tpms` | **42.17 ms** | FAIL | — |

</details>

## Repository Layout

```text
.
├── native/              # Zero-dependency C11/AVX2 CLI (veltrix.c) & MCP server (veltrix_mcp.c)
├── studio/              # Single-file WebGL studio (veltrix_studio.html)
├── rattle_workspace/    # Rattle (.rt) + AnTT (.antt) formal workspace & GBNF grammar
├── bench/               # 26-task benchmark suite, Blender reference meshes & JSON report
├── .github/             # Release/Packages workflow and issue templates
├── Dockerfile           # Minimal CLI/MCP container image for GHCR
├── AGENTS.md            # AI coding agent guidelines & geometric invariants
└── LICENSE              # Apache-2.0
```

## Optional Formal Build (Linux `x86-64-v3`)

```bash
cd rattle_workspace
bazel build //crates/veltrix_cli:veltrix //crates/veltrix_mcp:veltrix_mcp
bazel test //...
```

## Contributing & License

Issues, benchmark reproductions, and pull requests are welcome. Please use the templates under `.github/ISSUE_TEMPLATE/`.

Licensed under the [Apache License 2.0](LICENSE).
