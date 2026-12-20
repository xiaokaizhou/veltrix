<p align="center">
  <img src=".github/social-preview.png" alt="Veltrix v0.0.1" width="100%" />
</p>

<h1 align="center">Veltrix</h1>

<p align="center">
  A 214 KB zero-dependency hybrid 3D parametric CAD, mechanical drive, TPMS metamaterial, and multi-core SAH-BVH path-tracing engine built for AI agents and engineers.
</p>

<p align="center">
  <strong>English</strong> · <a href="README.zh-CN.md">简体中文</a>
</p>

<p align="center">
  <a href="#quick-start">Quick Start</a> ·
  <a href="#photorealistic-path-tracing--animation">Path Tracing &amp; Animation</a> ·
  <a href="#compared-with-bob-sculta--blender">4-Engine Comparison</a> ·
  <a href="#benchmarks">Benchmarks</a> ·
  <a href="studio/veltrix_studio.html">Web Studio</a>
</p>

Veltrix (`v0.0.1`) unifies a **Tier-1 exact analytic / 2.5D multi-hole & involute-gear extrusion** fast path (with exact Tier-1 Z-rotation & translation preservation), **exact helical threads & coil springs**, a **Tier-2 multi-core true-sparse Sub-Voxel Hermite SVD-QEF Dual Contouring** kernel, **4 analytic TPMS metamaterials**, **9 CAD/manufacturing/video exporters** (including 9..12-bit LZW-compressed looping GIF89a), and a **multi-core SAH-BVH Monte Carlo path tracer with `.hdr` HDRI, UV-free Tri-Planar photo textures, Charlie sheen, thin-lens DOF, À-Trous SVGF denoising, and AgX/ACES tone mapping** inside one `213.8 KB` C11 binary, backed by **Rattle (`.rt`) + AnTT (`.antt`)** formal specifications.

- **License**: `Apache-2.0`
- **Tiny footprint**: `213.8 KB` native CLI (`181.2 KB` MCP server) on Apple Silicon macOS (`246.7 KB` stripped AVX2 on Linux `x86_64`) — **4.8× smaller** than `Bndrwe/bob` (`1.03 MB`), **19.0× smaller** than `Sculta` (`4.06 MB`), and **2,900×+ smaller** than `Blender`.
- **Exclusive Mechanical & Metamaterial CAD**: Built-in `gear(teeth, module, h, bore=..., pa=20)`, `thread(r, pitch, h, leads=1)` (external bolt or `hex(...) | cut(thread(...))` internal threaded nut), `spring(R, r, pitch, turns)`, `gyroid` / `schwarz_p` / `diamond` / `lidinoid` TPMS lattices, and C¹ smooth + 45° CNC chamfer booleans (`sadd`, `scut`, `sintersect`, `chamfer_add`, `chamfer_cut`).
- **Strict 2-manifold & DFM audit**: `26/26` benchmark tasks and `25/25` capability & formal-proof gates pass `boundary_edges == 0` and `non_manifold_edges == 0`, reporting connected `components`, `genus`, exact `volume`, `com`, `3×3` `inertia`, and 3D-print `dfm_grade`.
- **AI/Agent native**: `veltrix spec` single-screen specification, `veltrix eval --json` self-healing telemetry, zero-spawn `veltrix batch` multi-part compiler (`0.788 ms` kernel / `1.908 ms` wall per part), `skills/veltrix/SKILL.md` for Claude Code / Cursor / Codex, and `veltrix-mcp` (`~225 tokens` schema with O(1) `tx` checkpoint/rollback).
- **Zero-backend WebGL workbench**: Open `studio/veltrix_studio.html` in any browser (or deploy via GitHub Pages) to edit `.vlx` / `.sculta` / `.pipe` scripts, inspect Z-slices and DFM overhang heatmaps, and export `.glb`, `.stl`, `.obj`, `.step`, and `.png`.

<p align="center">
  <img src=".github/pt-showcase.png" alt="Rendered natively by Veltrix 214 KB SAH-BVH Path Tracer (Involute Gold Gear + Threaded Steel Shaft + Dielectric Glass + Charlie Velvet + Walnut Wood)" width="100%" />
</p>

## Quick Start

### 1. Build from source (zero dependencies, `< 1 s`)

```bash
cd native
make
./veltrix version
./veltrix spec
```

### 2. Build checked CAD solids & export STEP / 3MF / GLB / Blueprint SVG

```bash
./native/veltrix eval --json --strict bench/tasks_26/track_b_csg_stress_8/plate100_batch.sculta \
  --out plate100.glb --draw plate100.svg

./native/veltrix eval --strict bench/tasks_26/track_a_canonical_12/hex_nut.sculta \
  --out hex_nut.step

# Zero-spawn multi-part batch compilation (< 1.9 ms/part wall-clock)
./native/veltrix batch --json --strict --out-dir /tmp/glbs bench/tasks_26/track_a_canonical_12/*.sculta
```

Supported outputs: `.glb` (single-part or `--scene` multi-part with PBR, `KHR_lights_punctual` & `cameras`), `.stl`, `.obj` (`--yup`), `.step` (ISO-10303-21 AP214 `CLOSED_SHELL`), `.3mf` (OPC/ZIP), `.svg` (1200×900 4-view blueprint), `.png` (fast 4-view or path-traced), `.gif` (animated GIF89a), and `.y4m` (`YUV4MPEG2` video).

### 3. Photorealistic Path Tracing & Animation

Veltrix ships a multi-core 12-bin SAH-BVH path tracer with Next-Event Estimation, Principled BSDF (`metallic`, `roughness`, dielectric `glass`+`ior`, `clearcoat`, Charlie grazing `sheen`, `emission`), 7 UV-free 3D procedural solid shaders (`wood`, `marble`, `voronoi`, `checker`, `brick`, `noise`, `carbon`), UV-free Tri-Planar photo textures (`texture="img.ppm|.tga|.hdr"`), Equirectangular `.hdr` HDRI & 4 built-in studio/outdoor domes (`"studio"`, `"sunset"`, `"alpine"`, `"night"`), thin-lens DOF (`aperture=`, `focus=`), lens effects (`exposure=`, `vignette=`, `ca=`, `bloom=`), 3-pass À-Trous G-buffer denoising, and `AgX` / `ACES` tone mapping:

```python
plate = box(3.8, 2.3, 0.32, z0=0)
  | bevel(vertical, 0.28, segs=12)
  | cut(cyl(0.24, 1.0, segs=64))
  | cut(cyl(0.16, 1.0, segs=48), at=[(1.45,0.72,0), (-1.45,0.72,0), (1.45,-0.72,0), (-1.45,-0.72,0)])
  | mat("steel", metallic=0.95, roughness=0.18)

drive_gear = gear(20, 0.082, 0.30, bore=0.24, z0=0.32) | mat("gold", clearcoat=0.55, roughness=0.18)
shaft = thread(0.23, 0.085, 1.15, at=(0, 0, 0.58)) | mat("titanium", metallic=0.92, roughness=0.22)
lens  = sphere(0.54, at=(-1.12, 0.05, 0.86)) | mat("glass", ior=1.52, roughness=0.02)
orb   = sphere(0.44, at=(1.15, 0.08, 0.76)) | mat("velvet", sheen=0.92, roughness=0.72)
plinth = rbox(4.8, 3.3, 0.24, r=0.06, at=(0, 0, -0.12)) | mat("walnut", shader="wood", scale=2.6)

sky("studio", power=0.75)
light("area", at=(-3.6, -4.6, 5.6), to=(0, 0, 0.45), power=1150, size=3.2)
camera((3.9, -4.7, 3.1), (0, 0, 0.36), fov=34, aperture=0.014, focus=6.15)
render(size=(960, 540), spp=64, denoise=1, tonemap="agx", exposure=1.06, vignette=0.12, bloom=0.08)
```

<p align="center">
  <img src=".github/mech-drive-anim.gif" alt="24-Frame Path-Traced Involute Dual-Gear Meshing (16T Gold Pinion + 24T Steel Spur Gear) &amp; Synchronized Frenet-Serret Helical Coil Spring Loop rendered natively by Veltrix" width="100%" />
</p>

```bash
# Export multi-part scene GLB + AgX path-traced PNG
./native/veltrix eval --strict --scene scene.vlx --out scene.glb --render shot.png

# Render the exact involute dual-gear meshing & helical spring loop above (24 frames @ 24 fps, LZW GIF89a)
./native/veltrix render rattle_workspace/examples/06_meshing_gears_spring_anim.vlx --out .github/mech-drive-anim.gif
```

### 4. AI Agent Skill & MCP Server

- **Claude Code / Cursor / Codex Skill**: Point your agent at `skills/veltrix/SKILL.md` or run `./native/veltrix spec`.
- **Stdio MCP Server (`~225 tokens`)**:

```json
{
  "mcpServers": {
    "veltrix": {
      "command": "/path/to/veltrix/native/veltrix-mcp"
    }
  }
}
```

## Compared with Bob, Sculta & Blender

| Capability / Metric | Veltrix `0.0.1` | Bndrwe/bob | Sculta `0.4.8` | Blender `4.0 / 5.3` |
| --- | --- | --- | --- | --- |
| License | **Apache-2.0** | MIT | GPL-3.0 | GPL-3.0 |
| Platform Support | **macOS Apple Silicon + Linux x86_64/ARM64 + Browser WebGL** | Linux `x86_64` AVX2 only | Linux / macOS | Desktop OS |
| Native Binary Size | **213.8 KB** (`181.2 KB` MCP) | 1.03 MB (`1,029,632 B`) | 4.06 MB | 149 MB + 467 MB libs |
| Build Toolchain | **< 1s `make` (Zero-dep C11)** + optional Rattle/AnTT | Bazel + Rust + Rattle (hours bootstrap) | Rust / Cargo | C/C++ + Python |
| Whole Run (`start + build + GLB`) | **2.981 ms** (`1.908 ms` in `batch`) | 2.89 ms (author 4c bench) | 5.81 ms | 637 ms |
| Modeling Step Only | **0.952 ms** (`0.788 ms` in `batch`, `IoU 0.9966`) | 1.07 ms | 2.51 ms | 29.0 ms |
| Cold Start / Working RSS | **0.43 ms** Linux (`1.69 ms` macOS) / **1.39–1.52 MB** | 0.97 ms / 1.98 MB | 1.52 ms / 5.86 MB | 425 ms / 220 MB |
| Heavy CSG Stress (8 tasks) | **42.15 ms** whole / **29.12 ms** kernel | Local boolean + BSP | 689.03 ms (`16.3×` slower) | — |
| Torture & Tangent Booleans | **6/6 PASS** (O(E) Sheet-B unpinch) | Edge-touch requires manual overlap | 0/6 PASS | Manual cleanup |
| Mechanical CAD Primitives | **`gear`, `thread` (bolt & nut), `spring`** | None (manual approximations) | None | Add-ons |
| TPMS Metamaterials | **4** (`gyroid`, `schwarz_p`, `diamond`, `lidinoid`) | None | None | Geometry Nodes |
| Smooth & Chamfer Booleans | **`sadd` / `scut` / `sintersect` + `chamfer_add/cut`** | Hard booleans + edge bevel | Hard booleans | Modifiers |
| Path Tracer, HDRI, Textures & Lens | **SAH-BVH + `.hdr` HDRI + Tri-Planar `.ppm`/`.tga` + 7 3D Shaders + Sheen + DOF + Vignette/CA + SVGF + AgX/ACES** | BVH + HDRI + Box Textures + 6 Shaders + Sheen + DOF + Denoiser + AgX/ACES | None | Cycles |
| Animation (`.gif` / `.y4m` / PNGs) | **Yes** (`t`, `frame`, GIF89a, Y4M, PNGs) | Yes | No | Yes |
| STEP AP214 & 3MF Export | **Yes** (`.step` `CLOSED_SHELL` + `.3mf` OPC ZIP) | No | No | Add-ons |
| Engineering SVG Blueprint | **Yes** (1200×900 4-view + DFM titleblock) | No | Basic SVG | Freestyle |
| Browser WebGL Studio & MCP | **Yes** (`studio/veltrix_studio.html` + `veltrix-mcp` `tx` rollback) | No GUI / No MCP server | No GUI | Desktop GUI |
| Physics & DFM Telemetry | **Watertight, `components`, `genus`, `3×3` `inertia`, `dfm_grade`, `hint`** | Watertight, `components`, `genus`, `volume` | Basic mesh stats | Manual |

## Benchmarks

Reproduce locally in seconds with `python3 bench/run_quad_engine_suite.py` (compiles an on-the-fly native C `posix_spawn` + `wait4`/`getrusage` harness and writes `bench/quad_engine_verified_report.json`).

- **Track A (12 Canonical Tasks vs Blender 5.3 Ground Truth)**: **12/12 PASS**, Mean 3D **IoU = `0.9966`** (`9/12` tasks hit `IoU = 1.0000`), GeoMean whole-run `posix_spawn` = **`2.981 ms`** (`1.908 ms/part` in `veltrix batch`), GeoMean modeling+audit+GLB = **`0.952 ms`** (`0.788 ms` in `veltrix batch`).
- **Track B (8 Heavy CSG Stress Tasks)**: **8/8 PASS**, total `posix_spawn` whole-run = **`42.15 ms`** (`29.12 ms` kernel total vs Sculta `689.03 ms` — **16.3× faster** end-to-end):
  - `chain40_holes`: **`0.82 ms`** kernel / **`2.40 ms`** whole (vs Sculta `84.73 ms`, **35.3× faster**)
  - `seq30_holes`: **`0.85 ms`** kernel / **`2.46 ms`** whole (vs Sculta `67.18 ms`, **27.3× faster**)
  - `flange72_batch`: **`1.63 ms`** kernel / **`3.15 ms`** whole (vs Sculta `140.96 ms`, **44.7× faster**)
  - `plate100_batch`: **`2.56 ms`** kernel / **`4.28 ms`** whole (vs Sculta `188.68 ms`, **44.1× faster**)
- **Track C (6 Torture & TPMS Tasks)**: **6/6 PASS** (`issue802_tangent_1`, `issue802_tangent_2`, `issue799_coplanar_inset`, `issue782_nested_for`, `issue778_smooth_sadd`, `nextgen_gyroid_tpms` 52,576 watertight triangles in `25.52 ms`).
- **Track E (25 Full-Spectrum Capability & Formal Proof Gates `G01`–`G25`)**: **25/25 PASS** across all 9 export/video formats, mechanical `gear`/`thread`/`spring` primitives, bit-for-bit AnTT `MechanicalProofs.antt` Euler/half-edge witness parity (`G25`), `.hdr` HDRI + `.ppm` Tri-Planar texture + Charlie sheen + thin-lens DOF + vignette/CA, multi-part `KHR_lights_punctual` scene GLB, 4 TPMS lattices, zero-spawn `veltrix batch`, and MCP checkpoint/rollback.

## Releases & Packages

Tagged releases (`v*`) automatically publish binaries and container images via `.github/workflows/release.yml`, while `.github/workflows/pages.yml` deploys **Veltrix Studio** to GitHub Pages:

```bash
docker pull ghcr.io/xiaokaizhou/veltrix:0.0.1
docker run --rm -v "$PWD:/work" ghcr.io/xiaokaizhou/veltrix:0.0.1 \
  eval --json --strict /work/part.sculta --out /work/part.glb
```

## Repository Layout

```text
.
├── native/              # Zero-dep C11 CLI (veltrix.c), SAH-BVH path tracer (veltrix_pt.h) & MCP server
├── studio/              # Single-file WebGL CAD, mechanical & TPMS studio (veltrix_studio.html)
├── skills/veltrix/      # Turnkey SKILL.md for Claude Code, Cursor, Codex & Gemini agents
├── rattle_workspace/    # Rattle (.rt) + AnTT (.antt) formal workspace & GBNF grammar
├── bench/               # 26-task + 25-gate automated benchmark suite & Blender 5.3 reference meshes
├── .github/             # Releases, GHCR Packages & GitHub Pages workflows + issue templates
├── Dockerfile           # Minimal Alpine CLI/MCP container image
├── AGENTS.md            # AI coding agent architecture & geometric invariants guide
└── LICENSE              # Apache-2.0
```

## License

Licensed under the [Apache License 2.0](LICENSE).
