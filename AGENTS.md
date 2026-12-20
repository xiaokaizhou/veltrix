# AGENTS.md — Veltrix 0.0.1 (`veltrix`) AI Coding Agent Guide

## 1. Quick Orientation

Veltrix (`v0.0.1`) is a `197.7 KB` zero-dependency hybrid 3D parametric CAD, mechanical transmission (`gear`, `thread`, `spring`), TPMS metamaterial, and multi-core SAH-BVH path-tracing engine designed for AI coding agents and mechanical workflows:

- **Agent Skill & Spec**: Run `./native/veltrix spec` or read `skills/veltrix/SKILL.md` for the single-screen language reference and 5-step self-healing verification loop.
- **Native Engine (`native/`)**:
  - `native/veltrix.c`: Tier-1 exact analytic `revolve` / `thread` / `spring` + reflex-accelerated 2.5D multi-hole/polygon/`gear` extruder, Tier-2 multi-core true-sparse `4×4×4` Sub-Voxel Hermite Jacobi-SVD QEF Dual Contouring (`< 250 KB` working grid), Loop manifold `subdiv`, O(E) hash-table topology + Union-Find `components` + `3×3` inertia tensor auditor, zero-spawn `veltrix batch` compiler, and `.glb` (single + `--scene` `KHR_lights_punctual` / `cameras`), `.stl`, `.obj`, `.step` (AP214), `.3mf`, `.svg`, `.png` exporters.
  - `native/veltrix_pt.h`: Multi-core `pthread` 12-bin SAH-BVH Monte Carlo path tracer, Principled BSDF (`metallic`, `roughness`, `glass`/`ior`, `clearcoat`, Charlie grazing `sheen`, `emission`), 7 UV-free 3D solid procedural shaders (`wood`, `marble`, `voronoi`, `checker`, `brick`, `noise`, `carbon`), UV-free Tri-Planar Box Photo Textures (`.ppm`/`.tga`/`.hdr`), Equirectangular Radiance `.hdr` HDRI + 4 studio/outdoor environment domes (`"studio"`, `"sunset"`, `"alpine"`, `"night"`), thin-lens DOF (`aperture`, `focus`), optical lens post-processing (`exposure`, `vignette`, `ca`, `bloom`), 3-pass À-Trous G-buffer denoiser, `AgX`/`ACES` tone mapping, and pure-C GIF89a (`.gif`) + `YUV4MPEG2` (`.y4m`) animation encoders.
  - `native/veltrix_mcp.c`: Stdio JSON-RPC 2.0 MCP server (`~225 tokens` schema) with `eval`, `inspect`, `tx` (`checkpoint`/`rollback`), and `export`.
- **Browser Workbench (`studio/veltrix_studio.html`)**: Zero-backend single-file WebGL studio supporting all 26 Track A/B/C tasks, 9 flagship showcases (including `S09` mechanical gear/thread/spring assembly), `.rt`/`.antt` transpilation, Z-section clipping, DFM overhang heatmap, and `.glb`/`.stl`/`.obj`/`.step`/`.png` exports.
- **Formal Workspace (`rattle_workspace/`)**: Rattle (`.rt`) + AnTT (`.antt`) dependent-type specifications (`Topology.antt`, `LinkCondition.antt`, `MechanicalPrimitives.antt`, `Operators.antt`, `GlbFormat.antt`), constructive algebraic proofs (`MechanicalProofs.antt`), mechanical kernel (`mechanical.rt`), and GBNF grammar.

## 2. Build & Verification Commands

Run these before committing any geometry, shader, or exporter changes:

```bash
make -C native clean all
python3 bench/run_quad_engine_suite.py
```

All **26/26** Track A/B/C tasks and **25/25** Track E capability & formal-proof gates (`G01`–`G25`) must pass with `0` compiler warnings under `-Wall -Wextra`.

## 3. Non-Negotiable Geometric & Format Invariants

1. **Closed Orientable 2-Manifold Gate (`--strict`)**:
   - Every exported solid must satisfy `boundary_edges == 0`, `non_manifold_edges == 0`, `nan_verts == 0`, and signed `volume > 0.0` (`3F == 2E`).
   - Do not re-enable inward Newton vertex pull on sharp QEF cells (`min_dot < 0.90`); sharp creases rely on singular-value-truncated Jacobi SVD to maintain sub-voxel corner precision (`IoU = 0.9966` across Track A).
2. **Helper Solids & Scene Graph**:
   - Variables starting with `_` (e.g., `_cutter`) are private construction helpers and must never appear as exported nodes in `--scene` GLB or path-traced renders.
3. **Khronos glTF 2.0 Binary Alignment**:
   - Keep `"asset":{"version":"2.0"}` (Khronos spec version, distinct from Veltrix engine version `0.0.1`), 4-byte JSON `0x20` padding, 4-byte `BIN\0` `0x00` padding, and `VEC4` linear RGBA `COLOR_0` with `"alphaMode":"BLEND"` whenever transparency/transmission is present.
4. **Zero Tracked Build Binaries or Secrets**:
   - Never commit compiled binaries (`native/veltrix`, `native/veltrix-mcp`), local absolute paths, or credentials.
