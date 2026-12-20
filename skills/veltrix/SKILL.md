---
name: veltrix
description: Build watertight 3D CAD solids, multi-part assemblies, TPMS metamaterials, photorealistic path-traced renders, animations (.gif/.y4m), and STEP/3MF/GLB/STL/SVG engineering deliverables in milliseconds with Veltrix.
---

# Veltrix 3D Engine Skill (`veltrix` & `veltrix-mcp`)

Veltrix is a `198 KB` zero-dependency hybrid 3D parametric CAD, mechanical transmission (`gear`, `thread`, `spring`), TPMS metamaterial, and multi-core SAH-BVH path-tracing engine built for AI agents. Every solid is checked against strict topological 2-manifold invariants (`boundary_edges == 0`, `non_manifold_edges == 0`, `volume > 0`) before export.

## 5-Step Self-Healing Agent Loop

1. **Read the one-screen language spec**:
   ```bash
   veltrix spec
   ```
2. **Write a `.vlx` / `.pipe` / `.sculta` script**:
   - Default unit is `m` (`Z` is up, angles in degrees). Declare `units("mm")` for mechanical parts.
   - Prefix temporary cutters or construction solids with `_` (e.g., `_drill = cyl(3, 20)`); `_` helpers are automatically excluded from multi-part `--scene` exports and renders.
   - Built-in mechanical & metamaterial primitives: `gear(teeth, module, h, bore=..., pa=20)`, `thread(r, pitch, h, leads=1)` (works standalone or inside `hex(...) | cut(thread(...))` for internal nut threads), `spring(R, r, pitch, turns)`, and `gyroid` / `schwarz_p` / `diamond` / `lidinoid`.
3. **Evaluate & inspect JSONL telemetry (takes `< 3 ms`)**:
   ```bash
   veltrix eval --json --strict part.vlx
   # Or compile dozens of parts in one zero-spawn process (< 1.9 ms/part):
   veltrix batch --json --strict --out-dir build/ parts/*.vlx
   ```
   Read `watertight`, `boundary_edges`, `non_manifold_edges`, `components`, `genus`, `volume`, `com`, `inertia`, `overhang_pct`, `dfm_grade`, and `hint`.
4. **Fix any topological or unintended multi-shell issue**:
   - If `components > 1` when a single printable piece was intended, push bosses/handles slightly into the main body so they overlap.
   - Push boolean `cut(...)` primitives slightly past coplanar outer faces so through-holes pierce cleanly.
   - Keep explicit `color(...)` / `vcolor(...)` channels in `[0.0, 1.0]`.
5. **Export CAD assets, technical blueprints, photoreal renders, or animations**:
   ```bash
   # Single-part CAD + 3D print + blueprint export
   veltrix eval --strict part.vlx --out part.glb
   veltrix eval --strict part.vlx --out part.step --draw blueprint.svg
   veltrix eval --strict part.vlx --out part.3mf

   # Multi-part PBR scene GLB (with KHR_lights_punctual & camera) + HDRI / DOF / AgX path-traced render
   veltrix eval --strict --scene scene.vlx --out scene.glb --render shot.png

   # Turntable / parametric animation (uses built-in `t` in [0, 1), `frame`, `frames`, `fps`)
   veltrix render anim.vlx --frames 24 --fps 24 --out spin.gif
   ```

## Quick Recipe: Mechanical CAD + HDRI / DOF Photorealistic Scene

```python
_bore = cyl(0.24, 1.2, segs=64)
drive_gear = gear(20, 0.085, 0.34, bore=0.24, z0=0.0) | mat("gold", clearcoat=0.55, roughness=0.18)
bolt = thread(0.22, 0.09, 1.05, at=(0, 0, 0.52)) | mat("steel", metallic=0.95, roughness=0.20)
lens = sphere(0.54, at=(-1.15, 0.1, 0.54)) | mat("glass", ior=1.52, roughness=0.02)
pad  = sphere(0.46, at=(1.15, 0.15, 0.46)) | mat("velvet", sheen=0.92, roughness=0.72)
plinth = rbox(4.4, 3.0, 0.24, r=0.06, at=(0, 0, -0.12)) | mat("walnut", shader="wood", scale=2.6)

sky("studio", power=0.85)
light("area", at=(-3.5, -4.5, 5.5), to=(0, 0, 0.4), power=1150, size=3.0)
camera((3.8, -4.6, 3.0), (0, 0, 0.34), fov=34, aperture=0.015, focus=6.1)
render(size=(960, 540), spp=64, denoise=1, tonemap="agx", exposure=1.08, vignette=0.12, bloom=0.08)
```
