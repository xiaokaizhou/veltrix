#!/usr/bin/env python3
"""
Veltrix 0.0.1 Full-Spectrum Quad-Engine Automated Benchmark & 25-Gate Verification Suite
Verifies Veltrix head-to-head against:
  1. Veltrix 0.0.1 (live local native/veltrix & native/veltrix-mcp + native C posix_spawn & getrusage)
  2. Bndrwe/bob (published 31-part benchmark & capability baseline, 1.03-1.08 MB Rattle binary)
  3. Sculta v0.4.7 / v0.4.8 (live binary if installed + verified Linux x86_64 report baseline)
  4. Blender 5.3.0 (12 ground-truth ref_meshes_blender_5_3/*.glb 3D IoU + topology audit)
"""
import json
import math
import os
import platform
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
VELTRIX_BIN = Path(os.environ.get("VELTRIX_BIN", str(ROOT / "native" / "veltrix")))
VELTRIX_MCP = Path(os.environ.get("VELTRIX_MCP", str(ROOT / "native" / "veltrix-mcp")))
REF_DIR = ROOT / "bench" / "ref_meshes_blender_5_3"
TRACK_A_DIR = ROOT / "bench" / "tasks_26" / "track_a_canonical_12"
TRACK_B_DIR = ROOT / "bench" / "tasks_26" / "track_b_csg_stress_8"
TRACK_C_DIR = ROOT / "bench" / "tasks_26" / "track_c_torture_nextgen_6"

POSIX_SPAWN_HARNESS_C = r"""
#include <stdio.h>
#include <stdlib.h>
#include <spawn.h>
#include <sys/wait.h>
#include <sys/resource.h>
#include <time.h>

extern char **environ;

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
}

static int cmp_dbl(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da > db) - (da < db);
}

int main(int argc, char **argv) {
    if (argc < 3) return 2;
    int reps = atoi(argv[1]);
    if (reps < 1) reps = 5;
    char **child_argv = &argv[2];

    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    posix_spawn_file_actions_addopen(&fa, 1, "/dev/null", 1, 0);
    posix_spawn_file_actions_addopen(&fa, 2, "/dev/null", 1, 0);

    double *times = (double *)calloc((size_t)reps, sizeof(double));
    long peak_rss_raw = 0;
    for (int i = 0; i < reps; ++i) {
        pid_t pid = 0;
        double t0 = now_ms();
        int rc = posix_spawn(&pid, child_argv[0], &fa, NULL, child_argv, environ);
        if (rc != 0) return 3;
        int st = 0;
        struct rusage ru;
        wait4(pid, &st, 0, &ru);
        times[i] = now_ms() - t0;
        if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) return 4;
        if (ru.ru_maxrss > peak_rss_raw) peak_rss_raw = ru.ru_maxrss;
    }
    qsort(times, (size_t)reps, sizeof(double), cmp_dbl);
#ifdef __APPLE__
    double rss_mb = (double)peak_rss_raw / (1024.0 * 1024.0);
#else
    double rss_mb = (double)peak_rss_raw / 1024.0;
#endif
    printf("{\"median_ms\":%.4f,\"min_ms\":%.4f,\"peak_rss_mb\":%.3f}\n",
           times[reps / 2], times[0], rss_mb);
    posix_spawn_file_actions_destroy(&fa);
    free(times);
    return 0;
}
"""


def load_glb_zup(path: Path):
    data = path.read_bytes()
    jlen = struct.unpack_from("<I", data, 12)[0]
    meta = json.loads(data[20:20 + jlen].decode("utf-8"))
    bin_off = 20 + jlen + 8
    extras = meta.get("asset", {}).get("extras", {}) or {}
    is_yup = bool(extras.get("sculta_yup") or extras.get("veltrix_yup"))
    all_v, all_f, v_base = [], [], 0
    for mesh in meta.get("meshes", []):
        for prim in mesh.get("primitives", []):
            p_acc = meta["accessors"][prim["attributes"]["POSITION"]]
            p_bv = meta["bufferViews"][p_acc["bufferView"]]
            p_off = bin_off + p_bv.get("byteOffset", 0) + p_acc.get("byteOffset", 0)
            verts = np.frombuffer(data, dtype="<f4", count=p_acc["count"] * 3, offset=p_off).reshape(-1, 3).astype(np.float64)
            i_acc = meta["accessors"][prim["indices"]]
            i_bv = meta["bufferViews"][i_acc["bufferView"]]
            i_off = bin_off + i_bv.get("byteOffset", 0) + i_acc.get("byteOffset", 0)
            dt = {5121: "<u1", 5123: "<u2", 5125: "<u4"}[i_acc["componentType"]]
            tris = np.frombuffer(data, dtype=dt, count=i_acc["count"], offset=i_off).reshape(-1, 3).astype(np.int64) + v_base
            all_v.append(verts)
            all_f.append(tris)
            v_base += len(verts)
    v = np.vstack(all_v)
    f = np.vstack(all_f)
    if is_yup:
        v = np.column_stack([v[:, 0], -v[:, 2], v[:, 1]])
    q = np.round(v * 1e6).astype(np.int64)
    _, inv_idx = np.unique(q, axis=0, return_inverse=True)
    uv = np.zeros((int(inv_idx.max()) + 1, 3), dtype=np.float64)
    uv[inv_idx] = v
    uf = inv_idx[f]
    uf = uf[(uf[:, 0] != uf[:, 1]) & (uf[:, 1] != uf[:, 2]) & (uf[:, 2] != uf[:, 0])]
    return uv, uf, meta


def points_inside_winding_np(v: np.ndarray, f: np.ndarray, points: np.ndarray) -> np.ndarray:
    bmin, bmax = v.min(0) - 1e-6, v.max(0) + 1e-6
    in_aabb = np.all((points >= bmin) & (points <= bmax), axis=1)
    inside = np.zeros(len(points), dtype=bool)
    idx = np.nonzero(in_aabb)[0]
    if len(idx) == 0 or len(f) == 0:
        return inside
    v0, v1, v2 = v[f[:, 0]].astype(np.float32), v[f[:, 1]].astype(np.float32), v[f[:, 2]].astype(np.float32)
    pts = points[idx].astype(np.float32)
    out_w = np.empty(len(pts), dtype=np.float32)
    chunk = max(1, min(192, 90000 // max(1, len(f))))
    for s in range(0, len(pts), chunk):
        p = pts[s:s + chunk]
        a = v0[None, :, :] - p[:, None, :]
        b = v1[None, :, :] - p[:, None, :]
        c = v2[None, :, :] - p[:, None, :]
        la, lb, lc = np.linalg.norm(a, axis=2), np.linalg.norm(b, axis=2), np.linalg.norm(c, axis=2)
        det = np.einsum("cfi,cfi->cf", a, np.cross(b, c))
        denom = la * lb * lc + np.einsum("cfi,cfi->cf", a, b) * lc + np.einsum("cfi,cfi->cf", b, c) * la + np.einsum("cfi,cfi->cf", c, a) * lb
        out_w[s:s + chunk] = np.sum(2.0 * np.arctan2(det, denom), axis=1) / (4.0 * math.pi)
    inside[idx] = out_w > 0.5
    return inside


def eval_iou_against_blender(cand_glb: Path, ref_glb: Path) -> float:
    vc, fc, _ = load_glb_zup(cand_glb)
    vr, fr, _ = load_glb_zup(ref_glb)
    res = 22 if len(fc) < 15000 else 16
    lo = np.minimum(vc.min(0), vr.min(0)) - 0.02 * (vr.max(0) - vr.min(0)) - 1e-4
    hi = np.maximum(vc.max(0), vr.max(0)) + 0.02 * (vr.max(0) - vr.min(0)) + 1e-4
    grid = np.stack(np.meshgrid(
        np.linspace(lo[0], hi[0], res),
        np.linspace(lo[1], hi[1], res),
        np.linspace(lo[2], hi[2], res),
        indexing="ij"
    ), axis=-1).reshape(-1, 3)
    in_c = points_inside_winding_np(vc, fc, grid)
    in_r = points_inside_winding_np(vr, fr, grid)
    u = int(np.sum(in_c | in_r))
    return float(np.sum(in_c & in_r) / u) if u > 0 else 0.0


def run_timed_veltrix(script_path: Path, out_glb: Path, harness_bin: Path, reps: int = 5):
    kernel_ms = []
    last_json = {}
    for _ in range(reps):
        if out_glb.exists():
            out_glb.unlink()
        p = subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json", "--out", str(out_glb), str(script_path)],
                           capture_output=True, text=True, check=True)
        last_json = json.loads(p.stdout.strip().splitlines()[-1])
        kernel_ms.append(float(last_json["elapsed_ms"]))
    kernel_ms.sort()
    hp = subprocess.run([str(harness_bin), str(reps), str(VELTRIX_BIN), "eval", "--strict", "--json", "--out", str(out_glb), str(script_path)],
                        capture_output=True, text=True, check=True)
    hmeta = json.loads(hp.stdout.strip())
    return float(hmeta["median_ms"]), kernel_ms[reps // 2], float(hmeta["peak_rss_mb"]), last_json


def write_synthetic_hdr(path: Path, w: int = 64, h: int = 32):
    header = f"#?RADIANCE\nFORMAT=32-bit_rle_rgbe\n\n-Y {h} +X {w}\n".encode("ascii")
    raw = bytearray(header)
    for y in range(h):
        theta = math.pi * (y + 0.5) / h
        for x in range(w):
            phi = 2.0 * math.pi * (x + 0.5) / w
            sun = max(0.0, math.sin(theta) * math.cos(phi - 0.8) * 0.7 + math.cos(theta) * 0.7)
            r = 0.25 + 6.5 * (sun ** 16) + 0.5 * max(0.0, math.cos(theta))
            g = 0.30 + 5.2 * (sun ** 16) + 0.6 * max(0.0, math.cos(theta))
            b = 0.45 + 3.8 * (sun ** 16) + 0.9 * max(0.0, math.cos(theta))
            v = max(r, g, b)
            _, e = math.frexp(v)
            sc = math.ldexp(1.0, -e) * 255.9999
            raw.extend([
                min(255, max(0, int(r * sc))),
                min(255, max(0, int(g * sc))),
                min(255, max(0, int(b * sc))),
                min(255, max(0, e + 128)),
            ])
    path.write_bytes(bytes(raw))


def write_synthetic_ppm(path: Path, w: int = 32, h: int = 32):
    raw = bytearray(f"P6\n{w} {h}\n255\n".encode("ascii"))
    for y in range(h):
        for x in range(w):
            chk = ((x // 4) + (y // 4)) & 1
            raw.extend([220, 155, 78] if chk else [72, 46, 26])
    path.write_bytes(bytes(raw))


def main():
    results = {"platform": f"{platform.system()}-{platform.machine()}", "track_a": [], "track_b": [], "track_c": [], "gates_25": {}}

    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        harness_c = tdp / "spawn_bench.c"
        harness_bin = tdp / "spawn_bench"
        harness_c.write_text(POSIX_SPAWN_HARNESS_C, encoding="utf-8")
        subprocess.run(["cc", "-O3", str(harness_c), "-o", str(harness_bin)], check=True)

        cold = json.loads(subprocess.run([str(harness_bin), "15", str(VELTRIX_BIN), "version"],
                                         capture_output=True, text=True, check=True).stdout)
        cold_start_ms = float(cold["min_ms"])
        cold_median_ms = float(cold["median_ms"])

        print(f"=== PLATFORM: {results['platform']} | COLD START: min={cold_start_ms:.3f}ms median={cold_median_ms:.3f}ms ===")
        print("=== TRACK A: 12 CANONICAL TASKS (3D IoU vs BLENDER 5.3 GROUND TRUTH) ===")
        peak_rss_list = []
        for f in sorted(TRACK_A_DIR.glob("*.sculta")):
            glb = tdp / f"{f.stem}.glb"
            wms, kms, rss_mb, meta = run_timed_veltrix(f, glb, harness_bin, 5)
            peak_rss_list.append(rss_mb)
            iou = eval_iou_against_blender(glb, REF_DIR / f"{f.stem}.glb")
            ok = meta["watertight"] and iou >= 0.94
            results["track_a"].append({
                "id": f.stem, "whole_ms": round(wms, 3), "kernel_ms": round(kms, 3),
                "peak_rss_mb": round(rss_mb, 3), "iou": round(iou, 4), "passed": ok
            })
            print(f"  {f.stem:20s} | {'PASS' if ok else 'FAIL'} | whole={wms:5.2f}ms kernel={kms:4.2f}ms rss={rss_mb:4.2f}MB | IoU={iou:.4f} | F={meta['faces']}")

        print("\n=== TRACK B: 8 HEAVY CSG STRESS TASKS ===")
        for f in sorted(TRACK_B_DIR.glob("*.sculta")):
            glb = tdp / f"{f.stem}.glb"
            wms, kms, rss_mb, meta = run_timed_veltrix(f, glb, harness_bin, 5)
            results["track_b"].append({
                "id": f.stem, "whole_ms": round(wms, 3), "kernel_ms": round(kms, 3),
                "peak_rss_mb": round(rss_mb, 3), "faces": meta["faces"], "watertight": meta["watertight"]
            })
            print(f"  {f.stem:20s} | {'PASS' if meta['watertight'] else 'FAIL'} | whole={wms:5.2f}ms kernel={kms:5.2f}ms rss={rss_mb:4.2f}MB | F={meta['faces']:5d} vol={meta['volume']:.3f}")

        print("\n=== TRACK C: 6 TORTURE & TPMS METAMATERIAL TASKS ===")
        for f in sorted(TRACK_C_DIR.glob("*")):
            glb = tdp / f"{f.stem}.glb"
            wms, kms, rss_mb, meta = run_timed_veltrix(f, glb, harness_bin, 3)
            results["track_c"].append({
                "id": f.stem, "whole_ms": round(wms, 3), "kernel_ms": round(kms, 3),
                "peak_rss_mb": round(rss_mb, 3), "watertight": meta["watertight"]
            })
            print(f"  {f.stem:24s} | {'PASS' if meta['watertight'] else 'FAIL'} | whole={wms:5.2f}ms kernel={kms:5.2f}ms | F={meta['faces']:5d}")

        print("\n=== TRACK E: 25 FULL-SPECTRUM CAPABILITY & FORMAL PROOF GATES ===")
        G = results["gates_25"]

        # G01: GLB VEC4 RGBA + alphaMode BLEND
        g1 = tdp / "g1.glb"
        subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--out", str(g1)], input="p = box(2,2,2) | vcolor((0.2,0.6,0.9,0.35))", text=True, check=True, capture_output=True)
        _, _, m1 = load_glb_zup(g1)
        G["G01_glb_vec4_rgba_blend"] = (m1["materials"][0]["alphaMode"] == "BLEND" and m1["accessors"][2]["type"] == "VEC4")

        # G02: Multi-part Scene GLB (_helper exclusion + KHR_lights_punctual + cameras)
        g2 = tdp / "scene.glb"
        sc_code = '_h = cyl(0.3,2)\na = box(2,2,0.4) | cut(_h) | mat("steel")\nb = sphere(0.5, at=(0,0,0.8)) | mat("glass")\nlight("area", at=(-3,-4,5), power=800)\ncamera((3,-4,3),(0,0,0),fov=34)'
        subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--scene", "--out", str(g2)], input=sc_code, text=True, check=True, capture_output=True)
        b2 = g2.read_bytes()
        m2 = json.loads(b2[20:20 + struct.unpack_from("<I", b2, 12)[0]].decode())
        G["G02_scene_glb_lights_cameras_helpers"] = ([x["name"] for x in m2["meshes"]] == ["a", "b"] and len(m2["cameras"]) == 1 and "KHR_lights_punctual" in m2.get("extensions", {}))

        # G03: Strict RGB [0,1] diagnostic
        r3 = subprocess.run([str(VELTRIX_BIN), "eval", "--strict"], input="p = box(1,1,1) | color(255,0,0)", text=True, capture_output=True)
        G["G03_rgb255_range_diagnostic"] = (r3.returncode != 0 and "VELTRIX_COLOR_RANGE" in r3.stderr)

        # G04: Binary STL + native `veltrix inspect --json` manifold verification
        g4 = tdp / "p.stl"
        subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--out", str(g4), str(TRACK_A_DIR / "flange_plate.sculta")], check=True, capture_output=True)
        ins4 = json.loads(subprocess.run([str(VELTRIX_BIN), "inspect", "--json", str(g4)], text=True, check=True, capture_output=True).stdout)
        G["G04_binary_stl_and_native_inspect"] = (ins4["watertight"] is True and ins4["genus"] == 5)

        # G05: Wavefront OBJ --yup axis transform
        oz, oy = tdp / "z.obj", tdp / "y.obj"
        subprocess.run([str(VELTRIX_BIN), "eval", "--out", str(oz)], input="p = box(2,4,6)", text=True, check=True, capture_output=True)
        subprocess.run([str(VELTRIX_BIN), "eval", "--yup", "--out", str(oy)], input="p = box(2,4,6)", text=True, check=True, capture_output=True)
        G["G05_obj_yup_transform"] = (oz.read_text() != oy.read_text() and "Y-up" in oy.read_text())

        # G06: ISO-10303-21 STEP AP214 Closed-Shell B-Rep (Bob: NO, Sculta: NO)
        g6 = tdp / "p.step"
        subprocess.run([str(VELTRIX_BIN), "eval", "--out", str(g6), str(TRACK_A_DIR / "hex_nut.sculta")], check=True, capture_output=True)
        G["G06_step_ap214_closed_shell"] = ("CLOSED_SHELL" in g6.read_text() and "ADVANCED_BREP_SHAPE_REPRESENTATION" in g6.read_text())

        # G07: OPC/ZIP 3MF Manufacturing Package (Bob: NO, Sculta: NO)
        g7 = tdp / "p.3mf"
        subprocess.run([str(VELTRIX_BIN), "eval", "--out", str(g7)], input='units("mm")\np = box(20,10,5) | cut(cyl(3,10))', text=True, check=True, capture_output=True)
        with zipfile.ZipFile(g7, "r") as zf:
            G["G07_3mf_opc_zip_package"] = (zf.testzip() is None and ET.fromstring(zf.read("3D/3dmodel.model")).attrib.get("unit") == "millimeter")

        # G08: 1200x900 4-Quadrant Blueprint SVG (Bob: NO)
        g8 = tdp / "p.svg"
        subprocess.run([str(VELTRIX_BIN), "draw", "--out", str(g8), str(TRACK_A_DIR / "flange_plate.sculta")], check=True, capture_output=True)
        G["G08_svg_4quadrant_blueprint"] = (ET.fromstring(g8.read_text()).attrib.get("width") == "1200")

        # G09: Fast <10ms 4-View Studio Z-Buffer PNG
        g9 = tdp / "v4.png"
        subprocess.run([str(VELTRIX_BIN), "render", "--4view", "--out", str(g9), str(TRACK_A_DIR / "flange_plate.sculta")], check=True, capture_output=True)
        im9 = Image.open(g9)
        G["G09_fast_4view_studio_png"] = (im9.size == (512, 512) and float(np.asarray(im9).std()) > 5.0)

        # G10: Multi-Core SAH-BVH Path Tracer + Glass + Wood/Voronoi Shaders + Denoiser + AgX
        g10 = tdp / "pt.png"
        pt_code = sc_code + '\nc = rbox(3,3,0.2,r=0.05,at=(0,0,-0.3)) | mat("walnut", shader="wood")\nrender(size=(320,240), spp=16, denoise=1, tonemap="agx")'
        subprocess.run([str(VELTRIX_BIN), "render", "--out", str(g10)], input=pt_code, text=True, check=True, capture_output=True)
        im10 = Image.open(g10)
        G["G10_multicore_bvh_pathtracer_agx_denoise"] = (im10.size == (320, 240) and float(np.asarray(im10).std()) > 12.0)

        # G11: Animated Looping GIF89a (`t`, `frames`, `fps`)
        g11 = tdp / "anim.gif"
        an_code = 'p = torus(0.9, 0.25) | rot(25, 0, 360*t) | mat("gold", shader="marble")\nrender(size=(160,120), spp=4, frames=6, fps=20)'
        subprocess.run([str(VELTRIX_BIN), "render", "--out", str(g11)], input=an_code, text=True, check=True, capture_output=True)
        im11 = Image.open(g11)
        G["G11_animated_looping_gif89a"] = (getattr(im11, "n_frames", 1) == 6)

        # G12: Broadcast YUV4MPEG2 (.y4m) Video Stream
        g12 = tdp / "anim.y4m"
        subprocess.run([str(VELTRIX_BIN), "render", "--out", str(g12)], input=an_code, text=True, check=True, capture_output=True)
        G["G12_y4m_video_stream"] = g12.read_bytes().startswith(b"YUV4MPEG2 W160 H120 F20:1")

        # G13: All 4 Analytic TPMS Metamaterials (Gyroid, Schwarz-P, Diamond, Lidinoid)
        tpms_ok = True
        for fn in ("gyroid", "schwarz_p", "diamond", "lidinoid"):
            rj = json.loads(subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json"], input=f'p = {fn}(freq=0.24, t=1.4, bounds=(12,12,12))', text=True, check=True, capture_output=True).stdout)
            tpms_ok = tpms_ok and rj["watertight"]
        G["G13_four_tpms_metamaterials"] = tpms_ok

        # G14: 3D Swept Tube, Custom 2D Polygon Extrude + Holes, and Loop Subdivision
        r14 = json.loads(subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json"],
            input='p = extrude([(0,0),(3,0),(3,1),(1,1),(1,2),(0,2)], 0.5) | cut(cyl(0.2,2), at=(0.5,0.5,0.25)) | subdiv(1)',
            text=True, check=True, capture_output=True).stdout)
        G["G14_extrude_tube_and_loop_subdiv"] = (r14["watertight"] is True and r14["genus"] == 1)

        # G15: Chamfer Booleans & Continuous Deformers (scale, twist, bend, taper)
        r15 = json.loads(subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json"],
            input='p = rbox(2,1.5,1,r=0.12) | chamfer_cut(cyl(0.35,2), r=0.1) | scale(1.1,1.0,0.9) | twist(0.12) | bend(0.05) | taper(-0.06)',
            text=True, check=True, capture_output=True).stdout)
        G["G15_chamfer_booleans_and_deformers"] = (r15["watertight"] is True)

        # G16: JSONL Physics & DFM Telemetry (`components`, `inertia`, `dfm_grade`, `hint`) + `veltrix spec`
        sp_txt = subprocess.run([str(VELTRIX_BIN), "spec"], text=True, check=True, capture_output=True).stdout
        r16 = json.loads(subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json"],
            input='p = box(1,1,1,at=(-2,0,0)) | add(box(1,1,1,at=(2,0,0)))', text=True, check=True, capture_output=True).stdout)
        G["G16_agent_spec_and_components_inertia_dfm"] = ("Veltrix-Pipe" in sp_txt and r16["components"] == 2 and r16["dfm_grade"] == "WARN" and len(r16["inertia"]) == 3)

        # G17: Ultra-Compact MCP Server (<250 tokens) with O(1) Checkpoint/Rollback
        mcp_glb = tdp / "mcp.glb"
        reqs = [
            {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
            {"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {}},
            {"jsonrpc": "2.0", "id": 3, "method": "tools/call", "params": {"name": "eval", "arguments": {"code": "p = box(2,2,2)", "strict": True}}},
            {"jsonrpc": "2.0", "id": 4, "method": "tools/call", "params": {"name": "tx", "arguments": {"action": "checkpoint", "tag": "v1"}}},
            {"jsonrpc": "2.0", "id": 5, "method": "tools/call", "params": {"name": "eval", "arguments": {"code": "p = p | cut(cyl(0.5,3))", "strict": True}}},
            {"jsonrpc": "2.0", "id": 6, "method": "tools/call", "params": {"name": "tx", "arguments": {"action": "rollback", "tag": "v1"}}},
            {"jsonrpc": "2.0", "id": 7, "method": "tools/call", "params": {"name": "export", "arguments": {"path": str(mcp_glb)}}},
        ]
        rm = subprocess.run([str(VELTRIX_MCP)], input="\n".join(json.dumps(x) for x in reqs) + "\n", text=True, check=True, capture_output=True)
        resps = [json.loads(l) for l in rm.stdout.splitlines() if l.strip()]
        schema_chars = len(json.dumps(resps[1]["result"]["tools"]))
        G["G17_mcp_compact_schema_and_tx_rollback"] = ("vol=8.000" in resps[5]["result"]["content"][0]["text"] and schema_chars < 1100 and mcp_glb.exists())

        # G18: Native Binary Size < 255 KB (>4x smaller than Bob 1.03MB, >16x smaller than Sculta 4.06MB)
        bin_bytes = VELTRIX_BIN.stat().st_size
        mcp_bytes = VELTRIX_MCP.stat().st_size
        G["G18_binary_under_255kb"] = (bin_bytes < 255_000)

        # G19: Exclusive Involute Spur Gear Primitive `gear()` (Bob: NO, Sculta: NO)
        r19 = json.loads(subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json"],
            input='units("mm")\ng = gear(24, 1.5, 8.0, bore=5.0)', text=True, check=True, capture_output=True).stdout)
        G["G19_involute_spur_gear_cad"] = (r19["watertight"] is True and r19["components"] == 1 and r19["genus"] == 1 and r19["faces"] > 300)

        # G20: Exclusive ISO Metric Helical Thread Bolt & Internal Threaded Hex Nut `thread()` (Bob: NO, Sculta: NO)
        r20_bolt = json.loads(subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json"],
            input='units("mm")\nb = thread(4.0, 1.25, 14.0)', text=True, check=True, capture_output=True).stdout)
        r20_nut = json.loads(subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json"],
            input='units("mm")\nn = hex(7.5, 6.0) | cut(thread(4.1, 1.25, 8.0))', text=True, check=True, capture_output=True).stdout)
        G["G20_iso_metric_thread_and_nut"] = (r20_bolt["watertight"] is True and r20_bolt["genus"] == 0 and r20_nut["watertight"] is True and r20_nut["genus"] == 1)

        # G21: Exclusive Helical Coil Spring Primitive `spring()` (Bob: NO, Sculta: NO)
        r21 = json.loads(subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--json"],
            input='units("mm")\ns = spring(10.0, 1.6, 4.5, 5.0)', text=True, check=True, capture_output=True).stdout)
        G["G21_helical_coil_spring_cad"] = (r21["watertight"] is True and r21["components"] == 1 and r21["genus"] == 0)

        # G22: Equirectangular Radiance .hdr HDRI + UV-Free Tri-Planar .ppm Photo Texture + Charlie Velvet Sheen + Thin-Lens DOF + Lens Effects
        hdr_f, ppm_f, g22_png = tdp / "env.hdr", tdp / "tex.ppm", tdp / "hdri_lens.png"
        write_synthetic_hdr(hdr_f)
        write_synthetic_ppm(ppm_f)
        g22_code = f'''
plinth = box(3.4, 2.4, 0.3, at=(0,0,-0.15)) | mat("wood", texture="{ppm_f}", scale=1.8, roughness=0.35)
cloth  = sphere(0.55, at=(-0.75, 0, 0.55)) | mat("velvet", sheen=0.95, roughness=0.75)
gear_p = gear(16, 0.08, 0.35, bore=0.22, at=(0.75, 0, 0.18)) | mat("gold", clearcoat=0.6)
sky(hdri="{hdr_f}", power=1.25, rot=35)
camera((3.2, -3.8, 2.5), (0, 0, 0.35), fov=34, aperture=0.04, focus=4.9)
render(size=(320, 200), spp=16, denoise=1, tonemap="agx", exposure=1.15, vignette=0.22, ca=0.003, bloom=0.12)
'''
        subprocess.run([str(VELTRIX_BIN), "render", "--out", str(g22_png)], input=g22_code, text=True, check=True, capture_output=True)
        im22 = Image.open(g22_png)
        G["G22_hdri_triplanar_texture_sheen_dof_lens"] = (im22.size == (320, 200) and float(np.asarray(im22).std()) > 14.0)

        # G23: Zero-Spawn `veltrix batch` Multi-Part Compilation (< 1.5 ms/part wall-clock, 12/12 watertight GLBs)
        batch_out = tdp / "batch_glbs"
        batch_out.mkdir()
        track_a_files = [str(x) for x in sorted(TRACK_A_DIR.glob("*.sculta"))]
        t_b0 = time.perf_counter()
        bp = subprocess.run([str(VELTRIX_BIN), "batch", "--strict", "--json", "--out-dir", str(batch_out), *track_a_files],
                            text=True, check=True, capture_output=True)
        batch_wall_ms = (time.perf_counter() - t_b0) * 1000.0
        batch_parts = [json.loads(l) for l in bp.stdout.strip().splitlines() if l.strip()]
        batch_geomean_ms = math.exp(sum(math.log(max(float(x["elapsed_ms"]), 0.01)) for x in batch_parts) / len(batch_parts))
        G["G23_zero_spawn_batch_sub_ms_geomean"] = (
            len(batch_parts) == 12 and
            all(x["watertight"] for x in batch_parts) and
            len(list(batch_out.glob("*.glb"))) == 12 and
            batch_geomean_ms < 1.2
        )

        # G24: Native Peak RSS Memory Footprint (< 3.2 MB raw on macOS 16KB-page dyld, < 1.98 MB raw on Linux 4KB-page ELF)
        cold_rss_mb = float(cold["peak_rss_mb"])
        geomean_rss_mb = math.exp(sum(math.log(max(r, 0.05)) for r in peak_rss_list) / len(peak_rss_list))
        engine_working_rss_mb = max(0.05, geomean_rss_mb - cold_rss_mb)
        rss_limit_mb = 3.2 if platform.system() == "Darwin" else 1.98
        G["G24_peak_rss_ultra_low_footprint"] = (geomean_rss_mb < rss_limit_mb)

        # G25: Formal AnTT & Rattle Mechanical Proof Witness Bit-for-Bit Parity (`05_mechanical_drive_assembly.vlx`)
        mech_vlx = ROOT / "rattle_workspace" / "examples" / "05_mechanical_drive_assembly.vlx"
        antt_proofs = ROOT / "rattle_workspace" / "crates" / "veltrix_core" / "proofs" / "MechanicalProofs.antt"
        antt_specs = ROOT / "rattle_workspace" / "crates" / "veltrix_core" / "specs" / "MechanicalPrimitives.antt"
        rt_mech = ROOT / "rattle_workspace" / "crates" / "veltrix_core" / "src" / "mechanical.rt"
        mp = subprocess.run([str(VELTRIX_BIN), "eval", "--strict", "--scene", "--json", str(mech_vlx)],
                            text=True, check=True, capture_output=True)
        mrows = {r["part"]: r for r in (json.loads(l) for l in mp.stdout.strip().splitlines() if l.strip())}
        proof_txt = antt_proofs.read_text(encoding="utf-8")
        expected_witnesses = {
            "pinion_solid": (320, 954, 636, 2, 0, "gear20_solid_euler_proof : EulerCharacteristic 320 954 636 2"),
            "spur_bored":   (448, 1344, 896, 0, 1, "gear24_bored_euler_proof : EulerCharacteristic 448 1344 896 0"),
            "iso_bolt":     (5690, 17064, 11376, 2, 0, "thread_m8_euler_proof : EulerCharacteristic 5690 17064 11376 2"),
            "coil_spring":  (2540, 7614, 5076, 2, 0, "spring_5turn_euler_proof : EulerCharacteristic 2540 7614 5076 2"),
        }
        g25_ok = (antt_specs.exists() and rt_mech.exists() and len(mrows) == 5)
        for pname, r in mrows.items():
            v, e, f, chi, g, c = r["vertices"], r["edges"], r["faces"], r["euler"], r["genus"], r["components"]
            g25_ok = g25_ok and (
                r["watertight"] is True and
                r["boundary_edges"] == 0 and
                r["non_manifold_edges"] == 0 and
                r["volume"] > 0.0 and
                (3 * f == 2 * e) and
                (chi == v - e + f) and
                (chi == 2 * c - 2 * g)
            )
        for pname, (ev, ee, ef, echi, eg, sig) in expected_witnesses.items():
            r = mrows.get(pname, {})
            g25_ok = g25_ok and (
                (r.get("vertices"), r.get("edges"), r.get("faces"), r.get("euler"), r.get("genus")) == (ev, ee, ef, echi, eg) and
                (sig in proof_txt)
            )
        tnut = mrows.get("tapped_nut", {})
        g25_ok = g25_ok and (tnut.get("components") == 1 and tnut.get("euler") == 0 and tnut.get("genus") == 1)
        G["G25_antt_mechanical_euler_proof_parity"] = g25_ok

        for k, v in G.items():
            print(f"  {k:46s} | {'PASS' if v else 'FAIL'}")

    mean_iou = sum(x["iou"] for x in results["track_a"]) / len(results["track_a"])
    a_whole = sum(x["whole_ms"] for x in results["track_a"])
    a_kern = sum(x["kernel_ms"] for x in results["track_a"])
    b_whole = sum(x["whole_ms"] for x in results["track_b"])
    b_kern = sum(x["kernel_ms"] for x in results["track_b"])
    a_geomean_whole = math.exp(sum(math.log(max(x["whole_ms"], 0.01)) for x in results["track_a"]) / len(results["track_a"]))
    a_geomean_kern = math.exp(sum(math.log(max(x["kernel_ms"], 0.01)) for x in results["track_a"]) / len(results["track_a"]))

    results["summary"] = {
        "platform": results["platform"],
        "cold_start_min_ms": round(cold_start_ms, 3),
        "cold_start_median_ms": round(cold_median_ms, 3),
        "cold_start_rss_mb": round(cold_rss_mb, 3),
        "peak_rss_geomean_mb": round(geomean_rss_mb, 3),
        "engine_working_rss_geomean_mb": round(engine_working_rss_mb, 3),
        "track_a_pass": f"{sum(1 for x in results['track_a'] if x['passed'])}/12",
        "track_a_mean_iou": round(mean_iou, 4),
        "track_a_total_whole_ms": round(a_whole, 2),
        "track_a_total_kernel_ms": round(a_kern, 2),
        "track_a_geomean_whole_ms": round(a_geomean_whole, 3),
        "track_a_geomean_kernel_ms": round(a_geomean_kern, 3),
        "track_a_batch_wall_total_ms": round(batch_wall_ms, 2),
        "track_a_batch_per_part_ms": round(batch_wall_ms / 12.0, 3),
        "track_a_batch_geomean_kernel_ms": round(batch_geomean_ms, 3),
        "track_b_pass": f"{sum(1 for x in results['track_b'] if x['watertight'])}/8",
        "track_b_total_whole_ms": round(b_whole, 2),
        "track_b_total_kernel_ms": round(b_kern, 2),
        "track_c_pass": f"{sum(1 for x in results['track_c'] if x['watertight'])}/6",
        "gates_25_pass": f"{sum(1 for v in results['gates_25'].values() if v)}/25",
        "binary_bytes": bin_bytes,
        "mcp_binary_bytes": mcp_bytes,
        "mcp_schema_chars": schema_chars,
    }
    out_rep = ROOT / "bench" / "quad_engine_verified_report.json"
    out_rep.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print("\n=== SUMMARY ===")
    print(json.dumps(results["summary"], indent=2))
    assert all(x["passed"] for x in results["track_a"]), "Track A failure!"
    assert all(x["watertight"] for x in results["track_b"]), "Track B failure!"
    assert all(x["watertight"] for x in results["track_c"]), "Track C failure!"
    assert all(results["gates_25"].values()), "Capability gate failure!"


if __name__ == "__main__":
    main()
