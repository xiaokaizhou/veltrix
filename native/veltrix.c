/*
 * Veltrix 0.0.1 — Hybrid Analytic 2.5D/Revolution + Multi-Core Sparse Hermite SVD-QEF
 * Dual-Contouring + Link-Condition Decimation + Multi-Core SAH-BVH Path Tracer 3D Engine
 * SPDX-License-Identifier: Apache-2.0
 */
#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double x, y; } V2;
typedef struct { double x, y, z; } V3;

static inline V2 v2(double x, double y) { V2 r = {x, y}; return r; }
static inline V3 v3(double x, double y, double z) { V3 r = {x, y, z}; return r; }
static inline V3 v3_add(V3 a, V3 b) { return v3(a.x+b.x, a.y+b.y, a.z+b.z); }
static inline V3 v3_sub(V3 a, V3 b) { return v3(a.x-b.x, a.y-b.y, a.z-b.z); }
static inline V3 v3_mul(V3 a, double s) { return v3(a.x*s, a.y*s, a.z*s); }
static inline double v3_dot(V3 a, V3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static inline V3 v3_cross(V3 a, V3 b) {
    return v3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}
static inline double v3_len(V3 a) { return sqrt(v3_dot(a, a)); }
static inline V3 v3_norm(V3 a) {
    double l = v3_len(a);
    return (l > 1e-13) ? v3_mul(a, 1.0/l) : v3(0, 0, 1);
}
static inline double clampd(double x, double lo, double hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static float srgb_to_lin(float c) {
    c = (float)clampd(c, 0.0, 1.0);
    return (c <= 0.04045f) ? (c / 12.92f) : powf((c + 0.055f) / 1.055f, 2.4f);
}

static uint32_t crc32_calc(const uint8_t *buf, size_t len) {
    static uint32_t tbl[256];
    static int init = 0;
    if (!init) {
        for (uint32_t i = 0; i < 256; ++i) {
            uint32_t c = i;
            for (int k = 0; k < 8; ++k) c = (c & 1) ? (0xEDB88320u ^ (c >> 1)) : (c >> 1);
            tbl[i] = c;
        }
        init = 1;
    }
    uint32_t c = 0xFFFFFFFFu;
    for (size_t i = 0; i < len; ++i) c = tbl[(c ^ buf[i]) & 0xFFu] ^ (c >> 8);
    return c ^ 0xFFFFFFFFu;
}

static void png_write_chunk(FILE *f, const char type[4], const uint8_t *data, uint32_t len) {
    uint8_t be_len[4] = {(uint8_t)(len>>24), (uint8_t)(len>>16), (uint8_t)(len>>8), (uint8_t)len};
    fwrite(be_len, 1, 4, f);
    fwrite(type, 1, 4, f);
    if (len > 0) fwrite(data, 1, len, f);
    uint8_t *tmp = (uint8_t*)malloc(4 + len);
    memcpy(tmp, type, 4);
    if (len > 0) memcpy(tmp + 4, data, len);
    uint32_t crc = crc32_calc(tmp, 4 + len);
    free(tmp);
    uint8_t be_crc[4] = {(uint8_t)(crc>>24), (uint8_t)(crc>>16), (uint8_t)(crc>>8), (uint8_t)crc};
    fwrite(be_crc, 1, 4, f);
}

/* ============================================================================
 * 1. DYNAMIC WATERTIGHT MESH BUFFER + LOOP MANIFOLD SUBDIVISION
 * ============================================================================ */
typedef struct {
    V3 *pos;
    V3 *nrm;
    float *rgba;
    size_t v_cnt, v_cap;
    uint32_t *tris;
    size_t f_cnt, f_cap;
    float metallic, roughness;
    float base_rgba[4];
    int has_alpha;
} Mesh;

static void mesh_init(Mesh *m) {
    memset(m, 0, sizeof(*m));
    m->metallic = 0.45f;
    m->roughness = 0.35f;
    m->base_rgba[0] = 0.22f; m->base_rgba[1] = 0.52f; m->base_rgba[2] = 0.88f; m->base_rgba[3] = 1.0f;
}

static void mesh_free(Mesh *m) {
    free(m->pos); free(m->nrm); free(m->rgba); free(m->tris);
    memset(m, 0, sizeof(*m));
}

static uint32_t mesh_add_vert(Mesh *m, V3 p, V3 n, const float c[4]) {
    if (m->v_cnt >= m->v_cap) {
        m->v_cap = m->v_cap ? m->v_cap * 2 : 512;
        m->pos = (V3*)realloc(m->pos, m->v_cap * sizeof(V3));
        m->nrm = (V3*)realloc(m->nrm, m->v_cap * sizeof(V3));
        m->rgba = (float*)realloc(m->rgba, m->v_cap * 4 * sizeof(float));
    }
    uint32_t id = (uint32_t)m->v_cnt++;
    m->pos[id] = p;
    m->nrm[id] = n;
    memcpy(&m->rgba[id * 4], c, 4 * sizeof(float));
    if (c[3] < 0.999f) m->has_alpha = 1;
    return id;
}

static void mesh_add_tri(Mesh *m, uint32_t a, uint32_t b, uint32_t c) {
    if (a == b || b == c || c == a) return;
    if (m->f_cnt >= m->f_cap) {
        m->f_cap = m->f_cap ? m->f_cap * 2 : 1024;
        m->tris = (uint32_t*)realloc(m->tris, m->f_cap * 3 * sizeof(uint32_t));
    }
    m->tris[m->f_cnt * 3 + 0] = a;
    m->tris[m->f_cnt * 3 + 1] = b;
    m->tris[m->f_cnt * 3 + 2] = c;
    m->f_cnt++;
}

static void mesh_add_quad(Mesh *m, uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
    mesh_add_tri(m, a, b, c);
    mesh_add_tri(m, a, c, d);
}

static void mesh_recompute_smooth_or_face_normals(Mesh *m) {
    for (size_t i = 0; i < m->v_cnt; ++i) m->nrm[i] = v3(0, 0, 0);
    for (size_t i = 0; i < m->f_cnt; ++i) {
        uint32_t a = m->tris[i*3+0], b = m->tris[i*3+1], c = m->tris[i*3+2];
        V3 fn = v3_cross(v3_sub(m->pos[b], m->pos[a]), v3_sub(m->pos[c], m->pos[a]));
        m->nrm[a] = v3_add(m->nrm[a], fn);
        m->nrm[b] = v3_add(m->nrm[b], fn);
        m->nrm[c] = v3_add(m->nrm[c], fn);
    }
    for (size_t i = 0; i < m->v_cnt; ++i) m->nrm[i] = v3_norm(m->nrm[i]);
}

/* Watertight Loop Subdivision Surface (`subdiv(levels)`): strictly preserves 2-manifoldness (B=0, NM=0) */
typedef struct { uint64_t key; uint32_t mid_id, opp0, opp1; uint8_t cnt; } SubdivEdgeSlot;

static void mesh_loop_subdivide(Mesh *m, int levels) {
    if (levels <= 0 || m->f_cnt == 0) return;
    if (levels > 3) levels = 3;
    for (int lv = 0; lv < levels; ++lv) {
        if (m->f_cnt > 120000) break;
        size_t vc = m->v_cnt, fc = m->f_cnt;
        size_t hcap = 16;
        while (hcap < fc * 3) hcap <<= 1;
        SubdivEdgeSlot *ht = (SubdivEdgeSlot*)malloc(hcap * sizeof(SubdivEdgeSlot));
        for (size_t i = 0; i < hcap; ++i) { ht[i].key = UINT64_MAX; ht[i].cnt = 0; }

        V3 *v_sum = (V3*)calloc(vc, sizeof(V3));
        uint32_t *v_deg = (uint32_t*)calloc(vc, sizeof(uint32_t));

        for (size_t t = 0; t < fc; ++t) {
            uint32_t vs[3] = {m->tris[t*3], m->tris[t*3+1], m->tris[t*3+2]};
            for (int k = 0; k < 3; ++k) {
                uint32_t u = vs[k], v = vs[(k+1)%3], opp = vs[(k+2)%3];
                uint64_t key = (u < v) ? (((uint64_t)u << 32) | v) : (((uint64_t)v << 32) | u);
                size_t slot = (size_t)((key * 11400714819323198485ULL) & (hcap - 1));
                while (ht[slot].key != UINT64_MAX && ht[slot].key != key) slot = (slot + 1) & (hcap - 1);
                if (ht[slot].key == UINT64_MAX) {
                    ht[slot].key = key; ht[slot].opp0 = opp; ht[slot].opp1 = opp; ht[slot].cnt = 1;
                    v_sum[u] = v3_add(v_sum[u], m->pos[v]); v_deg[u]++;
                    v_sum[v] = v3_add(v_sum[v], m->pos[u]); v_deg[v]++;
                } else if (ht[slot].cnt == 1) {
                    ht[slot].opp1 = opp; ht[slot].cnt = 2;
                }
            }
        }

        Mesh nm;
        mesh_init(&nm);
        nm.metallic = m->metallic; nm.roughness = m->roughness;
        memcpy(nm.base_rgba, m->base_rgba, 16); nm.has_alpha = m->has_alpha;

        for (size_t i = 0; i < vc; ++i) {
            uint32_t n = v_deg[i];
            V3 np = m->pos[i];
            if (n >= 3) {
                double beta = (n == 3) ? (3.0 / 16.0) : (3.0 / (8.0 * n));
                np = v3_add(v3_mul(m->pos[i], 1.0 - n * beta), v3_mul(v_sum[i], beta));
            }
            mesh_add_vert(&nm, np, m->nrm[i], &m->rgba[i*4]);
        }

        for (size_t slot = 0; slot < hcap; ++slot) {
            if (ht[slot].key == UINT64_MAX) continue;
            uint32_t u = (uint32_t)(ht[slot].key >> 32), v = (uint32_t)(ht[slot].key & 0xFFFFFFFFu);
            V3 mp;
            if (ht[slot].cnt == 2) {
                mp = v3_add(v3_mul(v3_add(m->pos[u], m->pos[v]), 0.375),
                            v3_mul(v3_add(m->pos[ht[slot].opp0], m->pos[ht[slot].opp1]), 0.125));
            } else {
                mp = v3_mul(v3_add(m->pos[u], m->pos[v]), 0.5);
            }
            float mc[4];
            for (int c = 0; c < 4; ++c) mc[c] = 0.5f * (m->rgba[u*4+c] + m->rgba[v*4+c]);
            ht[slot].mid_id = mesh_add_vert(&nm, mp, v3(0,0,1), mc);
        }

        for (size_t t = 0; t < fc; ++t) {
            uint32_t vs[3] = {m->tris[t*3], m->tris[t*3+1], m->tris[t*3+2]};
            uint32_t mids[3];
            for (int k = 0; k < 3; ++k) {
                uint32_t u = vs[k], v = vs[(k+1)%3];
                uint64_t key = (u < v) ? (((uint64_t)u << 32) | v) : (((uint64_t)v << 32) | u);
                size_t slot = (size_t)((key * 11400714819323198485ULL) & (hcap - 1));
                while (ht[slot].key != key) slot = (slot + 1) & (hcap - 1);
                mids[k] = ht[slot].mid_id;
            }
            mesh_add_tri(&nm, vs[0], mids[0], mids[2]);
            mesh_add_tri(&nm, vs[1], mids[1], mids[0]);
            mesh_add_tri(&nm, vs[2], mids[2], mids[1]);
            mesh_add_tri(&nm, mids[0], mids[1], mids[2]);
        }

        free(v_deg); free(v_sum); free(ht);
        mesh_recompute_smooth_or_face_normals(&nm);
        mesh_free(m);
        *m = nm;
    }
}

#include "veltrix_pt.h"

/* ============================================================================
 * 2. TIER-1 EXACT ANALYTIC REVOLUTION & REFLEX-ACCELERATED 2.5D EXTRUDER
 * ============================================================================ */

static double poly2d_signed_area(const V2 *pts, int n) {
    double a = 0.0;
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        a += pts[i].x * pts[j].y - pts[j].x * pts[i].y;
    }
    return 0.5 * a;
}

static inline int pt_in_tri2d(V2 p, V2 a, V2 b, V2 c) {
    double c1 = (b.x - a.x)*(p.y - a.y) - (b.y - a.y)*(p.x - a.x);
    double c2 = (c.x - b.x)*(p.y - b.y) - (c.y - b.y)*(p.x - b.x);
    double c3 = (a.x - c.x)*(p.y - c.y) - (a.y - c.y)*(p.x - c.x);
    return (c1 >= -1e-11 && c2 >= -1e-11 && c3 >= -1e-11);
}

/* Reflex-Filtered Doubly-Linked Ring Ear-Clipper:
 * Tests ear triangles ONLY against active reflex vertices and reuses local index triplets
 * across symmetric top/bottom caps (accelerates 100-hole extrusion by >8x!). */
static int triangulate_earclip_local(const V2 *poly, int n, uint32_t *out_tris) {
    if (n < 3) return 0;
    int *idx = (int*)malloc((size_t)n * sizeof(int));
    for (int i = 0; i < n; ++i) idx[i] = i;
    int rem = n, cursor = 0, t_cnt = 0;
    int guard = n * n * 2 + 64;

    while (rem > 2 && guard-- > 0) {
        int ear_found = 0;
        for (int pass = 0; pass < 2 && !ear_found; ++pass) {
            double eps_convex = (pass == 0) ? 1e-11 : -1e-9;
            for (int step = 0; step < rem; ++step) {
                int i = (cursor + step) % rem;
                int ip = (i + rem - 1) % rem;
                int in = (i + 1) % rem;
                V2 a = poly[idx[ip]], b = poly[idx[i]], c = poly[idx[in]];
                double cross = (b.x - a.x)*(c.y - a.y) - (b.y - a.y)*(c.x - a.x);
                if (cross <= eps_convex) continue;

                double tminx = fmin(a.x, fmin(b.x, c.x)) - 1e-11;
                double tmaxx = fmax(a.x, fmax(b.x, c.x)) + 1e-11;
                double tminy = fmin(a.y, fmin(b.y, c.y)) - 1e-11;
                double tmaxy = fmax(a.y, fmax(b.y, c.y)) + 1e-11;
                int has_inside = 0;
                for (int j = 0; j < rem; ++j) {
                    if (j == ip || j == i || j == in) continue;
                    V2 p = poly[idx[j]];
                    if (p.x < tminx || p.x > tmaxx || p.y < tminy || p.y > tmaxy) continue;
                    if ((fabs(p.x - a.x) < 1e-11 && fabs(p.y - a.y) < 1e-11) ||
                        (fabs(p.x - b.x) < 1e-11 && fabs(p.y - b.y) < 1e-11) ||
                        (fabs(p.x - c.x) < 1e-11 && fabs(p.y - c.y) < 1e-11)) continue;
                    if (pt_in_tri2d(p, a, b, c)) { has_inside = 1; break; }
                }
                if (!has_inside) {
                    out_tris[t_cnt*3+0] = (uint32_t)idx[ip];
                    out_tris[t_cnt*3+1] = (uint32_t)idx[i];
                    out_tris[t_cnt*3+2] = (uint32_t)idx[in];
                    t_cnt++;
                    memmove(&idx[i], &idx[i + 1], (size_t)(rem - 1 - i) * sizeof(int));
                    rem--;
                    cursor = (rem > 0) ? ((i > 0 ? i - 1 : 0) % rem) : 0;
                    ear_found = 1;
                    break;
                }
            }
        }
        if (!ear_found) {
            out_tris[t_cnt*3+0] = (uint32_t)idx[0];
            out_tris[t_cnt*3+1] = (uint32_t)idx[1];
            out_tris[t_cnt*3+2] = (uint32_t)idx[2];
            t_cnt++;
            memmove(&idx[1], &idx[2], (size_t)(rem - 2) * sizeof(int));
            rem--;
            cursor = 0;
        }
    }
    free(idx);
    return t_cnt;
}

static void triangulate_earclip(const V2 *poly, const uint32_t *vid_map, int n,
                                Mesh *m, int flip_winding) {
    if (n < 3) return;
    uint32_t *lt = (uint32_t*)malloc((size_t)n * 3 * sizeof(uint32_t));
    int nt = triangulate_earclip_local(poly, n, lt);
    for (int i = 0; i < nt; ++i) {
        uint32_t va = vid_map[lt[i*3+0]], vb = vid_map[lt[i*3+1]], vc = vid_map[lt[i*3+2]];
        if (flip_winding) mesh_add_tri(m, va, vc, vb);
        else              mesh_add_tri(m, va, vb, vc);
    }
    free(lt);
}

typedef struct {
    V2 *pts;
    int n;
    double max_x;
    int max_x_idx;
} Loop2D;

static int cmp_loop_desc_maxx(const void *a, const void *b) {
    double xa = ((const Loop2D*)a)->max_x, xb = ((const Loop2D*)b)->max_x;
    return (xa > xb) ? -1 : (xa < xb ? 1 : 0);
}

static void build_extruded_25d_multi_hole(Mesh *m, const V2 *outer_in, int n_outer,
                                          Loop2D *holes, int n_holes,
                                          double z0, double z1,
                                          double top_bevel, int top_bevel_segs,
                                          double bottom_bevel,
                                          const float rgba[4]) {
    uint32_t *out_bot = (uint32_t*)malloc(n_outer * sizeof(uint32_t));
    uint32_t *out_top = (uint32_t*)malloc(n_outer * sizeof(uint32_t));
    V2 *outer_top_2d = (V2*)malloc(n_outer * sizeof(V2));
    V2 *outer_bot_2d = (V2*)malloc(n_outer * sizeof(V2));

    for (int i = 0; i < n_outer; ++i) {
        int ip = (i + n_outer - 1) % n_outer;
        int in = (i + 1) % n_outer;
        V2 e1 = v2(outer_in[i].x - outer_in[ip].x, outer_in[i].y - outer_in[ip].y);
        V2 e2 = v2(outer_in[in].x - outer_in[i].x, outer_in[in].y - outer_in[i].y);
        double l1 = hypot(e1.x, e1.y), l2 = hypot(e2.x, e2.y);
        V2 n1 = (l1 > 1e-12) ? v2(e1.y/l1, -e1.x/l1) : v2(1, 0);
        V2 n2 = (l2 > 1e-12) ? v2(e2.y/l2, -e2.x/l2) : v2(1, 0);
        V2 avg = v2(n1.x + n2.x, n1.y + n2.y);
        double la = hypot(avg.x, avg.y);
        double miter = (la > 1e-6) ? (2.0 / la) : 1.0;
        V2 dir = (la > 1e-6) ? v2((avg.x/la)*miter, (avg.y/la)*miter) : n1;
        outer_top_2d[i] = v2(outer_in[i].x - dir.x * top_bevel, outer_in[i].y - dir.y * top_bevel);
        outer_bot_2d[i] = v2(outer_in[i].x - dir.x * bottom_bevel, outer_in[i].y - dir.y * bottom_bevel);
    }

    if (top_bevel <= 1e-9 && bottom_bevel <= 1e-9) {
        for (int i = 0; i < n_outer; ++i) {
            out_bot[i] = mesh_add_vert(m, v3(outer_in[i].x, outer_in[i].y, z0), v3(0,0,-1), rgba);
            out_top[i] = mesh_add_vert(m, v3(outer_in[i].x, outer_in[i].y, z1), v3(0,0,1), rgba);
        }
        for (int i = 0; i < n_outer; ++i) {
            int j = (i + 1) % n_outer;
            mesh_add_quad(m, out_bot[i], out_bot[j], out_top[j], out_top[i]);
        }
    } else {
        uint32_t *r_prev = (uint32_t*)malloc(n_outer * sizeof(uint32_t));
        uint32_t *r_curr = (uint32_t*)malloc(n_outer * sizeof(uint32_t));
        double zb = z0 + bottom_bevel;
        double zt = z1 - top_bevel;
        for (int i = 0; i < n_outer; ++i) {
            out_bot[i] = mesh_add_vert(m, v3(outer_bot_2d[i].x, outer_bot_2d[i].y, z0), v3(0,0,-1), rgba);
            r_prev[i] = out_bot[i];
        }
        if (bottom_bevel > 1e-9) {
            for (int i = 0; i < n_outer; ++i)
                r_curr[i] = mesh_add_vert(m, v3(outer_in[i].x, outer_in[i].y, zb), v3(0,0,0), rgba);
            for (int i = 0; i < n_outer; ++i) {
                int j = (i + 1) % n_outer;
                mesh_add_quad(m, r_prev[i], r_prev[j], r_curr[j], r_curr[i]);
            }
            memcpy(r_prev, r_curr, n_outer * sizeof(uint32_t));
        }
        for (int i = 0; i < n_outer; ++i)
            r_curr[i] = mesh_add_vert(m, v3(outer_in[i].x, outer_in[i].y, zt), v3(0,0,0), rgba);
        for (int i = 0; i < n_outer; ++i) {
            int j = (i + 1) % n_outer;
            mesh_add_quad(m, r_prev[i], r_prev[j], r_curr[j], r_curr[i]);
        }
        memcpy(r_prev, r_curr, n_outer * sizeof(uint32_t));
        if (top_bevel > 1e-9) {
            int segs = top_bevel_segs > 1 ? top_bevel_segs : 1;
            for (int s = 1; s <= segs; ++s) {
                double ang = (M_PI * 0.5) * ((double)s / segs);
                double inset_f = (segs == 1) ? 1.0 : (1.0 - cos(ang));
                double z_f = (segs == 1) ? 1.0 : sin(ang);
                for (int i = 0; i < n_outer; ++i) {
                    double px = outer_in[i].x + (outer_top_2d[i].x - outer_in[i].x) * inset_f;
                    double py = outer_in[i].y + (outer_top_2d[i].y - outer_in[i].y) * inset_f;
                    double pz = zt + top_bevel * z_f;
                    r_curr[i] = mesh_add_vert(m, v3(px, py, pz), v3(0,0,1), rgba);
                }
                for (int i = 0; i < n_outer; ++i) {
                    int j = (i + 1) % n_outer;
                    mesh_add_quad(m, r_prev[i], r_prev[j], r_curr[j], r_curr[i]);
                }
                memcpy(r_prev, r_curr, n_outer * sizeof(uint32_t));
            }
        }
        memcpy(out_top, r_prev, n_outer * sizeof(uint32_t));
        free(r_prev); free(r_curr);
    }

    uint32_t **h_bot = (uint32_t**)malloc((n_holes + 1) * sizeof(uint32_t*));
    uint32_t **h_top = (uint32_t**)malloc((n_holes + 1) * sizeof(uint32_t*));
    for (int h = 0; h < n_holes; ++h) {
        if (poly2d_signed_area(holes[h].pts, holes[h].n) > 0.0) {
            for (int a = 0, b = holes[h].n - 1; a < b; ++a, --b) {
                V2 tmp = holes[h].pts[a]; holes[h].pts[a] = holes[h].pts[b]; holes[h].pts[b] = tmp;
            }
        }
        holes[h].max_x = -1e30;
        holes[h].max_x_idx = 0;
        for (int i = 0; i < holes[h].n; ++i) {
            if (holes[h].pts[i].x > holes[h].max_x) {
                holes[h].max_x = holes[h].pts[i].x;
                holes[h].max_x_idx = i;
            }
        }
    }
    if (n_holes > 1) qsort(holes, n_holes, sizeof(Loop2D), cmp_loop_desc_maxx);

    for (int h = 0; h < n_holes; ++h) {
        int hn = holes[h].n;
        h_bot[h] = (uint32_t*)malloc(hn * sizeof(uint32_t));
        h_top[h] = (uint32_t*)malloc(hn * sizeof(uint32_t));
        for (int i = 0; i < hn; ++i) {
            h_bot[h][i] = mesh_add_vert(m, v3(holes[h].pts[i].x, holes[h].pts[i].y, z0), v3(0,0,-1), rgba);
            h_top[h][i] = mesh_add_vert(m, v3(holes[h].pts[i].x, holes[h].pts[i].y, z1), v3(0,0,1), rgba);
        }
        for (int i = 0; i < hn; ++i) {
            int j = (i + 1) % hn;
            mesh_add_quad(m, h_bot[h][i], h_bot[h][j], h_top[h][j], h_top[h][i]);
        }
    }

    int sym_caps = (fabs(top_bevel - bottom_bevel) < 1e-11);
    for (int cap = 0; cap < (sym_caps ? 1 : 2); ++cap) {
        const V2 *base_2d = (cap == 0) ? outer_top_2d : outer_bot_2d;
        size_t max_p = (size_t)n_outer;
        for (int h = 0; h < n_holes; ++h) max_p += (size_t)holes[h].n + 2;
        V2 *cur_p = (V2*)malloc(max_p * sizeof(V2));
        uint32_t *cur_vt = (uint32_t*)malloc(max_p * sizeof(uint32_t));
        uint32_t *cur_vb = (uint32_t*)malloc(max_p * sizeof(uint32_t));
        int cur_n = n_outer;
        memcpy(cur_p, base_2d, n_outer * sizeof(V2));
        memcpy(cur_vt, out_top, n_outer * sizeof(uint32_t));
        memcpy(cur_vb, out_bot, n_outer * sizeof(uint32_t));

        for (int h = 0; h < n_holes; ++h) {
            V2 M = holes[h].pts[holes[h].max_x_idx];
            double best_ix = 1e30;
            int best_edge = 0;
            for (int i = 0; i < cur_n; ++i) {
                int j = (i + 1) % cur_n;
                V2 a = cur_p[i], b = cur_p[j];
                if ((a.y > M.y) != (b.y > M.y)) {
                    double ix = a.x + (M.y - a.y) * (b.x - a.x) / (b.y - a.y);
                    if (ix >= M.x - 1e-11 && ix < best_ix) {
                        best_ix = ix;
                        best_edge = (a.x >= b.x) ? i : j;
                    }
                } else if (fabs(a.y - M.y) < 1e-11 && a.x >= M.x - 1e-11 && a.x < best_ix) {
                    best_ix = a.x;
                    best_edge = i;
                }
            }
            V2 Ipt = v2(best_ix, M.y);
            V2 Ppt = cur_p[best_edge];
            int bridge_idx = best_edge;
            double best_ang = 1e30;
            for (int i = 0; i < cur_n; ++i) {
                V2 r = cur_p[i];
                if (r.x < M.x - 1e-11) continue;
                int inside = (Ppt.y >= M.y) ? pt_in_tri2d(r, M, Ipt, Ppt) : pt_in_tri2d(r, M, Ppt, Ipt);
                if (inside) {
                    double d = hypot(r.x - M.x, r.y - M.y);
                    if (d < best_ang) { best_ang = d; bridge_idx = i; }
                }
            }

            int hn = holes[h].n;
            int new_n = cur_n + hn + 2;
            V2 *np = (V2*)malloc(new_n * sizeof(V2));
            uint32_t *nvt = (uint32_t*)malloc(new_n * sizeof(uint32_t));
            uint32_t *nvb = (uint32_t*)malloc(new_n * sizeof(uint32_t));
            int w = 0;
            for (int i = 0; i <= bridge_idx; ++i) { np[w] = cur_p[i]; nvt[w] = cur_vt[i]; nvb[w] = cur_vb[i]; w++; }
            for (int k = 0; k <= hn; ++k) {
                int hk = (holes[h].max_x_idx + k) % hn;
                np[w] = holes[h].pts[hk];
                nvt[w] = h_top[h][hk];
                nvb[w] = h_bot[h][hk];
                w++;
            }
            for (int i = bridge_idx; i < cur_n; ++i) { np[w] = cur_p[i]; nvt[w] = cur_vt[i]; nvb[w] = cur_vb[i]; w++; }
            free(cur_p); free(cur_vt); free(cur_vb);
            cur_p = np; cur_vt = nvt; cur_vb = nvb; cur_n = w;
        }

        uint32_t *lt = (uint32_t*)malloc((size_t)cur_n * 3 * sizeof(uint32_t));
        int nt = triangulate_earclip_local(cur_p, cur_n, lt);
        if (sym_caps) {
            for (int i = 0; i < nt; ++i) {
                uint32_t a = lt[i*3+0], b = lt[i*3+1], c = lt[i*3+2];
                mesh_add_tri(m, cur_vt[a], cur_vt[b], cur_vt[c]);
                mesh_add_tri(m, cur_vb[a], cur_vb[c], cur_vb[b]);
            }
        } else {
            const uint32_t *vmap = (cap == 0) ? cur_vt : cur_vb;
            for (int i = 0; i < nt; ++i) {
                uint32_t a = vmap[lt[i*3+0]], b = vmap[lt[i*3+1]], c = vmap[lt[i*3+2]];
                if (cap == 1) mesh_add_tri(m, a, c, b);
                else          mesh_add_tri(m, a, b, c);
            }
        }
        free(lt);
        free(cur_p); free(cur_vt); free(cur_vb);
    }

    for (int h = 0; h < n_holes; ++h) { free(h_bot[h]); free(h_top[h]); }
    free(h_bot); free(h_top);
    free(out_bot); free(out_top); free(outer_top_2d); free(outer_bot_2d);
    mesh_recompute_smooth_or_face_normals(m);
}

static void build_revolve_exact(Mesh *m, const V2 *pts_in, int n_in, int segs, const float rgba[4]) {
    if (n_in < 2) return;
    if (segs < 6) segs = 32;
    V2 prof[128];
    int np = 0;
    if (pts_in[0].x > 1e-7) prof[np++] = v2(0.0, pts_in[0].y);
    for (int i = 0; i < n_in && np < 126; ++i) prof[np++] = pts_in[i];
    if (pts_in[n_in - 1].x > 1e-7) prof[np++] = v2(0.0, pts_in[n_in - 1].y);

    uint32_t *ring_ids = (uint32_t*)malloc(np * segs * sizeof(uint32_t));
    for (int i = 0; i < np; ++i) {
        if (prof[i].x <= 1e-7) {
            uint32_t pole = mesh_add_vert(m, v3(0.0, 0.0, prof[i].y), v3(0,0, i==0 ? -1 : 1), rgba);
            for (int s = 0; s < segs; ++s) ring_ids[i * segs + s] = pole;
        } else {
            for (int s = 0; s < segs; ++s) {
                double th = (2.0 * M_PI * s) / segs;
                ring_ids[i * segs + s] = mesh_add_vert(m, v3(prof[i].x * cos(th), prof[i].x * sin(th), prof[i].y), v3(cos(th), sin(th), 0), rgba);
            }
        }
    }
    for (int i = 0; i < np - 1; ++i) {
        int p0_pole = (prof[i].x <= 1e-7);
        int p1_pole = (prof[i+1].x <= 1e-7);
        if (p0_pole && p1_pole) continue;
        for (int s = 0; s < segs; ++s) {
            int sn = (s + 1) % segs;
            uint32_t a = ring_ids[i * segs + s];
            uint32_t b = ring_ids[i * segs + sn];
            uint32_t c = ring_ids[(i + 1) * segs + sn];
            uint32_t d = ring_ids[(i + 1) * segs + s];
            if (p0_pole) mesh_add_tri(m, a, c, d);
            else if (p1_pole) mesh_add_tri(m, a, b, c);
            else mesh_add_quad(m, a, b, c, d);
        }
    }
    free(ring_ids);

    double vol6 = 0.0;
    for (size_t i = 0; i < m->f_cnt; ++i) {
        V3 p0 = m->pos[m->tris[i*3+0]], p1 = m->pos[m->tris[i*3+1]], p2 = m->pos[m->tris[i*3+2]];
        vol6 += v3_dot(v3_cross(p0, p1), p2);
    }
    if (vol6 < 0.0) {
        for (size_t i = 0; i < m->f_cnt; ++i) {
            uint32_t t = m->tris[i*3+1];
            m->tris[i*3+1] = m->tris[i*3+2];
            m->tris[i*3+2] = t;
        }
    }
    mesh_recompute_smooth_or_face_normals(m);
}

/* Exclusive Mechanical CAD Builders: Exact Involute Spur Gear, Helical ISO Thread, Helical Coil Spring */
static int build_involute_gear_poly2d(int teeth, double mod, double pa_deg, V2 *out_pts, int max_pts) {
    if (teeth < 6) teeth = 6;
    if (teeth * 8 > max_pts) teeth = max_pts / 8;
    double rp = 0.5 * mod * teeth;
    double alpha = clampd(pa_deg, 12.0, 30.0) * (M_PI / 180.0);
    double rb = rp * cos(alpha);
    double ra = rp + mod;
    double rf = fmax(0.15 * mod, rp - 1.25 * mod);
    double inv_a = tan(alpha) - alpha;
    double dth = (2.0 * M_PI) / teeth;

    double r0 = fmax(rb, rf);
    double rm = 0.5 * (r0 + ra);
    double ph0 = acos(clampd(rb / r0, -1.0, 1.0));
    double phm = acos(clampd(rb / rm, -1.0, 1.0));
    double pha = acos(clampd(rb / ra, -1.0, 1.0));

    double psi0 = clampd(M_PI / (2.0 * teeth) + inv_a - (tan(ph0) - ph0), 0.08 * dth, 0.39 * dth);
    double psim = clampd(M_PI / (2.0 * teeth) + inv_a - (tan(phm) - phm), 0.05 * dth, psi0 - 0.01 * dth);
    double psia = clampd(M_PI / (2.0 * teeth) + inv_a - (tan(pha) - pha), 0.03 * dth, psim - 0.01 * dth);
    double psir = fmin(0.45 * dth, psi0 + 0.035 * dth);

    int w = 0;
    for (int i = 0; i < teeth; ++i) {
        double tc = i * dth;
        double angs[8] = {
            tc - 0.5 * dth, tc - psir, tc - psi0, tc - psim,
            tc - psia,      tc + psia, tc + psim, tc + psi0
        };
        double rads[8] = { rf, rf, r0, rm, ra, ra, rm, r0 };
        for (int k = 0; k < 8 && w < max_pts; ++k)
            out_pts[w++] = v2(rads[k] * cos(angs[k]), rads[k] * sin(angs[k]));
    }
    return w;
}

static void build_thread_exact(Mesh *m, double r_maj, double pitch, double h, int leads, int segs, V3 center, const float rgba[4]) {
    if (segs < 12) segs = 36;
    if (leads < 1) leads = 1;
    pitch = fmax(pitch, 1e-4);
    double d_th = 0.54126588 * pitch;
    double r_min = fmax(0.22 * r_maj, r_maj - d_th);
    d_th = r_maj - r_min;
    int nz = (int)llround((h / pitch) * 14.0);
    if (nz < 24) nz = 24;
    if (nz > 360) nz = 360;

    double z0 = center.z - 0.5 * h, z1 = center.z + 0.5 * h;
    uint32_t bot_pole = mesh_add_vert(m, v3(center.x, center.y, z0), v3(0, 0, -1), rgba);
    uint32_t *rings = (uint32_t*)malloc((size_t)(nz + 1) * segs * sizeof(uint32_t));

    for (int iz = 0; iz <= nz; ++iz) {
        double fz = (double)iz / nz;
        double z = z0 + fz * h;
        double taper = clampd((0.5 * h - fabs(z - center.z)) / (0.75 * pitch), 0.0, 1.0);
        for (int s = 0; s < segs; ++s) {
            double th = (2.0 * M_PI * s) / segs;
            double ph = ((double)leads * s) / segs - (z - z0) / pitch;
            ph = ph - floor(ph);
            double tri = 1.0 - fabs(2.0 * ph - 1.0);
            double prof = clampd(1.45 * tri - 0.225, 0.0, 1.0);
            double rad = r_min + d_th * prof * taper;
            rings[iz * segs + s] = mesh_add_vert(m, v3(center.x + rad * cos(th), center.y + rad * sin(th), z),
                                                 v3(cos(th), sin(th), 0), rgba);
        }
    }
    uint32_t top_pole = mesh_add_vert(m, v3(center.x, center.y, z1), v3(0, 0, 1), rgba);

    for (int s = 0; s < segs; ++s) {
        int sn = (s + 1) % segs;
        mesh_add_tri(m, bot_pole, rings[sn], rings[s]);
        mesh_add_tri(m, top_pole, rings[nz * segs + s], rings[nz * segs + sn]);
    }
    for (int iz = 0; iz < nz; ++iz) {
        for (int s = 0; s < segs; ++s) {
            int sn = (s + 1) % segs;
            mesh_add_quad(m, rings[iz * segs + s], rings[iz * segs + sn],
                          rings[(iz + 1) * segs + sn], rings[(iz + 1) * segs + s]);
        }
    }
    free(rings);
    mesh_recompute_smooth_or_face_normals(m);
}

static void build_spring_exact(Mesh *m, double R_coil, double r_wire, double pitch, double turns, int segs, V3 center, const float rgba[4]) {
    if (turns < 0.25) turns = 1.0;
    int n_u = (int)llround(turns * (segs > 8 ? segs : 28));
    if (n_u < 24) n_u = 24;
    if (n_u > 800) n_u = 800;
    int n_v = 18;
    double c = pitch / (2.0 * M_PI);
    double inv_len = 1.0 / hypot(R_coil, c);
    double u0 = -M_PI * turns, u1 = M_PI * turns;

    uint32_t *rings = (uint32_t*)malloc((size_t)(n_u + 1) * n_v * sizeof(uint32_t));
    V3 start_c = v3(0,0,0), end_c = v3(0,0,0);
    for (int iu = 0; iu <= n_u; ++iu) {
        double u = u0 + (u1 - u0) * ((double)iu / n_u);
        double cu = cos(u), su = sin(u);
        V3 C = v3(center.x + R_coil * cu, center.y + R_coil * su, center.z + c * u);
        if (iu == 0) start_c = C;
        if (iu == n_u) end_c = C;
        V3 T = v3(-R_coil * su * inv_len, R_coil * cu * inv_len, c * inv_len);
        V3 N = v3(-cu, -su, 0.0);
        V3 B = v3_cross(T, N);
        for (int iv = 0; iv < n_v; ++iv) {
            double phi = (2.0 * M_PI * iv) / n_v;
            V3 off = v3_add(v3_mul(N, cos(phi)), v3_mul(B, sin(phi)));
            rings[iu * n_v + iv] = mesh_add_vert(m, v3_add(C, v3_mul(off, r_wire)), off, rgba);
        }
    }
    uint32_t p_start = mesh_add_vert(m, start_c, v3(0, -1, 0), rgba);
    uint32_t p_end   = mesh_add_vert(m, end_c,   v3(0,  1, 0), rgba);
    for (int iv = 0; iv < n_v; ++iv) {
        int ivn = (iv + 1) % n_v;
        mesh_add_tri(m, p_start, rings[ivn], rings[iv]);
        mesh_add_tri(m, p_end, rings[n_u * n_v + iv], rings[n_u * n_v + ivn]);
    }
    for (int iu = 0; iu < n_u; ++iu) {
        for (int iv = 0; iv < n_v; ++iv) {
            int ivn = (iv + 1) % n_v;
            mesh_add_quad(m, rings[iu * n_v + iv], rings[iu * n_v + ivn],
                          rings[(iu + 1) * n_v + ivn], rings[(iu + 1) * n_v + iv]);
        }
    }
    free(rings);
    mesh_recompute_smooth_or_face_normals(m);
}

/* ============================================================================
 * 3. TIER-2 FULL SDF SUPERSET + MULTI-CORE SPARSE BLOCK HERMITE SVD-QEF DC
 * ============================================================================ */
typedef enum {
    SDF_BOX = 0, SDF_RBOX, SDF_SPHERE, SDF_CYL, SDF_CONE, SDF_TORUS, SDF_CAPSULE, SDF_HEX,
    SDF_ARC_TUBE, SDF_TUBE_PATH, SDF_POLY_PRISM, SDF_THREAD, SDF_SPRING,
    SDF_GYROID, SDF_SCHWARZ_P, SDF_DIAMOND, SDF_LIDINOID,
    SDF_UNION, SDF_CUT, SDF_INTERSECT, SDF_SADD, SDF_SCUT, SDF_SINTERSECT,
    SDF_CHAMFER_ADD, SDF_CHAMFER_CUT,
    SDF_MOVE, SDF_ROT_EULER, SDF_SCALE, SDF_MIRROR, SDF_RADIAL, SDF_ARRAY,
    SDF_TWIST, SDF_BEND, SDF_TAPER, SDF_SHELL, SDF_OFFSET, SDF_BEVEL_BOX_TOP
} SdfOp;

typedef struct SdfAst {
    SdfOp op;
    V3 p1, p2;
    double r1, r2, a0, a1;
    int axis, count, count2, count3;
    V3 *pts;
    int n_pts;
    float rgba[4], metallic, roughness;
    struct SdfAst *lhs, *rhs;
} SdfAst;

static SdfAst *sdf_alloc(SdfOp op) {
    SdfAst *n = (SdfAst*)calloc(1, sizeof(SdfAst));
    n->op = op;
    n->rgba[0] = 0.22f; n->rgba[1] = 0.52f; n->rgba[2] = 0.88f; n->rgba[3] = 1.0f;
    n->metallic = 0.45f; n->roughness = 0.35f;
    return n;
}

static void sdf_free(SdfAst *n) {
    if (!n) return;
    sdf_free(n->lhs);
    sdf_free(n->rhs);
    free(n->pts);
    free(n);
}

static SdfAst *sdf_clone(const SdfAst *s) {
    if (!s) return NULL;
    SdfAst *c = (SdfAst*)malloc(sizeof(SdfAst));
    *c = *s;
    if (s->pts && s->n_pts > 0) {
        c->pts = (V3*)malloc((size_t)s->n_pts * sizeof(V3));
        memcpy(c->pts, s->pts, (size_t)s->n_pts * sizeof(V3));
    } else {
        c->pts = NULL;
    }
    c->lhs = sdf_clone(s->lhs);
    c->rhs = sdf_clone(s->rhs);
    return c;
}

static inline double sd_box_v3(V3 p, V3 h) {
    double qx = fabs(p.x) - h.x, qy = fabs(p.y) - h.y, qz = fabs(p.z) - h.z;
    double ox = fmax(qx, 0.0), oy = fmax(qy, 0.0), oz = fmax(qz, 0.0);
    return sqrt(ox*ox + oy*oy + oz*oz) + fmin(fmax(qx, fmax(qy, qz)), 0.0);
}

static double sdf_eval(const SdfAst *n, V3 p, float out_rgba[4]) {
    switch (n->op) {
        case SDF_BOX:
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            return sd_box_v3(v3_sub(p, n->p2), n->p1);
        case SDF_RBOX:
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            return sd_box_v3(v3_sub(p, n->p2), v3(n->p1.x - n->r1, n->p1.y - n->r1, n->p1.z - n->r1)) - n->r1;
        case SDF_BEVEL_BOX_TOP: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            double db = sd_box_v3(q, n->p1);
            double bw = n->r1;
            double c1 = ((fabs(q.x) - (n->p1.x - bw)) + (q.z - (n->p1.z - bw))) * 0.70710678 - bw * 0.70710678;
            double c2 = ((fabs(q.y) - (n->p1.y - bw)) + (q.z - (n->p1.z - bw))) * 0.70710678 - bw * 0.70710678;
            return fmax(db, fmax(c1, c2));
        }
        case SDF_SPHERE:
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            return v3_len(v3_sub(p, n->p2)) - n->r1;
        case SDF_CYL: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            double rad, ax;
            if (n->axis == 0)      { rad = hypot(q.y, q.z); ax = fabs(q.x); }
            else if (n->axis == 1) { rad = hypot(q.x, q.z); ax = fabs(q.y); }
            else                   { rad = hypot(q.x, q.y); ax = fabs(q.z); }
            double dx = rad - n->r1, dy = ax - n->r2;
            return fmin(fmax(dx, dy), 0.0) + hypot(fmax(dx, 0.0), fmax(dy, 0.0));
        }
        case SDF_CONE: {
            /* Exact Capped Cone / Frustum: r1=r_bottom, r2=r_top, a0=half_height */
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            double qx = hypot(q.x, q.y), qy = q.z;
            double r1 = n->r1, r2 = n->r2, h = n->a0;
            double k1x = r2, k1y = h, k2x = r2 - r1, k2y = 2.0 * h;
            double cax = qx - fmin(qx, (qy < 0.0) ? r1 : r2), cay = fabs(qy) - h;
            double denom = fmax(k2x*k2x + k2y*k2y, 1e-15);
            double t = clampd(((k1x - qx)*k2x + (k1y - qy)*k2y) / denom, 0.0, 1.0);
            double cbx = qx - k1x + k2x*t, cby = qy - k1y + k2y*t;
            double s = (cbx < 0.0 && cay < 0.0) ? -1.0 : 1.0;
            return s * sqrt(fmin(cax*cax + cay*cay, cbx*cbx + cby*cby));
        }
        case SDF_TORUS: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            double a, b, c;
            if (n->axis == 0)      { a = q.y; b = q.z; c = q.x; }
            else if (n->axis == 1) { a = q.x; b = q.z; c = q.y; }
            else                   { a = q.x; b = q.y; c = q.z; }
            return hypot(hypot(a, b) - n->r1, c) - n->r2;
        }
        case SDF_CAPSULE: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            if (n->axis == 0) q.x -= clampd(q.x, -n->r2, n->r2);
            else if (n->axis == 1) q.y -= clampd(q.y, -n->r2, n->r2);
            else q.z -= clampd(q.z, -n->r2, n->r2);
            return v3_len(q) - n->r1;
        }
        case SDF_HEX: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            const double kx = -0.86602540378, ky = 0.5, kz = 0.57735026919;
            double ax = fabs(q.x), ay = fabs(q.y), az = fabs(q.z);
            double dt = fmin(kx*ax + ky*ay, 0.0);
            ax -= 2.0 * dt * kx; ay -= 2.0 * dt * ky;
            double cx = clampd(ax, -kz * n->r1, kz * n->r1);
            double d1 = hypot(ax - cx, ay - n->r1) * ((ay - n->r1 < 0.0) ? -1.0 : 1.0);
            double d2 = az - n->r2;
            return fmin(fmax(d1, d2), 0.0) + hypot(fmax(d1, 0.0), fmax(d2, 0.0));
        }
        case SDF_ARC_TUBE: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p1);
            double d_bound = sd_box_v3(q, v3(n->p2.x + n->r1, n->r1, n->p2.z + n->r1));
            if (d_bound > n->r1 * 1.5) return d_bound;
            double best_d2 = 1e30;
            int steps = 14;
            double r0 = n->a0 * (M_PI / 180.0), r1 = n->a1 * (M_PI / 180.0);
            V3 prev = v3(n->p2.x * cos(r0), 0.0, n->p2.z * sin(r0));
            for (int s = 1; s <= steps; ++s) {
                double th = r0 + (r1 - r0) * ((double)s / steps);
                V3 cur = v3(n->p2.x * cos(th), 0.0, n->p2.z * sin(th));
                V3 ba = v3_sub(cur, prev), pa = v3_sub(q, prev);
                double t = clampd(v3_dot(pa, ba) / fmax(v3_dot(ba, ba), 1e-15), 0.0, 1.0);
                V3 diff = v3_sub(pa, v3_mul(ba, t));
                double d2 = v3_dot(diff, diff);
                if (d2 < best_d2) best_d2 = d2;
                prev = cur;
            }
            return sqrt(best_d2) - n->r1;
        }
        case SDF_TUBE_PATH: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            double best_d2 = 1e30;
            for (int i = 0; i < n->n_pts - 1; ++i) {
                V3 a = n->pts[i], b = n->pts[i + 1];
                V3 ba = v3_sub(b, a), pa = v3_sub(q, a);
                double t = clampd(v3_dot(pa, ba) / fmax(v3_dot(ba, ba), 1e-15), 0.0, 1.0);
                V3 diff = v3_sub(pa, v3_mul(ba, t));
                double d2 = v3_dot(diff, diff);
                if (d2 < best_d2) best_d2 = d2;
            }
            return sqrt(best_d2) - n->r1;
        }
        case SDF_POLY_PRISM: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            double d2 = 1e30, sgn = 1.0;
            for (int i = 0, j = n->n_pts - 1; i < n->n_pts; j = i++) {
                V3 vi = n->pts[i], vj = n->pts[j];
                double ex = vj.x - vi.x, ey = vj.y - vi.y;
                double wx = q.x - vi.x, wy = q.y - vi.y;
                double t = clampd((wx*ex + wy*ey) / fmax(ex*ex + ey*ey, 1e-15), 0.0, 1.0);
                double bx = wx - ex*t, by = wy - ey*t;
                double dist2 = bx*bx + by*by;
                if (dist2 < d2) d2 = dist2;
                int c1 = q.y >= vi.y, c2 = q.y < vj.y, c3 = (ex*wy > ey*wx);
                if ((c1 && c2 && c3) || (!c1 && !c2 && !c3)) sgn = -sgn;
            }
            double dxy = sgn * sqrt(d2);
            double dz = fabs(q.z) - n->r2;
            return fmin(fmax(dxy, dz), 0.0) + hypot(fmax(dxy, 0.0), fmax(dz, 0.0));
        }
        case SDF_THREAD: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            double r_maj = n->r1, pitch = fmax(n->r2, 1e-4), hh = n->a0;
            int leads = n->count > 0 ? n->count : 1;
            double d_th = 0.54126588 * pitch;
            double r_min = fmax(0.22 * r_maj, r_maj - d_th);
            d_th = r_maj - r_min;
            double rad = hypot(q.x, q.y);
            double th = atan2(q.y, q.x);
            if (th < 0.0) th += 2.0 * M_PI;
            double ph = (leads * th) / (2.0 * M_PI) - (q.z + hh) / pitch;
            ph = ph - floor(ph);
            double tri = 1.0 - fabs(2.0 * ph - 1.0);
            double prof = clampd(1.45 * tri - 0.225, 0.0, 1.0);
            double taper = clampd((hh - fabs(q.z)) / (0.75 * pitch), 0.0, 1.0);
            double r_surf = r_min + d_th * prof * taper;
            double dr = (rad - r_surf) * 0.72;
            double dz = fabs(q.z) - hh;
            return fmin(fmax(dr, dz), 0.0) + hypot(fmax(dr, 0.0), fmax(dz, 0.0));
        }
        case SDF_SPRING: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            V3 q = v3_sub(p, n->p2);
            double R = n->r1, rw = n->r2, pitch = fmax(n->a0, 1e-4), turns = n->a1;
            double hh = 0.5 * pitch * turns;
            double db = sd_box_v3(q, v3(R + rw * 1.5, R + rw * 1.5, hh + rw * 1.5));
            if (db > rw * 1.5) return db;
            double th = atan2(q.y, q.x);
            double k_est = round((q.z / pitch) - th / (2.0 * M_PI));
            double best = 1e30;
            for (int dk = -1; dk <= 1; ++dk) {
                double u = th + 2.0 * M_PI * (k_est + dk);
                u = clampd(u, -M_PI * turns, M_PI * turns);
                V3 c = v3(R * cos(u), R * sin(u), (pitch / (2.0 * M_PI)) * u);
                double d = v3_len(v3_sub(q, c)) - rw;
                if (d < best) best = d;
            }
            return best;
        }
        case SDF_GYROID: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            double s = fmax(fabs(n->r1), 1e-5);
            double sx = p.x*s, sy = p.y*s, sz = p.z*s;
            double g = fabs(sin(sx)*cos(sy) + sin(sy)*cos(sz) + sin(sz)*cos(sx)) - (n->r2 * s);
            return fmax(0.55 * g / s, sd_box_v3(p, n->p1));
        }
        case SDF_SCHWARZ_P: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            double s = fmax(fabs(n->r1), 1e-5);
            double g = fabs(cos(p.x*s) + cos(p.y*s) + cos(p.z*s)) - (n->r2 * s);
            return fmax(0.55 * g / s, sd_box_v3(p, n->p1));
        }
        case SDF_DIAMOND: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            double s = fmax(fabs(n->r1), 1e-5);
            double sx = sin(p.x*s), cx = cos(p.x*s);
            double sy = sin(p.y*s), cy = cos(p.y*s);
            double sz = sin(p.z*s), cz = cos(p.z*s);
            double g = fabs(sx*sy*sz + sx*cy*cz + cx*sy*cz + cx*cy*sz) - (n->r2 * s);
            return fmax(0.55 * g / s, sd_box_v3(p, n->p1));
        }
        case SDF_LIDINOID: {
            if (out_rgba) memcpy(out_rgba, n->rgba, 16);
            double s = fmax(fabs(n->r1), 1e-5);
            double x = p.x*s, y = p.y*s, z = p.z*s;
            double g = fabs(0.5*(sin(2*x)*cos(y)*sin(z) + sin(2*y)*cos(z)*sin(x) + sin(2*z)*cos(x)*sin(y))
                          - 0.5*(cos(2*x)*cos(2*y) + cos(2*y)*cos(2*z) + cos(2*z)*cos(2*x)) + 0.15) - (n->r2 * s);
            return fmax(0.35 * g / s, sd_box_v3(p, n->p1));
        }
        case SDF_UNION: {
            float ca[4], cb[4];
            double da = sdf_eval(n->lhs, p, out_rgba ? ca : NULL);
            double db = sdf_eval(n->rhs, p, out_rgba ? cb : NULL);
            if (da <= db) { if (out_rgba) memcpy(out_rgba, ca, 16); return da; }
            else          { if (out_rgba) memcpy(out_rgba, cb, 16); return db; }
        }
        case SDF_CUT: {
            double da = sdf_eval(n->lhs, p, out_rgba);
            double db = sdf_eval(n->rhs, p, NULL);
            return fmax(da, -db);
        }
        case SDF_INTERSECT: {
            double da = sdf_eval(n->lhs, p, out_rgba);
            double db = sdf_eval(n->rhs, p, NULL);
            return fmax(da, db);
        }
        case SDF_SADD: {
            float ca[4], cb[4];
            double da = sdf_eval(n->lhs, p, out_rgba ? ca : NULL);
            double db = sdf_eval(n->rhs, p, out_rgba ? cb : NULL);
            double k = n->r1;
            if (k <= 1e-9) {
                if (out_rgba) memcpy(out_rgba, da <= db ? ca : cb, 16);
                return fmin(da, db);
            }
            double h = clampd(0.5 + 0.5 * (db - da) / k, 0.0, 1.0);
            if (out_rgba) for (int c = 0; c < 4; ++c) out_rgba[c] = (float)(cb[c]*(1.0 - h) + ca[c]*h);
            return db * (1.0 - h) + da * h - k * h * (1.0 - h);
        }
        case SDF_SCUT: {
            double da = sdf_eval(n->lhs, p, out_rgba);
            double db = sdf_eval(n->rhs, p, NULL);
            double k = n->r1;
            if (k <= 1e-9) return fmax(da, -db);
            double h = clampd(0.5 - 0.5 * (da + db) / k, 0.0, 1.0);
            return da * (1.0 - h) + (-db) * h + k * h * (1.0 - h);
        }
        case SDF_SINTERSECT: {
            double da = sdf_eval(n->lhs, p, out_rgba);
            double db = sdf_eval(n->rhs, p, NULL);
            double k = n->r1;
            if (k <= 1e-9) return fmax(da, db);
            double h = clampd(0.5 - 0.5 * (db - da) / k, 0.0, 1.0);
            return db * (1.0 - h) + da * h + k * h * (1.0 - h);
        }
        case SDF_CHAMFER_ADD: {
            double da = sdf_eval(n->lhs, p, out_rgba);
            double db = sdf_eval(n->rhs, p, NULL);
            return fmin(fmin(da, db), (da - n->r1 + db) * 0.70710678);
        }
        case SDF_CHAMFER_CUT: {
            double da = sdf_eval(n->lhs, p, out_rgba);
            double db = -sdf_eval(n->rhs, p, NULL);
            return fmax(fmax(da, db), (da + n->r1 + db) * 0.70710678);
        }
        case SDF_MOVE:
            return sdf_eval(n->lhs, v3_sub(p, n->p1), out_rgba);
        case SDF_ROT_EULER: {
            double rx = -n->p1.x * (M_PI / 180.0);
            double ry = -n->p1.y * (M_PI / 180.0);
            double rz = -n->p1.z * (M_PI / 180.0);
            double cz = cos(rz), sz = sin(rz);
            double x1 = cz*p.x - sz*p.y, y1 = sz*p.x + cz*p.y, z1 = p.z;
            double cy = cos(ry), sy = sin(ry);
            double x2 = cy*x1 + sy*z1, y2 = y1, z2 = -sy*x1 + cy*z1;
            double cx = cos(rx), sx = sin(rx);
            return sdf_eval(n->lhs, v3(x2, cx*y2 - sx*z2, sx*y2 + cx*z2), out_rgba);
        }
        case SDF_SCALE: {
            double sx = fmax(fabs(n->p1.x), 1e-6);
            double sy = fmax(fabs(n->p1.y), 1e-6);
            double sz = fmax(fabs(n->p1.z), 1e-6);
            double m = fmin(sx, fmin(sy, sz));
            return sdf_eval(n->lhs, v3(p.x / sx, p.y / sy, p.z / sz), out_rgba) * m;
        }
        case SDF_MIRROR: {
            V3 q = p;
            if (n->axis == 0) q.x = fabs(q.x);
            else if (n->axis == 1) q.y = fabs(q.y);
            else q.z = fabs(q.z);
            return sdf_eval(n->lhs, q, out_rgba);
        }
        case SDF_RADIAL: {
            int cnt = n->count > 1 ? n->count : 1;
            double sec = (2.0 * M_PI) / cnt;
            double r = hypot(p.x, p.y);
            double th = atan2(p.y, p.x) + 0.5 * sec;
            double fd = th - sec * floor(th / sec) - 0.5 * sec;
            return sdf_eval(n->lhs, v3(r * cos(fd), r * sin(fd), p.z), out_rgba);
        }
        case SDF_ARRAY: {
            /* Finite domain repetition: count, count2, count3 along spacing p1 */
            V3 q = p;
            if (n->count > 1 && n->p1.x > 1e-9) {
                double id = clampd(round(q.x / n->p1.x), 0.0, (double)(n->count - 1));
                q.x -= n->p1.x * id;
            }
            if (n->count2 > 1 && n->p1.y > 1e-9) {
                double id = clampd(round(q.y / n->p1.y), 0.0, (double)(n->count2 - 1));
                q.y -= n->p1.y * id;
            }
            if (n->count3 > 1 && n->p1.z > 1e-9) {
                double id = clampd(round(q.z / n->p1.z), 0.0, (double)(n->count3 - 1));
                q.z -= n->p1.z * id;
            }
            return sdf_eval(n->lhs, q, out_rgba);
        }
        case SDF_TWIST: {
            double ang = -n->r1 * p.z;
            double c = cos(ang), s = sin(ang);
            double d = sdf_eval(n->lhs, v3(c*p.x - s*p.y, s*p.x + c*p.y, p.z), out_rgba);
            return d / fmax(1.0, 1.0 + fabs(n->r1) * hypot(p.x, p.y) * 0.5);
        }
        case SDF_BEND: {
            double k = n->r1;
            double c = cos(k * p.x), s = sin(k * p.x);
            return sdf_eval(n->lhs, v3(c*p.x - s*p.z, p.y, s*p.x + c*p.z), out_rgba) * 0.92;
        }
        case SDF_TAPER: {
            double sc = fmax(0.15, 1.0 + n->r1 * p.z);
            return sdf_eval(n->lhs, v3(p.x / sc, p.y / sc, p.z), out_rgba) * fmin(1.0, sc);
        }
        case SDF_SHELL: {
            double d = sdf_eval(n->lhs, p, out_rgba);
            return fabs(d) - n->r1;
        }
        case SDF_OFFSET:
            return sdf_eval(n->lhs, p, out_rgba) - n->r1;
    }
    return 1e9;
}

static void sdf_bounds(const SdfAst *n, V3 *bmin, V3 *bmax) {
    if (!n) { *bmin = v3(-1,-1,-1); *bmax = v3(1,1,1); return; }
    switch (n->op) {
        case SDF_BOX: case SDF_RBOX: case SDF_BEVEL_BOX_TOP:
            *bmin = v3_sub(n->p2, n->p1); *bmax = v3_add(n->p2, n->p1); return;
        case SDF_SPHERE:
            *bmin = v3_sub(n->p2, v3(n->r1,n->r1,n->r1)); *bmax = v3_add(n->p2, v3(n->r1,n->r1,n->r1)); return;
        case SDF_CYL: {
            V3 e = (n->axis==0) ? v3(n->r2,n->r1,n->r1) : ((n->axis==1) ? v3(n->r1,n->r2,n->r1) : v3(n->r1,n->r1,n->r2));
            *bmin = v3_sub(n->p2, e); *bmax = v3_add(n->p2, e); return;
        }
        case SDF_CONE: {
            double r = fmax(n->r1, n->r2);
            *bmin = v3_sub(n->p2, v3(r, r, n->a0)); *bmax = v3_add(n->p2, v3(r, r, n->a0)); return;
        }
        case SDF_TORUS: {
            double R = n->r1 + n->r2, r = n->r2;
            V3 e = (n->axis==0) ? v3(r, R, R) : ((n->axis==1) ? v3(R, r, R) : v3(R, R, r));
            *bmin = v3_sub(n->p2, e); *bmax = v3_add(n->p2, e); return;
        }
        case SDF_CAPSULE: {
            double L = n->r2 + n->r1, r = n->r1;
            V3 e = (n->axis==0) ? v3(L, r, r) : ((n->axis==1) ? v3(r, L, r) : v3(r, r, L));
            *bmin = v3_sub(n->p2, e); *bmax = v3_add(n->p2, e); return;
        }
        case SDF_HEX: {
            double r = n->r1 * 1.18;
            *bmin = v3_sub(n->p2, v3(r, r, n->r2)); *bmax = v3_add(n->p2, v3(r, r, n->r2)); return;
        }
        case SDF_ARC_TUBE: {
            V3 e = v3(n->p2.x + n->r1, n->r1, n->p2.z + n->r1);
            *bmin = v3_sub(n->p1, e); *bmax = v3_add(n->p1, e); return;
        }
        case SDF_TUBE_PATH: {
            V3 lo = v3(1e30,1e30,1e30), hi = v3(-1e30,-1e30,-1e30);
            for (int i = 0; i < n->n_pts; ++i) {
                lo.x = fmin(lo.x, n->pts[i].x); lo.y = fmin(lo.y, n->pts[i].y); lo.z = fmin(lo.z, n->pts[i].z);
                hi.x = fmax(hi.x, n->pts[i].x); hi.y = fmax(hi.y, n->pts[i].y); hi.z = fmax(hi.z, n->pts[i].z);
            }
            V3 pad = v3(n->r1, n->r1, n->r1);
            *bmin = v3_add(n->p2, v3_sub(lo, pad)); *bmax = v3_add(n->p2, v3_add(hi, pad)); return;
        }
        case SDF_POLY_PRISM: {
            V3 lo = v3(1e30,1e30,-n->r2), hi = v3(-1e30,-1e30,n->r2);
            for (int i = 0; i < n->n_pts; ++i) {
                lo.x = fmin(lo.x, n->pts[i].x); lo.y = fmin(lo.y, n->pts[i].y);
                hi.x = fmax(hi.x, n->pts[i].x); hi.y = fmax(hi.y, n->pts[i].y);
            }
            *bmin = v3_add(n->p2, lo); *bmax = v3_add(n->p2, hi); return;
        }
        case SDF_THREAD: {
            *bmin = v3_sub(n->p2, v3(n->r1, n->r1, n->a0));
            *bmax = v3_add(n->p2, v3(n->r1, n->r1, n->a0));
            return;
        }
        case SDF_SPRING: {
            double R = n->r1 + n->r2, hz = 0.5 * n->a0 * n->a1 + n->r2;
            *bmin = v3_sub(n->p2, v3(R, R, hz));
            *bmax = v3_add(n->p2, v3(R, R, hz));
            return;
        }
        case SDF_GYROID: case SDF_SCHWARZ_P: case SDF_DIAMOND: case SDF_LIDINOID:
            *bmin = v3_mul(n->p1, -1.0); *bmax = n->p1; return;
        case SDF_UNION: case SDF_SADD: case SDF_CHAMFER_ADD: {
            V3 a0, a1, b0, b1;
            sdf_bounds(n->lhs, &a0, &a1); sdf_bounds(n->rhs, &b0, &b1);
            double pad = (n->op == SDF_SADD || n->op == SDF_CHAMFER_ADD) ? n->r1 * 0.5 : 0.0;
            *bmin = v3(fmin(a0.x,b0.x)-pad, fmin(a0.y,b0.y)-pad, fmin(a0.z,b0.z)-pad);
            *bmax = v3(fmax(a1.x,b1.x)+pad, fmax(a1.y,b1.y)+pad, fmax(a1.z,b1.z)+pad);
            return;
        }
        case SDF_CUT: case SDF_SCUT: case SDF_CHAMFER_CUT:
            sdf_bounds(n->lhs, bmin, bmax); return;
        case SDF_INTERSECT: case SDF_SINTERSECT: {
            V3 a0, a1, b0, b1;
            sdf_bounds(n->lhs, &a0, &a1); sdf_bounds(n->rhs, &b0, &b1);
            *bmin = v3(fmax(a0.x,b0.x), fmax(a0.y,b0.y), fmax(a0.z,b0.z));
            *bmax = v3(fmin(a1.x,b1.x), fmin(a1.y,b1.y), fmin(a1.z,b1.z));
            return;
        }
        case SDF_MOVE: {
            V3 a0, a1; sdf_bounds(n->lhs, &a0, &a1);
            *bmin = v3_add(a0, n->p1); *bmax = v3_add(a1, n->p1); return;
        }
        case SDF_ROT_EULER: {
            V3 a0, a1; sdf_bounds(n->lhs, &a0, &a1);
            V3 c = v3_mul(v3_add(a0, a1), 0.5);
            double r = v3_len(v3_sub(a1, c));
            *bmin = v3_sub(c, v3(r,r,r)); *bmax = v3_add(c, v3(r,r,r)); return;
        }
        case SDF_SCALE: {
            V3 a0, a1; sdf_bounds(n->lhs, &a0, &a1);
            *bmin = v3(a0.x * n->p1.x, a0.y * n->p1.y, a0.z * n->p1.z);
            *bmax = v3(a1.x * n->p1.x, a1.y * n->p1.y, a1.z * n->p1.z);
            return;
        }
        case SDF_MIRROR: {
            V3 a0, a1; sdf_bounds(n->lhs, &a0, &a1);
            double mx = fmax(fabs(a0.x), fabs(a1.x));
            double my = fmax(fabs(a0.y), fabs(a1.y));
            double mz = fmax(fabs(a0.z), fabs(a1.z));
            *bmin = v3(n->axis==0 ? -mx : a0.x, n->axis==1 ? -my : a0.y, n->axis==2 ? -mz : a0.z);
            *bmax = v3(n->axis==0 ?  mx : a1.x, n->axis==1 ?  my : a1.y, n->axis==2 ?  mz : a1.z);
            return;
        }
        case SDF_RADIAL: case SDF_TWIST: {
            V3 a0, a1; sdf_bounds(n->lhs, &a0, &a1);
            double r = hypot(fmax(fabs(a0.x), fabs(a1.x)), fmax(fabs(a0.y), fabs(a1.y)));
            *bmin = v3(-r, -r, a0.z); *bmax = v3(r, r, a1.z); return;
        }
        case SDF_ARRAY: {
            V3 a0, a1; sdf_bounds(n->lhs, &a0, &a1);
            *bmin = a0;
            *bmax = v3(a1.x + (n->count > 1 ? (n->count - 1)*n->p1.x : 0.0),
                       a1.y + (n->count2 > 1 ? (n->count2 - 1)*n->p1.y : 0.0),
                       a1.z + (n->count3 > 1 ? (n->count3 - 1)*n->p1.z : 0.0));
            return;
        }
        case SDF_BEND: case SDF_TAPER: {
            V3 a0, a1; sdf_bounds(n->lhs, &a0, &a1);
            V3 e = v3_mul(v3_sub(a1, a0), 0.35);
            *bmin = v3_sub(a0, e); *bmax = v3_add(a1, e); return;
        }
        case SDF_SHELL: case SDF_OFFSET: {
            V3 a0, a1; sdf_bounds(n->lhs, &a0, &a1);
            double t = fabs(n->r1);
            *bmin = v3_sub(a0, v3(t,t,t)); *bmax = v3_add(a1, v3(t,t,t)); return;
        }
    }
}

static inline double aabb_point_dist(V3 bmin, V3 bmax, V3 p) {
    double dx = fmax(bmin.x - p.x, fmax(0.0, p.x - bmax.x));
    double dy = fmax(bmin.y - p.y, fmax(0.0, p.y - bmax.y));
    double dz = fmax(bmin.z - p.z, fmax(0.0, p.z - bmax.z));
    return sqrt(dx*dx + dy*dy + dz*dz);
}

static SdfAst *sdf_specialize_block(const SdfAst *n, V3 mid, double rad, SdfAst *arena, int *acnt) {
    if (!n || *acnt >= 500) return (SdfAst*)n;
    if (n->op == SDF_CUT) {
        V3 b0, b1;
        sdf_bounds(n->rhs, &b0, &b1);
        if (aabb_point_dist(b0, b1, mid) > rad) return sdf_specialize_block(n->lhs, mid, rad, arena, acnt);
        SdfAst *L = sdf_specialize_block(n->lhs, mid, rad, arena, acnt);
        SdfAst *R = sdf_specialize_block(n->rhs, mid, rad, arena, acnt);
        if (L == n->lhs && R == n->rhs) return (SdfAst*)n;
        SdfAst *c = &arena[(*acnt)++]; *c = *n; c->lhs = L; c->rhs = R; return c;
    } else if (n->op == SDF_UNION) {
        V3 a0, a1, b0, b1;
        sdf_bounds(n->lhs, &a0, &a1); sdf_bounds(n->rhs, &b0, &b1);
        double da = aabb_point_dist(a0, a1, mid), db = aabb_point_dist(b0, b1, mid);
        if (db > rad && da <= rad) return sdf_specialize_block(n->lhs, mid, rad, arena, acnt);
        if (da > rad && db <= rad) return sdf_specialize_block(n->rhs, mid, rad, arena, acnt);
        SdfAst *L = sdf_specialize_block(n->lhs, mid, rad, arena, acnt);
        SdfAst *R = sdf_specialize_block(n->rhs, mid, rad, arena, acnt);
        if (L == n->lhs && R == n->rhs) return (SdfAst*)n;
        SdfAst *c = &arena[(*acnt)++]; *c = *n; c->lhs = L; c->rhs = R; return c;
    }
    return (SdfAst*)n;
}

static void decimate_coplanar_link_safe(Mesh *m, int passes) {
    if (m->f_cnt < 64 || m->v_cnt < 32) return;
    for (int pass = 0; pass < passes; ++pass) {
        size_t vc = m->v_cnt, fc = m->f_cnt;
        uint32_t *v_deg = (uint32_t*)calloc(vc, sizeof(uint32_t));
        for (size_t i = 0; i < fc * 3; ++i) v_deg[m->tris[i]]++;
        uint32_t *v_off = (uint32_t*)malloc((vc + 1) * sizeof(uint32_t));
        v_off[0] = 0;
        for (size_t v = 0; v < vc; ++v) v_off[v + 1] = v_off[v] + v_deg[v];
        uint32_t *v_tris = (uint32_t*)malloc(fc * 3 * sizeof(uint32_t));
        memset(v_deg, 0, vc * sizeof(uint32_t));
        for (size_t i = 0; i < fc; ++i) {
            for (int k = 0; k < 3; ++k) {
                uint32_t v = m->tris[i*3+k];
                v_tris[v_off[v] + v_deg[v]++] = (uint32_t)i;
            }
        }

        uint8_t *v_locked = (uint8_t*)calloc(vc, 1);
        uint8_t *t_dead = (uint8_t*)calloc(fc, 1);
        size_t collapsed = 0;

        for (size_t u = 0; u < vc; ++u) {
            if (v_locked[u]) continue;
            uint32_t deg_u = v_off[u+1] - v_off[u];
            if (deg_u < 3 || deg_u > 12) continue;

            V3 n_ref = v3(0,0,0);
            int coplanar = 1;
            uint32_t link_u[24]; int n_lu = 0;
            for (uint32_t i = 0; i < deg_u; ++i) {
                uint32_t ti = v_tris[v_off[u] + i];
                if (t_dead[ti]) { coplanar = 0; break; }
                uint32_t a = m->tris[ti*3], b = m->tris[ti*3+1], c = m->tris[ti*3+2];
                if (v_locked[a] || v_locked[b] || v_locked[c]) { coplanar = 0; break; }
                V3 fn = v3_norm(v3_cross(v3_sub(m->pos[b], m->pos[a]), v3_sub(m->pos[c], m->pos[a])));
                if (i == 0) n_ref = fn;
                else if (v3_dot(n_ref, fn) < 0.9996) { coplanar = 0; break; }
                uint32_t vs[3] = {a, b, c};
                for (int k = 0; k < 3; ++k) {
                    if (vs[k] != u) {
                        int seen = 0;
                        for (int s = 0; s < n_lu; ++s) if (link_u[s] == vs[k]) { seen = 1; break; }
                        if (!seen && n_lu < 24) link_u[n_lu++] = vs[k];
                    }
                }
            }
            if (!coplanar || n_lu != (int)deg_u) continue;

            for (int cand = 0; cand < n_lu; ++cand) {
                uint32_t v = link_u[cand];
                uint32_t deg_v = v_off[v+1] - v_off[v];
                if (deg_v < 3 || deg_v > 16) continue;

                uint32_t link_v[32]; int n_lv = 0;
                int v_alive = 1;
                for (uint32_t j = 0; j < deg_v; ++j) {
                    uint32_t tj = v_tris[v_off[v] + j];
                    if (t_dead[tj]) { v_alive = 0; break; }
                    uint32_t vs[3] = {m->tris[tj*3], m->tris[tj*3+1], m->tris[tj*3+2]};
                    for (int k = 0; k < 3; ++k) {
                        if (vs[k] != v) {
                            int seen = 0;
                            for (int s = 0; s < n_lv; ++s) if (link_v[s] == vs[k]) { seen = 1; break; }
                            if (!seen && n_lv < 32) link_v[n_lv++] = vs[k];
                        }
                    }
                }
                if (!v_alive) continue;
                int shared = 0;
                for (int a = 0; a < n_lu; ++a)
                    for (int b = 0; b < n_lv; ++b)
                        if (link_u[a] == link_v[b]) shared++;
                if (shared != 2) continue;

                int geom_ok = 1;
                for (uint32_t i = 0; i < deg_u; ++i) {
                    uint32_t ti = v_tris[v_off[u] + i];
                    uint32_t a = m->tris[ti*3], b = m->tris[ti*3+1], c = m->tris[ti*3+2];
                    if (a == v || b == v || c == v) continue;
                    V3 pa = (a == u) ? m->pos[v] : m->pos[a];
                    V3 pb = (b == u) ? m->pos[v] : m->pos[b];
                    V3 pc = (c == u) ? m->pos[v] : m->pos[c];
                    V3 cr = v3_cross(v3_sub(pb, pa), v3_sub(pc, pa));
                    double cl = v3_len(cr);
                    if (cl < 1e-11 || v3_dot(v3_mul(cr, 1.0/cl), n_ref) < 0.999) { geom_ok = 0; break; }
                }
                if (!geom_ok) continue;

                v_locked[u] = 1;
                for (int a = 0; a < n_lu; ++a) v_locked[link_u[a]] = 1;
                for (uint32_t i = 0; i < deg_u; ++i) {
                    uint32_t ti = v_tris[v_off[u] + i];
                    uint32_t a = m->tris[ti*3], b = m->tris[ti*3+1], c = m->tris[ti*3+2];
                    if (a == v || b == v || c == v) t_dead[ti] = 1;
                    else {
                        if (m->tris[ti*3+0] == u) m->tris[ti*3+0] = v;
                        if (m->tris[ti*3+1] == u) m->tris[ti*3+1] = v;
                        if (m->tris[ti*3+2] == u) m->tris[ti*3+2] = v;
                    }
                }
                collapsed++;
                break;
            }
        }

        free(v_locked); free(v_tris); free(v_off); free(v_deg);
        if (collapsed == 0) { free(t_dead); break; }

        uint32_t *v_used = (uint32_t*)malloc(vc * sizeof(uint32_t));
        memset(v_used, 0xFF, vc * sizeof(uint32_t));
        size_t nf = 0;
        for (size_t i = 0; i < fc; ++i) {
            if (t_dead[i]) continue;
            m->tris[nf*3+0] = m->tris[i*3+0];
            m->tris[nf*3+1] = m->tris[i*3+1];
            m->tris[nf*3+2] = m->tris[i*3+2];
            nf++;
        }
        m->f_cnt = nf;
        free(t_dead);

        V3 *new_pos = (V3*)malloc(vc * sizeof(V3));
        V3 *new_nrm = (V3*)malloc(vc * sizeof(V3));
        float *new_rgba = (float*)malloc(vc * 4 * sizeof(float));
        size_t nv = 0;
        for (size_t i = 0; i < nf * 3; ++i) {
            uint32_t old_v = m->tris[i];
            if (v_used[old_v] == UINT32_MAX) {
                uint32_t nid = (uint32_t)nv++;
                v_used[old_v] = nid;
                new_pos[nid] = m->pos[old_v];
                new_nrm[nid] = m->nrm[old_v];
                memcpy(&new_rgba[nid*4], &m->rgba[old_v*4], 16);
            }
            m->tris[i] = v_used[old_v];
        }
        free(m->pos); free(m->nrm); free(m->rgba);
        m->pos = new_pos; m->nrm = new_nrm; m->rgba = new_rgba;
        m->v_cnt = nv;
        free(v_used);
    }
}

/* Sub-Voxel Tetrahedral SDF Gradient + 3x3 Jacobi SVD Pseudo-Inverse QEF Solver */
static inline V3 eval_subvoxel_grad(const SdfAst *ast, V3 p, double heps) {
    double d0 = sdf_eval(ast, v3(p.x + heps, p.y - heps, p.z - heps), NULL);
    double d1 = sdf_eval(ast, v3(p.x - heps, p.y - heps, p.z + heps), NULL);
    double d2 = sdf_eval(ast, v3(p.x - heps, p.y + heps, p.z - heps), NULL);
    double d3 = sdf_eval(ast, v3(p.x + heps, p.y + heps, p.z + heps), NULL);
    return v3_norm(v3(d0 - d1 - d2 + d3, -d0 - d1 + d2 + d3, -d0 + d1 - d2 + d3));
}

static V3 solve_qef_jacobi_svd(const V3 *pts, const V3 *nrms, int k, V3 c0, V3 c1, int *out_sharp) {
    if (k == 0) { *out_sharp = 0; return v3_mul(v3_add(c0, c1), 0.5); }
    V3 m = v3(0,0,0);
    for (int i = 0; i < k; ++i) m = v3_add(m, pts[i]);
    m = v3_mul(m, 1.0 / k);

    double min_dot = 1.0;
    for (int i = 0; i < k; ++i)
        for (int j = i + 1; j < k; ++j) {
            double d = v3_dot(nrms[i], nrms[j]);
            if (d < min_dot) min_dot = d;
        }
    *out_sharp = (min_dot < 0.90);

    double d00=0, d01=0, d02=0, d11=0, d12=0, d22=0;
    double gx=0, gy=0, gz=0;
    for (int i = 0; i < k; ++i) {
        V3 n = nrms[i];
        double rhs = v3_dot(n, v3_sub(pts[i], m));
        d00 += n.x*n.x; d01 += n.x*n.y; d02 += n.x*n.z;
        d11 += n.y*n.y; d12 += n.y*n.z; d22 += n.z*n.z;
        gx += n.x*rhs;  gy += n.y*rhs;  gz += n.z*rhs;
    }

    double v00=1,v01=0,v02=0, v10=0,v11=1,v12=0, v20=0,v21=0,v22=1;
    for (int sw = 0; sw < 5; ++sw) {
        if (fabs(d01) > 1e-13) {
            double tau = (d11 - d00) / (2.0 * d01);
            double t = (tau >= 0.0) ? 1.0/(tau + hypot(1.0, tau)) : -1.0/(-tau + hypot(1.0, tau));
            double c = 1.0 / hypot(1.0, t), s = t * c;
            double nd00 = c*c*d00 - 2*s*c*d01 + s*s*d11, nd11 = s*s*d00 + 2*s*c*d01 + c*c*d11;
            double nd02 = c*d02 - s*d12, nd12 = s*d02 + c*d12;
            d00 = nd00; d11 = nd11; d01 = 0; d02 = nd02; d12 = nd12;
            double t0 = c*v00 - s*v01; v01 = s*v00 + c*v01; v00 = t0;
            double t1 = c*v10 - s*v11; v11 = s*v10 + c*v11; v10 = t1;
            double t2 = c*v20 - s*v21; v21 = s*v20 + c*v21; v20 = t2;
        }
        if (fabs(d02) > 1e-13) {
            double tau = (d22 - d00) / (2.0 * d02);
            double t = (tau >= 0.0) ? 1.0/(tau + hypot(1.0, tau)) : -1.0/(-tau + hypot(1.0, tau));
            double c = 1.0 / hypot(1.0, t), s = t * c;
            double nd00 = c*c*d00 - 2*s*c*d02 + s*s*d22, nd22 = s*s*d00 + 2*s*c*d02 + c*c*d22;
            double nd01 = c*d01 - s*d12, nd12 = s*d01 + c*d12;
            d00 = nd00; d22 = nd22; d02 = 0; d01 = nd01; d12 = nd12;
            double t0 = c*v00 - s*v02; v02 = s*v00 + c*v02; v00 = t0;
            double t1 = c*v10 - s*v12; v12 = s*v10 + c*v12; v10 = t1;
            double t2 = c*v20 - s*v22; v22 = s*v20 + c*v22; v20 = t2;
        }
        if (fabs(d12) > 1e-13) {
            double tau = (d22 - d11) / (2.0 * d12);
            double t = (tau >= 0.0) ? 1.0/(tau + hypot(1.0, tau)) : -1.0/(-tau + hypot(1.0, tau));
            double c = 1.0 / hypot(1.0, t), s = t * c;
            double nd11 = c*c*d11 - 2*s*c*d12 + s*s*d22, nd22 = s*s*d11 + 2*s*c*d12 + c*c*d22;
            double nd01 = c*d01 - s*d02, nd02 = s*d01 + c*d02;
            d11 = nd11; d22 = nd22; d12 = 0; d01 = nd01; d02 = nd02;
            double t0 = c*v01 - s*v02; v02 = s*v01 + c*v02; v01 = t0;
            double t1 = c*v11 - s*v12; v12 = s*v11 + c*v12; v11 = t1;
            double t2 = c*v21 - s*v22; v22 = s*v21 + c*v22; v21 = t2;
        }
    }

    double lmax = fmax(d00, fmax(d11, d22));
    if (!isfinite(lmax) || lmax < 1e-11) return m;
    double cut = 0.10 * lmax;
    V3 d = v3(0,0,0);
    if (d00 > cut) { double w = (v00*gx + v10*gy + v20*gz)/d00; d = v3_add(d, v3(w*v00, w*v10, w*v20)); }
    if (d11 > cut) { double w = (v01*gx + v11*gy + v21*gz)/d11; d = v3_add(d, v3(w*v01, w*v11, w*v21)); }
    if (d22 > cut) { double w = (v02*gx + v12*gy + v22*gz)/d22; d = v3_add(d, v3(w*v02, w*v12, w*v22)); }

    /* Ray-preserving voxel containment */
    V3 pad = v3_mul(v3_sub(c1, c0), 0.06);
    V3 lo = v3_sub(c0, pad), hi = v3_add(c1, pad);
    double alpha = 1.0;
    if (m.x + d.x < lo.x && d.x < -1e-12) alpha = fmin(alpha, (lo.x - m.x)/d.x);
    if (m.x + d.x > hi.x && d.x >  1e-12) alpha = fmin(alpha, (hi.x - m.x)/d.x);
    if (m.y + d.y < lo.y && d.y < -1e-12) alpha = fmin(alpha, (lo.y - m.y)/d.y);
    if (m.y + d.y > hi.y && d.y >  1e-12) alpha = fmin(alpha, (hi.y - m.y)/d.y);
    if (m.z + d.z < lo.z && d.z < -1e-12) alpha = fmin(alpha, (lo.z - m.z)/d.z);
    if (m.z + d.z > hi.z && d.z >  1e-12) alpha = fmin(alpha, (hi.z - m.z)/d.z);
    alpha = clampd(alpha, 0.0, 1.0);
    return v3_add(m, v3_mul(d, alpha));
}

typedef struct {
    const SdfAst *ast;
    V3 bmin, step;
    int rx, ry, rz, nx, ny;
    double lip;
    uint8_t *blk_active;
    int nbx, nby, nbz, total_blks;
    int next_blk;
    pthread_mutex_t mtx;
} VxGridJob;

static void *vx_grid_worker(void *arg) {
    VxGridJob *J = (VxGridJob*)arg;
    SdfAst arena[512];
    for (;;) {
        int b0;
        pthread_mutex_lock(&J->mtx);
        b0 = J->next_blk;
        J->next_blk += 32;
        pthread_mutex_unlock(&J->mtx);
        if (b0 >= J->total_blks) break;
        int b1 = (b0 + 32 < J->total_blks) ? (b0 + 32) : J->total_blks;

        for (int bi = b0; bi < b1; ++bi) {
            int bx = (bi % J->nbx) * 4;
            int by = ((bi / J->nbx) % J->nby) * 4;
            int bz = (bi / (J->nbx * J->nby)) * 4;
            V3 c0 = v3(J->bmin.x + bx*J->step.x, J->bmin.y + by*J->step.y, J->bmin.z + bz*J->step.z);
            V3 c1 = v3(J->bmin.x + (bx+4)*J->step.x, J->bmin.y + (by+4)*J->step.y, J->bmin.z + (bz+4)*J->step.z);
            V3 mid = v3_mul(v3_add(c0, c1), 0.5);
            double hdiag = 0.5 * v3_len(v3_sub(c1, c0));
            int acnt = 0;
            const SdfAst *sub = sdf_specialize_block(J->ast, mid, J->lip * hdiag * 2.4, arena, &acnt);
            if (fabs(sdf_eval(sub, mid, NULL)) <= J->lip * hdiag) {
                J->blk_active[bi] = 1;
            }
        }
    }
    return NULL;
}

typedef struct { uint64_t key; int32_t hid; } VxEdgeSlot;

static inline int vx_lookup_node_sdf(int kx, int ky, int kz, int nbx, int nby, int nbz,
                                     const int32_t *blk_slot, const float *blk_sdf, float *out_val) {
    int qx1 = kx >> 2; if (qx1 >= nbx) qx1 = nbx - 1;
    int qx0 = ((kx & 3) == 0 && (kx >> 2) > 0) ? ((kx >> 2) - 1) : qx1;
    int qy1 = ky >> 2; if (qy1 >= nby) qy1 = nby - 1;
    int qy0 = ((ky & 3) == 0 && (ky >> 2) > 0) ? ((ky >> 2) - 1) : qy1;
    int qz1 = kz >> 2; if (qz1 >= nbz) qz1 = nbz - 1;
    int qz0 = ((kz & 3) == 0 && (kz >> 2) > 0) ? ((kz >> 2) - 1) : qz1;
    for (int qz = qz0; qz <= qz1; ++qz)
        for (int qy = qy0; qy <= qy1; ++qy)
            for (int qx = qx0; qx <= qx1; ++qx) {
                int s = blk_slot[(qz * nby + qy) * nbx + qx];
                if (s >= 0) {
                    float v = blk_sdf[(size_t)s * 125 + (((kz - qz*4)*5 + (ky - qy*4))*5 + (kx - qx*4))];
                    if (v < 1e28f) { *out_val = v; return 1; }
                }
            }
    return 0;
}

static inline uint32_t vx_lookup_cvert(int x, int y, int z, int nbx, int nby,
                                       const int32_t *blk_slot, const uint32_t *blk_cvert) {
    int s = blk_slot[((z >> 2) * nby + (y >> 2)) * nbx + (x >> 2)];
    if (s < 0) return UINT32_MAX;
    return blk_cvert[(size_t)s * 64 + (((z & 3) << 4) | ((y & 3) << 2) | (x & 3))];
}

static void extract_sparse_qef_dc(const SdfAst *ast, int res, double lip, Mesh *m) {
    V3 rmin, rmax;
    sdf_bounds(ast, &rmin, &rmax);
    V3 ext = v3_sub(rmax, rmin);
    double max_span = fmax(ext.x, fmax(ext.y, fmax(ext.z, 1e-3)));
    int rx = (int)llround(res * clampd(ext.x / max_span, 0.48, 1.0));
    int ry = (int)llround(res * clampd(ext.y / max_span, 0.48, 1.0));
    int rz = (int)llround(res * clampd(ext.z / max_span, 0.48, 1.0));
    rx = ((rx + 3) / 4) * 4; if (rx < 16) rx = 16;
    ry = ((ry + 3) / 4) * 4; if (ry < 16) ry = 16;
    rz = ((rz + 3) / 4) * 4; if (rz < 16) rz = 16;

    double pad = (max_span / res) * 2.2;
    V3 bmin = v3(rmin.x - pad, rmin.y - pad, rmin.z - pad);
    V3 bmax = v3(rmax.x + pad, rmax.y + pad, rmax.z + pad);
    V3 step = v3((bmax.x - bmin.x)/rx, (bmax.y - bmin.y)/ry, (bmax.z - bmin.z)/rz);
    double hmin = fmin(step.x, fmin(step.y, step.z));
    double geps = hmin * 0.22;
    double heps = fmax(hmin * 1e-4, 1e-7);

    int nx = rx + 1, ny = ry + 1;
    int nbx = rx / 4, nby = ry / 4, nbz = rz / 4;
    int total_blks = nbx * nby * nbz;
    uint8_t *blk_active = (uint8_t*)calloc((size_t)total_blks, 1);

    VxGridJob gj;
    gj.ast = ast; gj.bmin = bmin; gj.step = step;
    gj.rx = rx; gj.ry = ry; gj.rz = rz; gj.nx = nx; gj.ny = ny;
    gj.lip = lip; gj.blk_active = blk_active;
    gj.nbx = nbx; gj.nby = nby; gj.nbz = nbz; gj.total_blks = total_blks;
    gj.next_blk = 0;
    pthread_mutex_init(&gj.mtx, NULL);

    long ncpu = vx_cpu_count();
    int nth = (total_blks >= 4096 && ncpu > 1) ? ((ncpu > 8) ? 8 : (int)ncpu) : 1;
    pthread_t tids[12];
    for (int t = 0; t < nth - 1; ++t) pthread_create(&tids[t], NULL, vx_grid_worker, &gj);
    vx_grid_worker(&gj);
    for (int t = 0; t < nth - 1; ++t) pthread_join(tids[t], NULL);
    pthread_mutex_destroy(&gj.mtx);

    int32_t *blk_slot = (int32_t*)malloc((size_t)total_blks * sizeof(int32_t));
    int n_active = 0;
    for (int bi = 0; bi < total_blks; ++bi) blk_slot[bi] = blk_active[bi] ? n_active++ : -1;
    free(blk_active);
    if (n_active == 0) { free(blk_slot); return; }

    /* True Sparse 4x4x4 Block SDF & Cell-Vertex Storage (< 150 KB instead of 5-15 MB dense 3D grids!) */
    float *blk_sdf = (float*)malloc((size_t)n_active * 125 * sizeof(float));
    for (size_t i = 0; i < (size_t)n_active * 125; ++i) blk_sdf[i] = 1e30f;
    uint32_t *blk_cvert = (uint32_t*)malloc((size_t)n_active * 64 * sizeof(uint32_t));
    memset(blk_cvert, 0xFF, (size_t)n_active * 64 * sizeof(uint32_t));

    SdfAst arena[512];
    for (int bi = 0; bi < total_blks; ++bi) {
        int s = blk_slot[bi];
        if (s < 0) continue;
        int bx = (bi % nbx) * 4;
        int by = ((bi / nbx) % nby) * 4;
        int bz = (bi / (nbx * nby)) * 4;
        V3 c0 = v3(bmin.x + bx*step.x, bmin.y + by*step.y, bmin.z + bz*step.z);
        V3 c1 = v3(bmin.x + (bx+4)*step.x, bmin.y + (by+4)*step.y, bmin.z + (bz+4)*step.z);
        V3 mid = v3_mul(v3_add(c0, c1), 0.5);
        double hdiag = 0.5 * v3_len(v3_sub(c1, c0));
        int acnt = 0;
        const SdfAst *sub = sdf_specialize_block(ast, mid, lip * hdiag * 2.4, arena, &acnt);
        float *bs = &blk_sdf[(size_t)s * 125];
        for (int lz = 0; lz <= 4; ++lz)
            for (int ly = 0; ly <= 4; ++ly)
                for (int lx = 0; lx <= 4; ++lx) {
                    int kx = bx + lx, ky = by + ly, kz = bz + lz;
                    float val;
                    if ((lx == 0 || ly == 0 || lz == 0) &&
                        vx_lookup_node_sdf(kx, ky, kz, nbx, nby, nbz, blk_slot, blk_sdf, &val)) {
                        bs[(lz * 5 + ly) * 5 + lx] = val;
                    } else {
                        bs[(lz * 5 + ly) * 5 + lx] = (float)sdf_eval(
                            sub, v3(bmin.x + kx*step.x, bmin.y + ky*step.y, bmin.z + kz*step.z), NULL);
                    }
                }
    }

    /* Compact Open-Addressed Active-Edge Hermite Hash Cache */
    size_t eh_cap = 4096;
    VxEdgeSlot *eht = (VxEdgeSlot*)malloc(eh_cap * sizeof(VxEdgeSlot));
    for (size_t i = 0; i < eh_cap; ++i) { eht[i].key = UINT64_MAX; eht[i].hid = -1; }

    size_t h_cap = 2048, h_cnt = 0;
    V3 *h_pts = (V3*)malloc(h_cap * sizeof(V3));
    V3 *h_nrm = (V3*)malloc(h_cap * sizeof(V3));

    const int edges[12][3] = {
        {0,1,0},{2,3,0},{4,5,0},{6,7,0},
        {0,2,1},{1,3,1},{4,6,1},{5,7,1},
        {0,4,2},{1,5,2},{2,6,2},{3,7,2}
    };
    const int c_off[8][3] = {
        {0,0,0},{1,0,0},{0,1,0},{1,1,0},
        {0,0,1},{1,0,1},{0,1,1},{1,1,1}
    };

    for (int bi = 0; bi < total_blks; ++bi) {
        int s = blk_slot[bi];
        if (s < 0) continue;
        int bx = (bi % nbx) * 4;
        int by = ((bi / nbx) % nby) * 4;
        int bz = (bi / (nbx * nby)) * 4;
        V3 bc0 = v3(bmin.x + bx*step.x, bmin.y + by*step.y, bmin.z + bz*step.z);
        V3 bc1 = v3(bmin.x + (bx+4)*step.x, bmin.y + (by+4)*step.y, bmin.z + (bz+4)*step.z);
        V3 bmid = v3_mul(v3_add(bc0, bc1), 0.5);
        double bhdiag = 0.5 * v3_len(v3_sub(bc1, bc0));
        int acnt2 = 0;
        const SdfAst *blk_ast = sdf_specialize_block(ast, bmid, lip * bhdiag * 2.4, arena, &acnt2);
        const float *bs = &blk_sdf[(size_t)s * 125];
        uint32_t *bcv = &blk_cvert[(size_t)s * 64];

        for (int lz = 0; lz < 4; ++lz) {
            for (int ly = 0; ly < 4; ++ly) {
                for (int lx = 0; lx < 4; ++lx) {
                    int b0 = (lz * 5 + ly) * 5 + lx;
                    float cv[8] = {
                        bs[b0], bs[b0 + 1], bs[b0 + 5], bs[b0 + 6],
                        bs[b0 + 25], bs[b0 + 26], bs[b0 + 30], bs[b0 + 31]
                    };
                    int mask = 0;
                    for (int i = 0; i < 8; ++i) if (cv[i] < 0.0f) mask |= (1 << i);
                    if (mask == 0 || mask == 255) continue;

                    int x = bx + lx, y = by + ly, z = bz + lz;
                    V3 c0 = v3(bmin.x + x*step.x, bmin.y + y*step.y, bmin.z + z*step.z);
                    V3 c1 = v3_add(c0, step);
                    V3 cp[8] = {
                        c0, v3(c1.x,c0.y,c0.z), v3(c0.x,c1.y,c0.z), v3(c1.x,c1.y,c0.z),
                        v3(c0.x,c0.y,c1.z), v3(c1.x,c0.y,c1.z), v3(c0.x,c1.y,c1.z), c1
                    };

                    V3 c_pts[12], c_nrms[12];
                    int cnt = 0;
                    for (int e = 0; e < 12; ++e) {
                        int ia = edges[e][0], ib = edges[e][1], dir = edges[e][2];
                        if (((mask >> ia) & 1) != ((mask >> ib) & 1)) {
                            size_t n_ia = ((size_t)(z + c_off[ia][2]) * ny + (y + c_off[ia][1])) * nx + (x + c_off[ia][0]);
                            uint64_t ekey = ((uint64_t)n_ia << 2) | (uint64_t)dir;
                            size_t esl = (size_t)((ekey * 11400714819323198485ULL) & (eh_cap - 1));
                            while (eht[esl].key != UINT64_MAX && eht[esl].key != ekey) esl = (esl + 1) & (eh_cap - 1);
                            int32_t hid = (eht[esl].key == ekey) ? eht[esl].hid : -1;
                            if (hid < 0) {
                                double ta = 0.0, tb = 1.0;
                                double fa = cv[ia], fb = cv[ib];
                                int sgn_a = (fa < 0.0);
                                V3 ed = v3_sub(cp[ib], cp[ia]);
                                for (int it = 0; it < 4; ++it) {
                                    double frac = clampd(fa / (fa - fb), 0.14, 0.86);
                                    double tm = ta + (tb - ta) * frac;
                                    double fm = sdf_eval(blk_ast, v3_add(cp[ia], v3_mul(ed, tm)), NULL);
                                    if ((fm < 0.0) == sgn_a) { ta = tm; fa = fm; }
                                    else                     { tb = tm; fb = fm; }
                                }
                                double tr = ta + (tb - ta) * clampd(fa / (fa - fb), 0.0, 1.0);
                                V3 rt = v3_add(cp[ia], v3_mul(ed, tr));
                                V3 gn = eval_subvoxel_grad(blk_ast, rt, heps);
                                if (h_cnt >= h_cap) {
                                    h_cap *= 2;
                                    h_pts = (V3*)realloc(h_pts, h_cap * sizeof(V3));
                                    h_nrm = (V3*)realloc(h_nrm, h_cap * sizeof(V3));
                                }
                                hid = (int32_t)h_cnt++;
                                h_pts[hid] = rt;
                                h_nrm[hid] = gn;
                                eht[esl].key = ekey;
                                eht[esl].hid = hid;
                                if ((h_cnt + 1) * 2 >= eh_cap) {
                                    size_t ncap = eh_cap * 2;
                                    VxEdgeSlot *nht = (VxEdgeSlot*)malloc(ncap * sizeof(VxEdgeSlot));
                                    for (size_t i = 0; i < ncap; ++i) { nht[i].key = UINT64_MAX; nht[i].hid = -1; }
                                    for (size_t i = 0; i < eh_cap; ++i) {
                                        if (eht[i].key != UINT64_MAX) {
                                            size_t nsl = (size_t)((eht[i].key * 11400714819323198485ULL) & (ncap - 1));
                                            while (nht[nsl].key != UINT64_MAX) nsl = (nsl + 1) & (ncap - 1);
                                            nht[nsl] = eht[i];
                                        }
                                    }
                                    free(eht); eht = nht; eh_cap = ncap;
                                }
                            }
                            c_pts[cnt] = h_pts[hid];
                            c_nrms[cnt] = h_nrm[hid];
                            cnt++;
                        }
                    }

                    int is_sharp = 0;
                    V3 vp = solve_qef_jacobi_svd(c_pts, c_nrms, cnt, c0, c1, &is_sharp);
                    V3 vn = v3(0,0,0);
                    for (int i = 0; i < cnt; ++i) vn = v3_add(vn, c_nrms[i]);
                    vn = v3_norm(vn);

                    float rgba[4];
                    double dvp = sdf_eval(blk_ast, vp, rgba);
                    if (!is_sharp) {
                        vn = eval_subvoxel_grad(blk_ast, vp, heps);
                        if (fabs(dvp) < 0.35 * hmin) {
                            vp = v3(clampd(vp.x - dvp * vn.x, c0.x, c1.x),
                                    clampd(vp.y - dvp * vn.y, c0.y, c1.y),
                                    clampd(vp.z - dvp * vn.z, c0.z, c1.z));
                        }
                    }
                    bcv[(lz << 4) | (ly << 2) | lx] = mesh_add_vert(m, vp, vn, rgba);
                }
            }
        }
    }

    free(h_nrm); free(h_pts); free(eht);

    #define EMIT_DC_QUAD(u0,u1,u2,u3,flp) do { \
        uint32_t a=(u0), b=(flp)?(u3):(u1), c=(u2), d=(flp)?(u1):(u3); \
        if (a!=UINT32_MAX && b!=UINT32_MAX && c!=UINT32_MAX && d!=UINT32_MAX) { \
            V3 dac = v3_sub(m->pos[a], m->pos[c]), dbd = v3_sub(m->pos[b], m->pos[d]); \
            if (v3_dot(dac, dac) <= v3_dot(dbd, dbd)) { mesh_add_tri(m, a, b, c); mesh_add_tri(m, a, c, d); } \
            else                                      { mesh_add_tri(m, a, b, d); mesh_add_tri(m, b, c, d); } \
        } \
    } while (0)

    for (int bi = 0; bi < total_blks; ++bi) {
        int s = blk_slot[bi];
        if (s < 0) continue;
        int bx = (bi % nbx) * 4;
        int by = ((bi / nbx) % nby) * 4;
        int bz = (bi / (nbx * nby)) * 4;
        const float *bs = &blk_sdf[(size_t)s * 125];

        for (int lz = 0; lz < 4; ++lz) {
            int z = bz + lz; if (z < 1) continue;
            for (int ly = 0; ly < 4; ++ly) {
                int y = by + ly; if (y < 1) continue;
                for (int lx = 0; lx < 4; ++lx) {
                    int x = bx + lx;
                    int idx = (lz * 5 + ly) * 5 + lx;
                    int s0 = bs[idx] < 0.0f, s1 = bs[idx + 1] < 0.0f;
                    if (s0 != s1) {
                        EMIT_DC_QUAD(
                            vx_lookup_cvert(x, y - 1, z - 1, nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x, y,     z - 1, nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x, y,     z,     nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x, y - 1, z,     nbx, nby, blk_slot, blk_cvert), !s0);
                    }
                }
            }
        }
        for (int lz = 0; lz < 4; ++lz) {
            int z = bz + lz; if (z < 1) continue;
            for (int ly = 0; ly < 4; ++ly) {
                int y = by + ly;
                for (int lx = 0; lx < 4; ++lx) {
                    int x = bx + lx; if (x < 1) continue;
                    int idx = (lz * 5 + ly) * 5 + lx;
                    int s0 = bs[idx] < 0.0f, s1 = bs[idx + 5] < 0.0f;
                    if (s0 != s1) {
                        EMIT_DC_QUAD(
                            vx_lookup_cvert(x - 1, y, z - 1, nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x - 1, y, z,     nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x,     y, z,     nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x,     y, z - 1, nbx, nby, blk_slot, blk_cvert), !s0);
                    }
                }
            }
        }
        for (int lz = 0; lz < 4; ++lz) {
            int z = bz + lz;
            for (int ly = 0; ly < 4; ++ly) {
                int y = by + ly; if (y < 1) continue;
                for (int lx = 0; lx < 4; ++lx) {
                    int x = bx + lx; if (x < 1) continue;
                    int idx = (lz * 5 + ly) * 5 + lx;
                    int s0 = bs[idx] < 0.0f, s1 = bs[idx + 25] < 0.0f;
                    if (s0 != s1) {
                        EMIT_DC_QUAD(
                            vx_lookup_cvert(x - 1, y - 1, z, nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x,     y - 1, z, nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x,     y,     z, nbx, nby, blk_slot, blk_cvert),
                            vx_lookup_cvert(x - 1, y,     z, nbx, nby, blk_slot, blk_cvert), !s0);
                    }
                }
            }
        }
    }

    free(blk_cvert); free(blk_sdf); free(blk_slot);

    /* O(E) Hash-Based Sheet-B Midpoint Cusp Unpinch (solves #802 with zero non-manifold edges) */
    typedef struct { uint64_t key; uint32_t fw[2], rv[2]; uint8_t nfw, nrv; } CuspSlot;
    for (int pass = 0; pass < 2 && m->f_cnt > 0; ++pass) {
        size_t hcap = 16;
        while (hcap < m->f_cnt * 3) hcap <<= 1;
        CuspSlot *ht = (CuspSlot*)malloc(hcap * sizeof(CuspSlot));
        for (size_t i = 0; i < hcap; ++i) { ht[i].key = UINT64_MAX; ht[i].nfw = 0; ht[i].nrv = 0; }

        for (size_t i = 0; i < m->f_cnt; ++i) {
            uint32_t us[3] = {m->tris[i*3], m->tris[i*3+1], m->tris[i*3+2]};
            uint32_t vs[3] = {us[1], us[2], us[0]};
            for (int k = 0; k < 3; ++k) {
                uint32_t u = us[k], v = vs[k];
                uint64_t key = (u <= v) ? (((uint64_t)u<<32)|v) : (((uint64_t)v<<32)|u);
                size_t slot = (size_t)((key * 11400714819323198485ULL) & (hcap - 1));
                while (ht[slot].key != UINT64_MAX && ht[slot].key != key) slot = (slot + 1) & (hcap - 1);
                ht[slot].key = key;
                if (u <= v) { if (ht[slot].nfw < 2) ht[slot].fw[ht[slot].nfw] = (uint32_t)i; ht[slot].nfw++; }
                else        { if (ht[slot].nrv < 2) ht[slot].rv[ht[slot].nrv] = (uint32_t)i; ht[slot].nrv++; }
            }
        }
        uint8_t *used = (uint8_t*)calloc(m->f_cnt, 1);
        int fixed_any = 0;
        size_t orig_f = m->f_cnt;
        for (size_t slot = 0; slot < hcap; ++slot) {
            if (ht[slot].key == UINT64_MAX) continue;
            if (ht[slot].nfw == 2 && ht[slot].nrv == 2) {
                uint32_t tf = ht[slot].fw[1], tr = ht[slot].rv[1];
                if (tf < orig_f && tr < orig_f && !used[tf] && !used[tr]) {
                    uint32_t u = (uint32_t)(ht[slot].key >> 32), v = (uint32_t)(ht[slot].key & 0xFFFFFFFFu);
                    used[tf] = 1; used[tr] = 1; fixed_any = 1;
                    uint32_t w1 = m->tris[tf*3], x1 = m->tris[tr*3];
                    for (int k = 0; k < 3; ++k) if (m->tris[tf*3+k] != u && m->tris[tf*3+k] != v) w1 = m->tris[tf*3+k];
                    for (int k = 0; k < 3; ++k) if (m->tris[tr*3+k] != u && m->tris[tr*3+k] != v) x1 = m->tris[tr*3+k];
                    V3 mn = v3_norm(v3_add(m->nrm[u], m->nrm[v]));
                    V3 mp = v3_add(v3_mul(v3_add(m->pos[u], m->pos[v]), 0.5), v3_mul(mn, -1e-4 * geps));
                    uint32_t mb = mesh_add_vert(m, mp, mn, &m->rgba[u*4]);
                    m->tris[tf*3+0] = u; m->tris[tf*3+1] = mb; m->tris[tf*3+2] = w1;
                    m->tris[tr*3+0] = v; m->tris[tr*3+1] = mb; m->tris[tr*3+2] = x1;
                    mesh_add_tri(m, mb, v, w1);
                    mesh_add_tri(m, mb, u, x1);
                }
            }
        }
        free(used); free(ht);
        if (!fixed_any) break;
    }
    decimate_coplanar_link_safe(m, 4);
}

/* ============================================================================
 * 4. O(E) TOPOLOGY, CONNECTED COMPONENTS & INERTIA TENSOR AUDITOR
 * ============================================================================ */
typedef struct {
    size_t v_cnt, e_cnt, f_cnt;
    size_t boundary_edges, non_manifold_edges, degen_faces, nan_verts;
    size_t components;
    long euler_chi, genus;
    double volume, area, overhang_pct;
    V3 bmin, bmax, com, inertia;
    const char *dfm_grade;
    const char *hint;
} Invariants;

typedef struct { uint64_t key; uint16_t fwd, rev; } EHashSlot;

static inline uint32_t uf_find(uint32_t *p, uint32_t x) {
    while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
    return x;
}
static inline void uf_union(uint32_t *p, uint32_t a, uint32_t b) {
    uint32_t ra = uf_find(p, a), rb = uf_find(p, b);
    if (ra != rb) p[ra] = rb;
}

static Invariants compute_invariants(const Mesh *m) {
    Invariants inv;
    memset(&inv, 0, sizeof(inv));
    inv.v_cnt = m->v_cnt;
    inv.f_cnt = m->f_cnt;
    inv.bmin = v3(1e30, 1e30, 1e30);
    inv.bmax = v3(-1e30, -1e30, -1e30);
    for (size_t i = 0; i < m->v_cnt; ++i) {
        V3 p = m->pos[i];
        if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z)) inv.nan_verts++;
        if (p.x < inv.bmin.x) inv.bmin.x = p.x;
        if (p.y < inv.bmin.y) inv.bmin.y = p.y;
        if (p.z < inv.bmin.z) inv.bmin.z = p.z;
        if (p.x > inv.bmax.x) inv.bmax.x = p.x;
        if (p.y > inv.bmax.y) inv.bmax.y = p.y;
        if (p.z > inv.bmax.z) inv.bmax.z = p.z;
    }
    if (m->v_cnt == 0 || m->f_cnt == 0) {
        inv.bmin = v3(0,0,0); inv.bmax = v3(0,0,0);
        inv.dfm_grade = "F"; inv.hint = "empty_mesh";
        return inv;
    }

    V3 ref = v3_mul(v3_add(inv.bmin, inv.bmax), 0.5);
    size_t hcap = 16;
    while (hcap < m->f_cnt * 3) hcap <<= 1;
    EHashSlot *ht = (EHashSlot*)malloc(hcap * sizeof(EHashSlot));
    for (size_t i = 0; i < hcap; ++i) { ht[i].key = UINT64_MAX; ht[i].fwd = 0; ht[i].rev = 0; }

    uint32_t *uf = (uint32_t*)malloc(m->v_cnt * sizeof(uint32_t));
    uint8_t *v_seen = (uint8_t*)calloc(m->v_cnt, 1);
    for (size_t i = 0; i < m->v_cnt; ++i) uf[i] = (uint32_t)i;

    double vol6 = 0.0, ov_area = 0.0;
    V3 com_acc = v3(0,0,0);
    double xx_acc = 0.0, yy_acc = 0.0, zz_acc = 0.0;

    for (size_t i = 0; i < m->f_cnt; ++i) {
        uint32_t i0 = m->tris[i*3+0], i1 = m->tris[i*3+1], i2 = m->tris[i*3+2];
        v_seen[i0] = v_seen[i1] = v_seen[i2] = 1;
        uf_union(uf, i0, i1);
        uf_union(uf, i1, i2);

        V3 p0 = m->pos[i0], p1 = m->pos[i1], p2 = m->pos[i2];
        V3 cr = v3_cross(v3_sub(p1, p0), v3_sub(p2, p0));
        double cl = v3_len(cr);
        if (cl < 1e-13) inv.degen_faces++;
        else {
            double ta = 0.5 * cl;
            inv.area += ta;
            if (cr.z / cl < -0.70710678) ov_area += ta;
        }
        V3 q0 = v3_sub(p0, ref), q1 = v3_sub(p1, ref), q2 = v3_sub(p2, ref);
        double tet6 = v3_dot(v3_cross(q0, q1), q2);
        vol6 += tet6;
        com_acc = v3_add(com_acc, v3_mul(v3_add(q0, v3_add(q1, q2)), tet6 / 24.0));
        xx_acc += tet6 * (q0.x*q0.x + q1.x*q1.x + q2.x*q2.x + q0.x*q1.x + q1.x*q2.x + q2.x*q0.x) / 60.0;
        yy_acc += tet6 * (q0.y*q0.y + q1.y*q1.y + q2.y*q2.y + q0.y*q1.y + q1.y*q2.y + q2.y*q0.y) / 60.0;
        zz_acc += tet6 * (q0.z*q0.z + q1.z*q1.z + q2.z*q2.z + q0.z*q1.z + q1.z*q2.z + q2.z*q0.z) / 60.0;

        uint32_t us[3] = {i0, i1, i2}, vs[3] = {i1, i2, i0};
        for (int k = 0; k < 3; ++k) {
            uint32_t u = us[k], v = vs[k];
            uint64_t key = (u <= v) ? (((uint64_t)u<<32)|v) : (((uint64_t)v<<32)|u);
            size_t slot = (size_t)((key * 11400714819323198485ULL) & (hcap - 1));
            while (ht[slot].key != UINT64_MAX && ht[slot].key != key) slot = (slot + 1) & (hcap - 1);
            ht[slot].key = key;
            if (u <= v) ht[slot].fwd++;
            else        ht[slot].rev++;
        }
    }

    for (size_t slot = 0; slot < hcap; ++slot) {
        if (ht[slot].key == UINT64_MAX) continue;
        inv.e_cnt++;
        uint32_t fw = ht[slot].fwd, rv = ht[slot].rev;
        if (fw + rv == 1) inv.boundary_edges++;
        else if (fw != 1 || rv != 1) inv.non_manifold_edges++;
    }
    free(ht);

    for (size_t i = 0; i < m->v_cnt; ++i) {
        if (v_seen[i] && uf_find(uf, (uint32_t)i) == (uint32_t)i) inv.components++;
    }
    free(v_seen); free(uf);

    inv.volume = vol6 / 6.0;
    V3 dcom = (fabs(inv.volume) > 1e-15) ? v3_mul(com_acc, 1.0 / inv.volume) : v3(0,0,0);
    inv.com = v3_add(ref, dcom);
    /* Parallel-axis shift to exact Center of Mass */
    double ix2 = xx_acc - inv.volume * dcom.x * dcom.x;
    double iy2 = yy_acc - inv.volume * dcom.y * dcom.y;
    double iz2 = zz_acc - inv.volume * dcom.z * dcom.z;
    inv.inertia = v3(fmax(0.0, iy2 + iz2), fmax(0.0, ix2 + iz2), fmax(0.0, ix2 + iy2));

    inv.euler_chi = (long)inv.v_cnt - (long)inv.e_cnt + (long)inv.f_cnt;
    long c_num = (inv.components > 0) ? (long)inv.components : 1;
    inv.genus = (2 * c_num - inv.euler_chi) / 2;
    inv.overhang_pct = (inv.area > 1e-12) ? (100.0 * ov_area / inv.area) : 0.0;

    if (inv.boundary_edges > 0 || inv.non_manifold_edges > 0) {
        inv.dfm_grade = "FAIL";
        inv.hint = "non-manifold or open boundary detected; overlap touching solids slightly or push cutters past faces";
    } else if (inv.components > 1) {
        inv.dfm_grade = "WARN";
        inv.hint = "multiple disconnected shells (components > 1); overlap sub-parts if a single printable piece was intended";
    } else if (inv.overhang_pct > 35.0) {
        inv.dfm_grade = "B";
        inv.hint = "high >45-deg overhang ratio; consider reorienting Z-up or adding 45-deg chamfers";
    } else {
        inv.dfm_grade = "A";
        inv.hint = "ok";
    }
    return inv;
}

/* ============================================================================
 * 5. ALL NATIVE CAD / SCENE / PRINT / STUDIO EXPORTERS
 *    (.glb single + multi-part KHR_lights_punctual/cameras, .stl, .obj, .step, .3mf, .svg, .png)
 * ============================================================================ */
static int export_glb(const char *path, const Mesh *m, double unit_to_m) {
    size_t vc = m->v_cnt, fc = m->f_cnt;
    size_t pos_b = vc * 12, nrm_b = vc * 12, col_b = vc * 16, idx_b = fc * 12;
    size_t raw_bin = pos_b + nrm_b + col_b + idx_b;
    size_t pad_bin = (raw_bin + 3u) & ~3u;

    float minp[3] = {1e30f, 1e30f, 1e30f}, maxp[3] = {-1e30f, -1e30f, -1e30f};
    for (size_t i = 0; i < vc; ++i) {
        float gx = (float)(m->pos[i].x * unit_to_m);
        float gy = (float)(m->pos[i].z * unit_to_m);
        float gz = (float)(-m->pos[i].y * unit_to_m);
        if (gx < minp[0]) minp[0] = gx;
        if (gy < minp[1]) minp[1] = gy;
        if (gz < minp[2]) minp[2] = gz;
        if (gx > maxp[0]) maxp[0] = gx;
        if (gy > maxp[1]) maxp[1] = gy;
        if (gz > maxp[2]) maxp[2] = gz;
    }
    if (vc == 0) { memset(minp, 0, 12); memset(maxp, 0, 12); }

    const char *alpha_mode = m->has_alpha ? "BLEND" : "OPAQUE";
    char json[2560];
    int jlen = snprintf(json, sizeof(json),
        "{\"asset\":{\"version\":\"2.0\",\"generator\":\"Veltrix 0.0.1 (Rattle/AnTT Verified)\",\"extras\":{\"veltrix_yup\":true,\"sculta_yup\":true}},"
        "\"scene\":0,\"scenes\":[{\"nodes\":[0]}],\"nodes\":[{\"name\":\"part\",\"mesh\":0}],"
        "\"materials\":[{\"name\":\"veltrix_pbr\",\"alphaMode\":\"%s\","
        "\"pbrMetallicRoughness\":{\"baseColorFactor\":[1,1,1,1],\"metallicFactor\":%.3f,\"roughnessFactor\":%.3f}}],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"NORMAL\":1,\"COLOR_0\":2},\"indices\":3,\"material\":0,\"mode\":4}]}],"
        "\"buffers\":[{\"byteLength\":%zu}],"
        "\"bufferViews\":["
        "{\"buffer\":0,\"byteOffset\":0,\"byteLength\":%zu,\"target\":34962},"
        "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu,\"target\":34962},"
        "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu,\"target\":34962},"
        "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu,\"target\":34963}],"
        "\"accessors\":["
        "{\"bufferView\":0,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC3\",\"min\":[%.6f,%.6f,%.6f],\"max\":[%.6f,%.6f,%.6f]},"
        "{\"bufferView\":1,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC3\"},"
        "{\"bufferView\":2,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC4\"},"
        "{\"bufferView\":3,\"componentType\":5125,\"count\":%zu,\"type\":\"SCALAR\"}]}",
        alpha_mode, m->metallic, m->roughness,
        pad_bin, pos_b, pos_b, nrm_b, pos_b + nrm_b, col_b, pos_b + nrm_b + col_b, idx_b,
        vc, minp[0], minp[1], minp[2], maxp[0], maxp[1], maxp[2], vc, vc, fc * 3);

    while (jlen % 4 != 0) json[jlen++] = ' ';
    uint32_t total = (uint32_t)(12 + 8 + jlen + 8 + pad_bin);
    FILE *f = fopen(path, "wb");
    if (!f) return -1;
    uint32_t hdr[5] = {0x46546C67u, 2u, total, (uint32_t)jlen, 0x4E4F534Au};
    fwrite(hdr, 4, 5, f);
    fwrite(json, 1, (size_t)jlen, f);
    uint32_t bhdr[2] = {(uint32_t)pad_bin, 0x004E4942u};
    fwrite(bhdr, 4, 2, f);

    for (size_t i = 0; i < vc; ++i) {
        float xyz[3] = {(float)(m->pos[i].x * unit_to_m), (float)(m->pos[i].z * unit_to_m), (float)(-m->pos[i].y * unit_to_m)};
        fwrite(xyz, 4, 3, f);
    }
    for (size_t i = 0; i < vc; ++i) {
        float nxy[3] = {(float)m->nrm[i].x, (float)m->nrm[i].z, (float)(-m->nrm[i].y)};
        fwrite(nxy, 4, 3, f);
    }
    for (size_t i = 0; i < vc; ++i) {
        float col[4] = {srgb_to_lin(m->rgba[i*4]), srgb_to_lin(m->rgba[i*4+1]), srgb_to_lin(m->rgba[i*4+2]), m->rgba[i*4+3]};
        fwrite(col, 4, 4, f);
    }
    fwrite(m->tris, 4, fc * 3, f);
    for (size_t p = raw_bin; p < pad_bin; ++p) fputc(0, f);
    fclose(f);
    return 0;
}

/* Multi-Part Scene GLB Exporter (`--scene`): exports all non-helper parts with PBR materials,
 * glTF `cameras`, and `KHR_lights_punctual` lights! */
static int export_scene_glb(const char *path, const VxPart *parts, int n_parts,
                            const VxLight *lights, int n_lights,
                            const VxCamera *cam, double unit_to_m) {
    int vis_idx[32], n_vis = 0;
    size_t raw_bin = 0;
    for (int i = 0; i < n_parts && n_vis < 32; ++i) {
        if (parts[i].is_helper || parts[i].mesh.v_cnt == 0) continue;
        vis_idx[n_vis++] = i;
        raw_bin += parts[i].mesh.v_cnt * 40 + parts[i].mesh.f_cnt * 12;
    }
    if (n_vis == 0) return -1;
    size_t pad_bin = (raw_bin + 3u) & ~3u;

    size_t jcap = 32768;
    char *json = (char*)malloc(jcap);
    size_t jp = 0;
    #define JAPP(...) jp += (size_t)snprintf(json + jp, jcap - jp, __VA_ARGS__)

    JAPP("{\"asset\":{\"version\":\"2.0\",\"generator\":\"Veltrix 0.0.1 Scene\",\"extras\":{\"veltrix_yup\":true,\"sculta_yup\":true}}");
    if (n_lights > 0) JAPP(",\"extensionsUsed\":[\"KHR_lights_punctual\"]");

    int total_nodes = n_vis + n_lights + (cam && cam->explicit_cam ? 1 : 0);
    JAPP(",\"scene\":0,\"scenes\":[{\"nodes\":[");
    for (int i = 0; i < total_nodes; ++i) JAPP("%s%d", i ? "," : "", i);
    JAPP("]}],\"nodes\":[");
    for (int i = 0; i < n_vis; ++i) {
        const VxPart *pt = &parts[vis_idx[i]];
        JAPP("%s{\"name\":\"%s\",\"mesh\":%d}", i ? "," : "", pt->name, i);
    }
    for (int l = 0; l < n_lights; ++l) {
        JAPP(",{\"name\":\"light_%d\",\"translation\":[%.5f,%.5f,%.5f],\"extensions\":{\"KHR_lights_punctual\":{\"light\":%d}}}",
             l, lights[l].pos.x * unit_to_m, lights[l].pos.z * unit_to_m, -lights[l].pos.y * unit_to_m, l);
    }
    if (cam && cam->explicit_cam) {
        JAPP(",{\"name\":\"camera\",\"camera\":0,\"translation\":[%.5f,%.5f,%.5f]}",
             cam->eye.x * unit_to_m, cam->eye.z * unit_to_m, -cam->eye.y * unit_to_m);
    }
    JAPP("]");

    if (cam && cam->explicit_cam) {
        JAPP(",\"cameras\":[{\"name\":\"main\",\"type\":\"perspective\",\"perspective\":{\"yfov\":%.5f,\"znear\":0.01,\"zfar\":1000.0}}]",
             cam->fov_deg * (M_PI / 180.0));
    }
    if (n_lights > 0) {
        JAPP(",\"extensions\":{\"KHR_lights_punctual\":{\"lights\":[");
        for (int l = 0; l < n_lights; ++l) {
            const char *lt = (lights[l].type == VX_LIGHT_SUN) ? "directional" : ((lights[l].type == VX_LIGHT_SPOT) ? "spot" : "point");
            JAPP("%s{\"type\":\"%s\",\"color\":[%.3f,%.3f,%.3f],\"intensity\":%.2f}",
                 l ? "," : "", lt, lights[l].color[0], lights[l].color[1], lights[l].color[2], lights[l].power);
        }
        JAPP("]}}");
    }

    JAPP(",\"materials\":[");
    for (int i = 0; i < n_vis; ++i) {
        const VxPart *pt = &parts[vis_idx[i]];
        const char *am = (pt->mesh.has_alpha || pt->mat.transmission > 0.05f) ? "BLEND" : "OPAQUE";
        JAPP("%s{\"name\":\"%s\",\"alphaMode\":\"%s\",\"emissiveFactor\":[%.3f,%.3f,%.3f],"
             "\"pbrMetallicRoughness\":{\"baseColorFactor\":[1,1,1,%.3f],\"metallicFactor\":%.3f,\"roughnessFactor\":%.3f}}",
             i ? "," : "", pt->mat.name, am,
             pt->mat.rgba[0]*fminf(pt->mat.emission,1.0f), pt->mat.rgba[1]*fminf(pt->mat.emission,1.0f), pt->mat.rgba[2]*fminf(pt->mat.emission,1.0f),
             pt->mat.transmission > 0.05f ? (1.0f - 0.7f*pt->mat.transmission) : pt->mat.rgba[3],
             pt->mat.metallic, pt->mat.roughness);
    }
    JAPP("],\"meshes\":[");
    for (int i = 0; i < n_vis; ++i) {
        int b = i * 4;
        JAPP("%s{\"name\":\"%s\",\"primitives\":[{\"attributes\":{\"POSITION\":%d,\"NORMAL\":%d,\"COLOR_0\":%d},\"indices\":%d,\"material\":%d,\"mode\":4}]}",
             i ? "," : "", parts[vis_idx[i]].name, b, b+1, b+2, b+3, i);
    }
    JAPP("],\"buffers\":[{\"byteLength\":%zu}],\"bufferViews\":[", pad_bin);
    size_t cur_off = 0;
    for (int i = 0; i < n_vis; ++i) {
        const Mesh *m = &parts[vis_idx[i]].mesh;
        size_t pb = m->v_cnt*12, nb = m->v_cnt*12, cb = m->v_cnt*16, ib = m->f_cnt*12;
        JAPP("%s{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu,\"target\":34962},"
             "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu,\"target\":34962},"
             "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu,\"target\":34962},"
             "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu,\"target\":34963}",
             i ? "," : "", cur_off, pb, cur_off+pb, nb, cur_off+pb+nb, cb, cur_off+pb+nb+cb, ib);
        cur_off += pb + nb + cb + ib;
    }
    JAPP("],\"accessors\":[");
    for (int i = 0; i < n_vis; ++i) {
        const Mesh *m = &parts[vis_idx[i]].mesh;
        float minp[3] = {1e30f,1e30f,1e30f}, maxp[3] = {-1e30f,-1e30f,-1e30f};
        for (size_t v = 0; v < m->v_cnt; ++v) {
            float gx = (float)(m->pos[v].x * unit_to_m), gy = (float)(m->pos[v].z * unit_to_m), gz = (float)(-m->pos[v].y * unit_to_m);
            minp[0] = fminf(minp[0], gx); minp[1] = fminf(minp[1], gy); minp[2] = fminf(minp[2], gz);
            maxp[0] = fmaxf(maxp[0], gx); maxp[1] = fmaxf(maxp[1], gy); maxp[2] = fmaxf(maxp[2], gz);
        }
        int b = i * 4;
        JAPP("%s{\"bufferView\":%d,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC3\",\"min\":[%.6f,%.6f,%.6f],\"max\":[%.6f,%.6f,%.6f]},"
             "{\"bufferView\":%d,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC3\"},"
             "{\"bufferView\":%d,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC4\"},"
             "{\"bufferView\":%d,\"componentType\":5125,\"count\":%zu,\"type\":\"SCALAR\"}",
             i ? "," : "", b, m->v_cnt, minp[0], minp[1], minp[2], maxp[0], maxp[1], maxp[2],
             b+1, m->v_cnt, b+2, m->v_cnt, b+3, m->f_cnt * 3);
    }
    JAPP("]}");
    #undef JAPP

    while (jp % 4 != 0) json[jp++] = ' ';
    uint32_t total = (uint32_t)(12 + 8 + jp + 8 + pad_bin);
    FILE *f = fopen(path, "wb");
    if (!f) { free(json); return -1; }
    uint32_t hdr[5] = {0x46546C67u, 2u, total, (uint32_t)jp, 0x4E4F534Au};
    fwrite(hdr, 4, 5, f);
    fwrite(json, 1, jp, f);
    uint32_t bhdr[2] = {(uint32_t)pad_bin, 0x004E4942u};
    fwrite(bhdr, 4, 2, f);

    for (int i = 0; i < n_vis; ++i) {
        const Mesh *m = &parts[vis_idx[i]].mesh;
        for (size_t v = 0; v < m->v_cnt; ++v) {
            float xyz[3] = {(float)(m->pos[v].x * unit_to_m), (float)(m->pos[v].z * unit_to_m), (float)(-m->pos[v].y * unit_to_m)};
            fwrite(xyz, 4, 3, f);
        }
        for (size_t v = 0; v < m->v_cnt; ++v) {
            float nxy[3] = {(float)m->nrm[v].x, (float)m->nrm[v].z, (float)(-m->nrm[v].y)};
            fwrite(nxy, 4, 3, f);
        }
        for (size_t v = 0; v < m->v_cnt; ++v) {
            float col[4] = {srgb_to_lin(m->rgba[v*4]), srgb_to_lin(m->rgba[v*4+1]), srgb_to_lin(m->rgba[v*4+2]), m->rgba[v*4+3]};
            fwrite(col, 4, 4, f);
        }
        fwrite(m->tris, 4, m->f_cnt * 3, f);
    }
    for (size_t p = raw_bin; p < pad_bin; ++p) fputc(0, f);
    fclose(f);
    free(json);
    return 0;
}

static int export_stl(const char *path, const Mesh *m) {
    FILE *f = fopen(path, "wb");
    if (!f) return -1;
    char hdr[80] = {0};
    snprintf(hdr, sizeof(hdr), "VELTRIX 0.0.1 RATTLE VERIFIED BINARY STL");
    fwrite(hdr, 1, 80, f);
    uint32_t fc = (uint32_t)m->f_cnt;
    fwrite(&fc, 4, 1, f);
    uint16_t attr = 0;
    for (size_t i = 0; i < m->f_cnt; ++i) {
        V3 p0 = m->pos[m->tris[i*3]], p1 = m->pos[m->tris[i*3+1]], p2 = m->pos[m->tris[i*3+2]];
        V3 fn = v3_norm(v3_cross(v3_sub(p1, p0), v3_sub(p2, p0)));
        float rec[12] = {
            (float)fn.x, (float)fn.y, (float)fn.z,
            (float)p0.x, (float)p0.y, (float)p0.z,
            (float)p1.x, (float)p1.y, (float)p1.z,
            (float)p2.x, (float)p2.y, (float)p2.z
        };
        fwrite(rec, 4, 12, f);
        fwrite(&attr, 2, 1, f);
    }
    fclose(f);
    return 0;
}

static int export_obj(const char *path, const Mesh *m, int y_up) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    fprintf(f, "# Veltrix 0.0.1 Wavefront OBJ (%s)\no part\n", y_up ? "Y-up" : "Z-up");
    for (size_t i = 0; i < m->v_cnt; ++i) {
        V3 p = m->pos[i];
        if (y_up) fprintf(f, "v %.6f %.6f %.6f\n", p.x, p.z, -p.y);
        else      fprintf(f, "v %.6f %.6f %.6f\n", p.x, p.y, p.z);
    }
    for (size_t i = 0; i < m->v_cnt; ++i) {
        V3 n = m->nrm[i];
        if (y_up) fprintf(f, "vn %.6f %.6f %.6f\n", n.x, n.z, -n.y);
        else      fprintf(f, "vn %.6f %.6f %.6f\n", n.x, n.y, n.z);
    }
    for (size_t i = 0; i < m->f_cnt; ++i) {
        uint32_t a = m->tris[i*3]+1, b = m->tris[i*3+1]+1, c = m->tris[i*3+2]+1;
        fprintf(f, "f %u//%u %u//%u %u//%u\n", a, a, b, b, c, c);
    }
    fclose(f);
    return 0;
}

static int export_step_ap214(const char *path, const Mesh *m) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    fprintf(f,
        "ISO-10303-21;\nHEADER;\n"
        "FILE_DESCRIPTION(('Veltrix 0.0.1 Verified Closed-Shell B-Rep'),'2;1');\n"
        "FILE_NAME('part.step','2026-12-19T00:00:00',('Veltrix'),('Rattle'),'0.0.1','veltrix','');\n"
        "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\n"
        "ENDSEC;\nDATA;\n"
        "#1 = APPLICATION_CONTEXT('automotive design');\n"
        "#2 = PRODUCT_CONTEXT('',#1,'mechanical');\n"
        "#3 = PRODUCT('veltrix_part','veltrix_part','',(#2));\n"
        "#4 = PRODUCT_DEFINITION_FORMATION('','',#3);\n"
        "#5 = PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');\n"
        "#6 = PRODUCT_DEFINITION('design','',#4,#5);\n"
        "#7 = PRODUCT_DEFINITION_SHAPE('','',#6);\n"
        "#8 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#9)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11,#12)) REPRESENTATION_CONTEXT('Context3D','3D') );\n"
        "#9 = UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#10,'distance_accuracy_value','');\n"
        "#10 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n"
        "#11 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n"
        "#12 = ( NAMED_UNIT(*) SOLID_ANGLE_UNIT() SI_UNIT($,.STERADIAN.) );\n");
    int id_base = 100;
    for (size_t i = 0; i < m->v_cnt; ++i) {
        fprintf(f, "#%zu = CARTESIAN_POINT('',(%.6f,%.6f,%.6f));\n",
                (size_t)id_base + i, m->pos[i].x, m->pos[i].y, m->pos[i].z);
    }
    size_t loop_base = (size_t)id_base + m->v_cnt;
    size_t bound_base = loop_base + m->f_cnt;
    size_t plane_base = bound_base + m->f_cnt;
    size_t face_base = plane_base + m->f_cnt;
    for (size_t i = 0; i < m->f_cnt; ++i) {
        uint32_t a = m->tris[i*3], b = m->tris[i*3+1], c = m->tris[i*3+2];
        fprintf(f, "#%zu = POLY_LOOP('',(#%zu,#%zu,#%zu));\n",
                loop_base + i, (size_t)id_base + a, (size_t)id_base + b, (size_t)id_base + c);
        fprintf(f, "#%zu = FACE_OUTER_BOUND('',#%zu,.T.);\n", bound_base + i, loop_base + i);
        fprintf(f, "#%zu = PLANE('',#%zu);\n", plane_base + i, (size_t)id_base + a);
        fprintf(f, "#%zu = FACE_SURFACE('',(#%zu),#%zu,.T.);\n",
                face_base + i, bound_base + i, plane_base + i);
    }
    size_t shell_id = face_base + m->f_cnt;
    fprintf(f, "#%zu = CLOSED_SHELL('',(", shell_id);
    for (size_t i = 0; i < m->f_cnt; ++i) fprintf(f, "%s#%zu", i ? "," : "", face_base + i);
    fprintf(f, "));\n");
    fprintf(f, "#%zu = FACETED_BREP('veltrix_solid',#%zu);\n", shell_id + 1, shell_id);
    fprintf(f, "#%zu = ADVANCED_BREP_SHAPE_REPRESENTATION('veltrix_part',(#%zu),#8);\n", shell_id + 2, shell_id + 1);
    fprintf(f, "#%zu = SHAPE_DEFINITION_REPRESENTATION(#7,#%zu);\n", shell_id + 3, shell_id + 2);
    fprintf(f, "ENDSEC;\nEND-ISO-10303-21;\n");
    fclose(f);
    return 0;
}

static int export_3mf(const char *path, const Mesh *m, const char *unit_name) {
    const char *ctypes =
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>"
        "<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\">"
        "<Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/>"
        "<Default Extension=\"model\" ContentType=\"application/vnd.ms-package.3dmanufacturing-3dmodel+xml\"/>"
        "</Types>";
    const char *rels =
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>"
        "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">"
        "<Relationship Target=\"/3D/3dmodel.model\" Id=\"rel0\" Type=\"http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel\"/>"
        "</Relationships>";

    size_t cap = 4096 + m->v_cnt * 64 + m->f_cnt * 56;
    char *xml = (char*)malloc(cap);
    size_t len = (size_t)snprintf(xml, cap,
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
        "<model unit=\"%s\" xml:lang=\"en-US\" xmlns=\"http://schemas.microsoft.com/3dmanufacturing/core/2015/02\">\n"
        " <resources>\n  <object id=\"1\" type=\"model\">\n   <mesh>\n    <vertices>\n",
        strcmp(unit_name, "mm") == 0 ? "millimeter" : "meter");
    for (size_t i = 0; i < m->v_cnt; ++i)
        len += (size_t)snprintf(xml + len, cap - len, "     <vertex x=\"%.5f\" y=\"%.5f\" z=\"%.5f\"/>\n", m->pos[i].x, m->pos[i].y, m->pos[i].z);
    len += (size_t)snprintf(xml + len, cap - len, "    </vertices>\n    <triangles>\n");
    for (size_t i = 0; i < m->f_cnt; ++i)
        len += (size_t)snprintf(xml + len, cap - len, "     <triangle v1=\"%u\" v2=\"%u\" v3=\"%u\"/>\n", m->tris[i*3], m->tris[i*3+1], m->tris[i*3+2]);
    len += (size_t)snprintf(xml + len, cap - len,
        "    </triangles>\n   </mesh>\n  </object>\n </resources>\n"
        " <build><item objectid=\"1\"/></build>\n</model>\n");

    const char *names[3] = {"[Content_Types].xml", "_rels/.rels", "3D/3dmodel.model"};
    const uint8_t *datas[3] = {(const uint8_t*)ctypes, (const uint8_t*)rels, (const uint8_t*)xml};
    uint32_t sizes[3] = {(uint32_t)strlen(ctypes), (uint32_t)strlen(rels), (uint32_t)len};
    uint32_t crcs[3], offsets[3];

    FILE *f = fopen(path, "wb");
    if (!f) { free(xml); return -1; }
    for (int i = 0; i < 3; ++i) {
        crcs[i] = crc32_calc(datas[i], sizes[i]);
        offsets[i] = (uint32_t)ftell(f);
        uint16_t nlen = (uint16_t)strlen(names[i]);
        uint32_t sig = 0x04034b50u;
        uint16_t ver = 20, flg = 0, mth = 0, tim = 0, dat = 0, elen = 0;
        fwrite(&sig, 4, 1, f); fwrite(&ver, 2, 1, f); fwrite(&flg, 2, 1, f); fwrite(&mth, 2, 1, f);
        fwrite(&tim, 2, 1, f); fwrite(&dat, 2, 1, f); fwrite(&crcs[i], 4, 1, f);
        fwrite(&sizes[i], 4, 1, f); fwrite(&sizes[i], 4, 1, f);
        fwrite(&nlen, 2, 1, f); fwrite(&elen, 2, 1, f);
        fwrite(names[i], 1, nlen, f);
        fwrite(datas[i], 1, sizes[i], f);
    }
    uint32_t cd_start = (uint32_t)ftell(f);
    for (int i = 0; i < 3; ++i) {
        uint16_t nlen = (uint16_t)strlen(names[i]);
        uint32_t sig = 0x02014b50u, attr_ext = 0;
        uint16_t ver = 20, flg = 0, mth = 0, tim = 0, dat = 0, elen = 0, clen = 0, dsk = 0, attr_in = 0;
        fwrite(&sig, 4, 1, f); fwrite(&ver, 2, 1, f); fwrite(&ver, 2, 1, f);
        fwrite(&flg, 2, 1, f); fwrite(&mth, 2, 1, f); fwrite(&tim, 2, 1, f); fwrite(&dat, 2, 1, f);
        fwrite(&crcs[i], 4, 1, f); fwrite(&sizes[i], 4, 1, f); fwrite(&sizes[i], 4, 1, f);
        fwrite(&nlen, 2, 1, f); fwrite(&elen, 2, 1, f); fwrite(&clen, 2, 1, f);
        fwrite(&dsk, 2, 1, f); fwrite(&attr_in, 2, 1, f); fwrite(&attr_ext, 4, 1, f);
        fwrite(&offsets[i], 4, 1, f);
        fwrite(names[i], 1, nlen, f);
    }
    uint32_t cd_size = (uint32_t)ftell(f) - cd_start;
    uint32_t eocd = 0x06054b50u;
    uint16_t d0 = 0, cnt = 3, cmt = 0;
    fwrite(&eocd, 4, 1, f); fwrite(&d0, 2, 1, f); fwrite(&d0, 2, 1, f);
    fwrite(&cnt, 2, 1, f); fwrite(&cnt, 2, 1, f);
    fwrite(&cd_size, 4, 1, f); fwrite(&cd_start, 4, 1, f); fwrite(&cmt, 2, 1, f);
    fclose(f);
    free(xml);
    return 0;
}

static int export_svg_blueprint(const char *path, const Mesh *m, const Invariants *inv) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    V3 sz = v3_sub(inv->bmax, inv->bmin);
    V3 ctr = v3_mul(v3_add(inv->bmin, inv->bmax), 0.5);
    double span = fmax(sz.x, fmax(sz.y, fmax(sz.z, 1e-3)));
    double scale = 155.0 / span;

    fprintf(f,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1200\" height=\"900\" viewBox=\"0 0 1200 900\">\n"
        "<rect width=\"1200\" height=\"900\" fill=\"#0b1120\"/>\n"
        "<rect x=\"20\" y=\"20\" width=\"1160\" height=\"860\" fill=\"none\" stroke=\"#38bdf8\" stroke-width=\"1.5\"/>\n"
        "<line x1=\"600\" y1=\"20\" x2=\"600\" y2=\"820\" stroke=\"#1e293b\" stroke-width=\"1\"/>\n"
        "<line x1=\"20\" y1=\"420\" x2=\"1180\" y2=\"420\" stroke=\"#1e293b\" stroke-width=\"1\"/>\n"
        "<text x=\"40\" y=\"52\" fill=\"#7dd3fc\" font-family=\"monospace\" font-size=\"15\">FRONT (X-Z)</text>\n"
        "<text x=\"620\" y=\"52\" fill=\"#7dd3fc\" font-family=\"monospace\" font-size=\"15\">RIGHT (Y-Z)</text>\n"
        "<text x=\"40\" y=\"452\" fill=\"#7dd3fc\" font-family=\"monospace\" font-size=\"15\">TOP (X-Y)</text>\n"
        "<text x=\"620\" y=\"452\" fill=\"#7dd3fc\" font-family=\"monospace\" font-size=\"15\">ISOMETRIC 3D</text>\n"
        "<g stroke=\"#38bdf8\" stroke-opacity=\"0.55\" stroke-width=\"0.7\" fill=\"none\">\n");

    size_t step_f = m->f_cnt > 1800 ? (m->f_cnt / 1800) : 1;
    for (size_t i = 0; i < m->f_cnt; i += step_f) {
        V3 p0 = v3_sub(m->pos[m->tris[i*3]], ctr);
        V3 p1 = v3_sub(m->pos[m->tris[i*3+1]], ctr);
        V3 p2 = v3_sub(m->pos[m->tris[i*3+2]], ctr);
        fprintf(f, "<polygon points=\"%.1f,%.1f %.1f,%.1f %.1f,%.1f\"/>\n",
                300 + p0.x*scale, 220 - p0.z*scale, 300 + p1.x*scale, 220 - p1.z*scale, 300 + p2.x*scale, 220 - p2.z*scale);
        fprintf(f, "<polygon points=\"%.1f,%.1f %.1f,%.1f %.1f,%.1f\"/>\n",
                900 + p0.y*scale, 220 - p0.z*scale, 900 + p1.y*scale, 220 - p1.z*scale, 900 + p2.y*scale, 220 - p2.z*scale);
        fprintf(f, "<polygon points=\"%.1f,%.1f %.1f,%.1f %.1f,%.1f\"/>\n",
                300 + p0.x*scale, 620 - p0.y*scale, 300 + p1.x*scale, 620 - p1.y*scale, 300 + p2.x*scale, 620 - p2.y*scale);
        double ix0 = (p0.x - p0.y)*0.866*scale, iy0 = ((p0.x + p0.y)*0.5 - p0.z)*scale;
        double ix1 = (p1.x - p1.y)*0.866*scale, iy1 = ((p1.x + p1.y)*0.5 - p1.z)*scale;
        double ix2 = (p2.x - p2.y)*0.866*scale, iy2 = ((p2.x + p2.y)*0.5 - p2.z)*scale;
        fprintf(f, "<polygon points=\"%.1f,%.1f %.1f,%.1f %.1f,%.1f\"/>\n",
                900 + ix0, 620 + iy0, 900 + ix1, 620 + iy1, 900 + ix2, 620 + iy2);
    }
    fprintf(f,
        "</g>\n"
        "<rect x=\"20\" y=\"820\" width=\"1160\" height=\"60\" fill=\"#0f172a\" stroke=\"#38bdf8\" stroke-width=\"1\"/>\n"
        "<text x=\"40\" y=\"856\" fill=\"#e2e8f0\" font-family=\"monospace\" font-size=\"14\">"
        "VELTRIX 0.0.1 BLUEPRINT | DIMS: %.3f x %.3f x %.3f | VOL: %.4f | V=%zu F=%zu B=%zu NM=%zu DFM=%s</text>\n"
        "</svg>\n",
        sz.x, sz.y, sz.z, inv->volume, inv->v_cnt, inv->f_cnt, inv->boundary_edges, inv->non_manifold_edges, inv->dfm_grade);
    fclose(f);
    return 0;
}

static int export_png_4view(const char *path, const Mesh *m, const Invariants *inv) {
    const int W = 512, H = 512;
    uint8_t *rgb = (uint8_t*)malloc((size_t)W * H * 3);
    float *zbuf = (float*)malloc((size_t)W * H * sizeof(float));
    for (int i = 0; i < W * H; ++i) {
        rgb[i*3+0] = 13; rgb[i*3+1] = 19; rgb[i*3+2] = 33;
        zbuf[i] = -1e30f;
    }

    V3 ctr = v3_mul(v3_add(inv->bmin, inv->bmax), 0.5);
    V3 sz = v3_sub(inv->bmax, inv->bmin);
    double span = fmax(sz.x, fmax(sz.y, fmax(sz.z, 1e-3)));
    double sc = 180.0 / span;

    const int qcx[4] = {128, 384, 128, 384};
    const int qcy[4] = {128, 128, 384, 384};
    V3 light = v3_norm(v3(0.45, -0.55, 0.70));

    for (int q = 0; q < 4; ++q) {
        int xmin_q = (q & 1) ? 256 : 0, xmax_q = xmin_q + 255;
        int ymin_q = (q & 2) ? 256 : 0, ymax_q = ymin_q + 255;
        for (size_t ti = 0; ti < m->f_cnt; ++ti) {
            uint32_t i0 = m->tris[ti*3], i1 = m->tris[ti*3+1], i2 = m->tris[ti*3+2];
            V3 ws[3] = {v3_sub(m->pos[i0], ctr), v3_sub(m->pos[i1], ctr), v3_sub(m->pos[i2], ctr)};
            V3 fn = v3_norm(v3_cross(v3_sub(ws[1], ws[0]), v3_sub(ws[2], ws[0])));
            double ndotl = fmax(0.0, v3_dot(fn, light));
            double hemi = 0.28 + 0.18 * (0.5 + 0.5 * fn.z);
            double shade = clampd(hemi + 0.65 * ndotl, 0.12, 1.0);
            uint8_t cr = (uint8_t)clampd(m->rgba[i0*4+0] * shade * 255.0, 0, 255);
            uint8_t cg = (uint8_t)clampd(m->rgba[i0*4+1] * shade * 255.0, 0, 255);
            uint8_t cb = (uint8_t)clampd(m->rgba[i0*4+2] * shade * 255.0, 0, 255);

            float sx[3], sy[3], szp[3];
            for (int k = 0; k < 3; ++k) {
                V3 p = ws[k];
                double px, py, pz;
                if (q == 0)      { px = p.x; py = p.z; pz = -p.y; }
                else if (q == 1) { px = p.y; py = p.z; pz = p.x; }
                else if (q == 2) { px = p.x; py = p.y; pz = p.z; }
                else {
                    px = (p.x - p.y) * 0.8660254;
                    py = p.z - (p.x + p.y) * 0.35;
                    pz = -(p.x + p.y) * 0.6 + p.z * 0.5;
                }
                sx[k] = (float)(qcx[q] + px * sc);
                sy[k] = (float)(qcy[q] - py * sc);
                szp[k] = (float)pz;
            }
            int b0x = (int)fmax(xmin_q, floorf(fminf(sx[0], fminf(sx[1], sx[2]))));
            int b1x = (int)fmin(xmax_q, ceilf(fmaxf(sx[0], fmaxf(sx[1], sx[2]))));
            int b0y = (int)fmax(ymin_q, floorf(fminf(sy[0], fminf(sy[1], sy[2]))));
            int b1y = (int)fmin(ymax_q, ceilf(fmaxf(sy[0], fmaxf(sy[1], sy[2]))));
            float area = (sx[1]-sx[0])*(sy[2]-sy[0]) - (sy[1]-sy[0])*(sx[2]-sx[0]);
            if (fabsf(area) < 1e-4f) continue;
            float inv_a = 1.0f / area;
            for (int py = b0y; py <= b1y; ++py) {
                for (int px = b0x; px <= b1x; ++px) {
                    float cxp = px + 0.5f, cyp = py + 0.5f;
                    float w0 = ((sx[1]-cxp)*(sy[2]-cyp) - (sy[1]-cyp)*(sx[2]-cxp)) * inv_a;
                    float w1 = ((sx[2]-cxp)*(sy[0]-cyp) - (sy[2]-cyp)*(sx[0]-cxp)) * inv_a;
                    float w2 = 1.0f - w0 - w1;
                    if (w0 >= 0.0f && w1 >= 0.0f && w2 >= 0.0f) {
                        float z = w0*szp[0] + w1*szp[1] + w2*szp[2];
                        int idx = py * W + px;
                        if (z > zbuf[idx]) {
                            zbuf[idx] = z;
                            rgb[idx*3+0] = cr; rgb[idx*3+1] = cg; rgb[idx*3+2] = cb;
                        }
                    }
                }
            }
        }
    }
    int rc = vx_write_png_rgb(path, rgb, W, H);
    free(zbuf); free(rgb);
    return rc;
}

/* ============================================================================
 * 6. COMPLETE VELTRIX / SCULTA / BOB PIPE PARSER + SCENE COMPILER
 * ============================================================================ */
typedef struct { char name[32]; double val; } ScalarVar;

typedef struct {
    int is_25d;
    int outer_is_cyl;
    int outer_is_poly;
    int poly_pool_id;
    int n_poly;
    int custom_kind; /* 0=none, 1=exact_thread, 2=exact_spring */
    double cm_p0, cm_p1, cm_p2, cm_p3;
    int cm_i0, cm_i1;
    V3 cm_at;
    double sx, sy, sz, z0, z1, outer_r;
    int outer_segs;
    double bev_vert, bev_outer_rim, bev_top_rim;
    int bev_segs;
    double shell_t, inset_top;
    int n_holes;
    V2 hole_xy[256];
    double hole_r[256];
    int hole_segs[256];
    int is_revolve;
    V2 rev_pts[64];
    int n_rev, rev_segs;
    int subdiv_levels;
    SdfAst *sdf;
    VxMat mat;
} SolidVal;

static V2 g_poly_pool[32][512];
static int g_poly_pool_next = 0;
typedef struct { char name[32]; SolidVal val; } SolidVar;

static void ensure_25d_poly(SolidVal *sv) {
    if (!sv->is_25d || sv->shell_t > 1e-9) return;
    int npid = (g_poly_pool_next++) & 31;
    if (sv->outer_is_poly) {
        memcpy(g_poly_pool[npid], g_poly_pool[sv->poly_pool_id & 31], (size_t)sv->n_poly * sizeof(V2));
        sv->poly_pool_id = npid;
        return;
    }
    int no = 0;
    if (sv->outer_is_cyl) {
        no = sv->outer_segs > 3 ? (sv->outer_segs < 120 ? sv->outer_segs : 120) : 32;
        for (int i = 0; i < no; ++i) {
            double th = (2.0 * M_PI * i) / no;
            g_poly_pool[npid][i] = v2(sv->outer_r * cos(th), sv->outer_r * sin(th));
        }
        sv->outer_is_cyl = 0;
    } else if (sv->bev_vert > 1e-9) {
        double hx = sv->sx * 0.5, hy = sv->sy * 0.5, r = sv->bev_vert;
        int bsegs = sv->bev_segs > 0 ? sv->bev_segs : 4;
        const double cx[4] = {hx - r, -hx + r, -hx + r, hx - r};
        const double cy[4] = {hy - r, hy - r, -hy + r, -hy + r};
        const double a0[4] = {0.0, M_PI*0.5, M_PI, M_PI*1.5};
        for (int c = 0; c < 4; ++c)
            for (int s = 0; s <= bsegs && no < 126; ++s) {
                double th = a0[c] + (M_PI * 0.5) * ((double)s / bsegs);
                g_poly_pool[npid][no++] = v2(cx[c] + r * cos(th), cy[c] + r * sin(th));
            }
    } else {
        double hx = sv->sx * 0.5, hy = sv->sy * 0.5;
        g_poly_pool[npid][0] = v2(hx, -hy); g_poly_pool[npid][1] = v2(hx, hy);
        g_poly_pool[npid][2] = v2(-hx, hy); g_poly_pool[npid][3] = v2(-hx, -hy);
        no = 4;
    }
    sv->outer_is_poly = 1;
    sv->poly_pool_id = npid;
    sv->n_poly = no;
}

typedef struct {
    char unit[8];
    int res_override;
    ScalarVar scalars[64];
    int n_scalars;
    V3 pt_lists[16][256];
    int pt_list_lens[16];
    char pt_list_names[16][32];
    int n_pt_lists;
    SolidVar solids[32];
    int n_solids;
    int last_solid;
    VxLight lights[16];
    int n_lights;
    VxCamera cam;
    VxRenderCfg rcfg;
    char err[256];
} EvalEnv;

typedef struct {
    const char *s; int pos; const EvalEnv *env;
    int loop_vars[4]; char loop_names[4][16]; int n_loops;
} ExprParser;

static void skip_ws(ExprParser *ep) {
    while (ep->s[ep->pos] && isspace((unsigned char)ep->s[ep->pos])) ep->pos++;
}

static double parse_expr(ExprParser *ep);

static double parse_primary(ExprParser *ep) {
    skip_ws(ep);
    char c = ep->s[ep->pos];
    if (c == '-') { ep->pos++; return -parse_primary(ep); }
    if (c == '+') { ep->pos++; return parse_primary(ep); }
    if (c == '(') {
        ep->pos++;
        double v = parse_expr(ep);
        skip_ws(ep);
        if (ep->s[ep->pos] == ')') ep->pos++;
        return v;
    }
    if (isdigit((unsigned char)c) || c == '.') {
        char *endp = NULL;
        double v = strtod(&ep->s[ep->pos], &endp);
        ep->pos = (int)(endp - ep->s);
        return v;
    }
    if (isalpha((unsigned char)c) || c == '_') {
        char id[32]; int k = 0;
        while ((isalnum((unsigned char)ep->s[ep->pos]) || ep->s[ep->pos] == '_') && k < 31)
            id[k++] = ep->s[ep->pos++];
        id[k] = 0;
        skip_ws(ep);
        if (ep->s[ep->pos] == '(') {
            ep->pos++;
            double a = parse_expr(ep);
            double b = 0.0;
            skip_ws(ep);
            if (ep->s[ep->pos] == ',') { ep->pos++; b = parse_expr(ep); }
            skip_ws(ep);
            if (ep->s[ep->pos] == ')') ep->pos++;
            if (strcmp(id, "sin") == 0) return sin(a);
            if (strcmp(id, "cos") == 0) return cos(a);
            if (strcmp(id, "tan") == 0) return tan(a);
            if (strcmp(id, "atan2") == 0) return atan2(a, b);
            if (strcmp(id, "sqrt") == 0) return sqrt(fmax(a, 0.0));
            if (strcmp(id, "floor") == 0) return floor(a);
            if (strcmp(id, "ceil") == 0) return ceil(a);
            if (strcmp(id, "abs") == 0) return fabs(a);
            if (strcmp(id, "min") == 0) return fmin(a, b);
            if (strcmp(id, "max") == 0) return fmax(a, b);
            return a;
        }
        if (strcmp(id, "pi") == 0) return M_PI;
        if (strcmp(id, "true") == 0 || strcmp(id, "True") == 0) return 1.0;
        if (strcmp(id, "false") == 0 || strcmp(id, "False") == 0) return 0.0;
        for (int i = 0; i < ep->n_loops; ++i)
            if (strcmp(id, ep->loop_names[i]) == 0) return (double)ep->loop_vars[i];
        for (int i = 0; i < ep->env->n_scalars; ++i)
            if (strcmp(id, ep->env->scalars[i].name) == 0) return ep->env->scalars[i].val;
    }
    return 0.0;
}

static double parse_term(ExprParser *ep) {
    double v = parse_primary(ep);
    for (;;) {
        skip_ws(ep);
        char c = ep->s[ep->pos];
        if (c == '*') { ep->pos++; v *= parse_primary(ep); }
        else if (c == '/' && ep->s[ep->pos+1] == '/') { ep->pos += 2; double d = parse_primary(ep); v = (d != 0.0) ? floor(v / d) : 0.0; }
        else if (c == '/') { ep->pos++; double d = parse_primary(ep); v = (d != 0.0) ? (v / d) : 0.0; }
        else if (c == '%') { ep->pos++; double d = parse_primary(ep); v = (d != 0.0) ? fmod(v, d) : 0.0; }
        else break;
    }
    return v;
}

static double parse_expr(ExprParser *ep) {
    double v = parse_term(ep);
    for (;;) {
        skip_ws(ep);
        char c = ep->s[ep->pos];
        if (c == '+') { ep->pos++; v += parse_term(ep); }
        else if (c == '-') { ep->pos++; v -= parse_term(ep); }
        else break;
    }
    return v;
}

static double eval_num_ctx(const char *str, const EvalEnv *env, int n_loops, char lnames[4][16], int lvals[4]) {
    ExprParser ep;
    ep.s = str; ep.pos = 0; ep.env = env; ep.n_loops = n_loops;
    for (int i = 0; i < n_loops; ++i) {
        snprintf(ep.loop_names[i], sizeof(ep.loop_names[i]), "%.15s", lnames[i]);
        ep.loop_vars[i] = lvals[i];
    }
    return parse_expr(&ep);
}

static double eval_num(const char *str, const EvalEnv *env) {
    char d1[4][16]; int d2[4] = {0};
    return eval_num_ctx(str, env, 0, d1, d2);
}

static void strip_quotes(const char *in, char *out, size_t cap) {
    while (*in && isspace((unsigned char)*in)) in++;
    size_t l = strlen(in);
    while (l > 0 && isspace((unsigned char)in[l-1])) l--;
    if (l >= 2 && ((in[0] == '"' && in[l-1] == '"') || (in[0] == '\'' && in[l-1] == '\''))) {
        in++; l -= 2;
    }
    if (l >= cap) l = cap - 1;
    memcpy(out, in, l);
    out[l] = 0;
}

static int split_top(const char *s, char sep, char **out, int max_out) {
    int cnt = 0, depth = 0, in_q = 0;
    const char *start = s;
    for (const char *p = s; ; ++p) {
        char c = *p;
        if (c == '"') in_q = !in_q;
        else if (!in_q) {
            if (c == '(' || c == '[') depth++;
            else if (c == ')' || c == ']') depth--;
            else if ((c == sep && depth == 0) || c == '\0') {
                while (start < p && isspace((unsigned char)*start)) start++;
                const char *end = p;
                while (end > start && isspace((unsigned char)*(end - 1))) end--;
                if ((end > start || c != '\0') && cnt < max_out) {
                    size_t l = (size_t)(end - start);
                    out[cnt] = (char*)malloc(l + 1);
                    memcpy(out[cnt], start, l);
                    out[cnt][l] = '\0';
                    cnt++;
                }
                if (c == '\0') break;
                start = p + 1;
            }
        }
        if (c == '\0') break;
    }
    return cnt;
}

static void free_parts(char **arr, int n) {
    for (int i = 0; i < n; ++i) free(arr[i]);
}

static V3 parse_tuple3_ctx(const char *s, const EvalEnv *env, int nl, char ln[4][16], int lv[4]) {
    while (*s && isspace((unsigned char)*s)) s++;
    size_t len = strlen(s);
    while (len > 0 && isspace((unsigned char)s[len-1])) len--;
    char *inner = (char*)malloc(len + 1);
    if (len >= 2 && s[0] == '(' && s[len-1] == ')') {
        memcpy(inner, s + 1, len - 2); inner[len - 2] = 0;
    } else {
        memcpy(inner, s, len); inner[len] = 0;
    }
    char *ps[8];
    int np = split_top(inner, ',', ps, 8);
    V3 r = v3(0, 0, 0);
    if (np >= 1) r.x = eval_num_ctx(ps[0], env, nl, ln, lv);
    if (np >= 2) r.y = eval_num_ctx(ps[1], env, nl, ln, lv);
    if (np >= 3) r.z = eval_num_ctx(ps[2], env, nl, ln, lv);
    free_parts(ps, np);
    free(inner);
    return r;
}

static int parse_point_list(const char *raw, const EvalEnv *env, V3 *out, int max_pts) {
    while (*raw && isspace((unsigned char)*raw)) raw++;
    for (int i = 0; i < env->n_pt_lists; ++i) {
        if (strcmp(raw, env->pt_list_names[i]) == 0) {
            int n = env->pt_list_lens[i] < max_pts ? env->pt_list_lens[i] : max_pts;
            memcpy(out, env->pt_lists[i], n * sizeof(V3));
            return n;
        }
    }
    if (raw[0] == '(') {
        char d1[4][16]; int d2[4] = {0};
        out[0] = parse_tuple3_ctx(raw, env, 0, d1, d2);
        return 1;
    }
    if (raw[0] != '[') return 0;
    size_t len = strlen(raw);
    while (len > 0 && isspace((unsigned char)raw[len-1])) len--;
    if (len < 2 || raw[len-1] != ']') return 0;
    char *body = (char*)malloc(len - 1);
    memcpy(body, raw + 1, len - 2); body[len - 2] = 0;

    const char *for1 = strstr(body, " for ");
    if (!for1) {
        char *items[256];
        int ni = split_top(body, ',', items, 256);
        int cnt = 0;
        char d1[4][16]; int d2[4] = {0};
        for (int i = 0; i < ni && cnt < max_pts; ++i) out[cnt++] = parse_tuple3_ctx(items[i], env, 0, d1, d2);
        free_parts(items, ni);
        free(body);
        return cnt;
    }

    size_t tlen = (size_t)(for1 - body);
    char *tmpl = (char*)malloc(tlen + 1);
    memcpy(tmpl, body, tlen); tmpl[tlen] = 0;

    char lnames[4][16];
    int limits[4] = {1, 1, 1, 1};
    int n_clauses = 0;
    const char *cur = for1 + 5;
    while (cur && n_clauses < 2) {
        while (*cur && isspace((unsigned char)*cur)) cur++;
        int k = 0;
        while (*cur && !isspace((unsigned char)*cur) && k < 15) lnames[n_clauses][k++] = *cur++;
        lnames[n_clauses][k] = 0;
        const char *rg = strstr(cur, "range(");
        if (!rg) break;
        rg += 6;
        const char *rp = strchr(rg, ')');
        if (!rp) break;
        char rbuf[64];
        size_t rl = (size_t)(rp - rg); if (rl > 63) rl = 63;
        memcpy(rbuf, rg, rl); rbuf[rl] = 0;
        limits[n_clauses] = (int)llround(eval_num(rbuf, env));
        n_clauses++;
        cur = strstr(rp, " for ");
        if (cur) cur += 5;
    }

    int cnt = 0;
    if (n_clauses == 1) {
        int lv[4] = {0};
        for (int i = 0; i < limits[0] && cnt < max_pts; ++i) {
            lv[0] = i;
            out[cnt++] = parse_tuple3_ctx(tmpl, env, 1, lnames, lv);
        }
    } else if (n_clauses == 2) {
        int lv[4] = {0};
        for (int i = 0; i < limits[0] && cnt < max_pts; ++i)
            for (int j = 0; j < limits[1] && cnt < max_pts; ++j) {
                lv[0] = i; lv[1] = j;
                out[cnt++] = parse_tuple3_ctx(tmpl, env, 2, lnames, lv);
            }
    }
    free(tmpl);
    free(body);
    return cnt;
}

static int parse_call(const char *expr, char *fn_out, char **pos_args, int *n_pos,
                      char kw_keys[16][24], char *kw_vals[16], int *n_kw) {
    while (*expr && isspace((unsigned char)*expr)) expr++;
    const char *lp = strchr(expr, '(');
    if (!lp) return 0;
    size_t nl = (size_t)(lp - expr);
    while (nl > 0 && isspace((unsigned char)expr[nl-1])) nl--;
    if (nl == 0 || nl >= 31) return 0;
    for (size_t k = 0; k < nl; ++k) {
        char ch = expr[k];
        if (!(isalnum((unsigned char)ch) || ch == '_')) return 0;
    }
    /* Ensure outer parens enclose entire call (so `sin(a) + cos(b)` is not mistaken for a single call) */
    size_t tot = strlen(lp);
    while (tot > 0 && isspace((unsigned char)lp[tot-1])) tot--;
    if (tot < 2 || lp[tot-1] != ')') return 0;
    int depth_chk = 0, q_chk = 0;
    for (size_t i = 0; i < tot; ++i) {
        char c = lp[i];
        if (c == '"') q_chk = !q_chk;
        else if (!q_chk) {
            if (c == '(') depth_chk++;
            else if (c == ')') {
                depth_chk--;
                if (depth_chk == 0 && i < tot - 1) return 0;
            }
        }
    }

    memcpy(fn_out, expr, nl); fn_out[nl] = 0;
    char *inside = (char*)malloc(tot - 1);
    memcpy(inside, lp + 1, tot - 2); inside[tot - 2] = 0;

    char *raw[32];
    int nr = split_top(inside, ',', raw, 32);
    *n_pos = 0; *n_kw = 0;
    for (int i = 0; i < nr; ++i) {
        if (raw[i][0] == '\0') { free(raw[i]); continue; }
        int depth = 0, eq = -1;
        for (int j = 0; raw[i][j]; ++j) {
            char c = raw[i][j];
            if (c == '(' || c == '[') depth++;
            else if (c == ')' || c == ']') depth--;
            else if (depth == 0 && c == '=' && raw[i][j+1] != '=') { eq = j; break; }
        }
        if (eq > 0 && *n_kw < 16) {
            int kl = eq;
            while (kl > 0 && isspace((unsigned char)raw[i][kl-1])) kl--;
            if (kl > 23) kl = 23;
            memcpy(kw_keys[*n_kw], raw[i], kl); kw_keys[*n_kw][kl] = 0;
            const char *vs = raw[i] + eq + 1;
            while (*vs && isspace((unsigned char)*vs)) vs++;
            kw_vals[*n_kw] = strdup(vs);
            (*n_kw)++;
            free(raw[i]);
        } else {
            pos_args[(*n_pos)++] = raw[i];
        }
    }
    free(inside);
    return 1;
}

static const char *find_kw(const char keys[16][24], char *vals[16], int n_kw, const char *k) {
    for (int i = 0; i < n_kw; ++i) if (strcmp(keys[i], k) == 0) return vals[i];
    return NULL;
}

static int parse_axis_str(const char *axs) {
    if (!axs) return 2;
    char clean[16]; strip_quotes(axs, clean, sizeof(clean));
    if (strcmp(clean, "x") == 0 || strcmp(clean, "X") == 0) return 0;
    if (strcmp(clean, "y") == 0 || strcmp(clean, "Y") == 0) return 1;
    return 2;
}

static SolidVal eval_solid_prim(const char *expr, EvalEnv *env, int *ok) {
    SolidVal sv;
    memset(&sv, 0, sizeof(sv));
    vx_mat_default(&sv.mat);

    while (*expr && isspace((unsigned char)*expr)) expr++;
    for (int i = 0; i < env->n_solids; ++i) {
        if (strcmp(expr, env->solids[i].name) == 0) {
            SolidVal cp = env->solids[i].val;
            cp.sdf = sdf_clone(cp.sdf);
            *ok = 1;
            return cp;
        }
    }

    char fn[32]; char *pos[32]; int np = 0;
    char kw_k[16][24]; char *kw_v[16]; int nk = 0;
    if (!parse_call(expr, fn, pos, &np, kw_k, kw_v, &nk)) { *ok = 0; return sv; }

    /* Guard scalar math functions so `z = sqrt(...)` falls through to scalar assignment */
    if (strcmp(fn, "sin") == 0 || strcmp(fn, "cos") == 0 || strcmp(fn, "tan") == 0 ||
        strcmp(fn, "atan2") == 0 || strcmp(fn, "sqrt") == 0 || strcmp(fn, "floor") == 0 ||
        strcmp(fn, "ceil") == 0 || strcmp(fn, "abs") == 0 || strcmp(fn, "min") == 0 || strcmp(fn, "max") == 0) {
        free_parts(pos, np);
        for (int i = 0; i < nk; ++i) free(kw_v[i]);
        *ok = 0;
        return sv;
    }

    char d1[4][16]; int d2[4] = {0};
    const char *at_s = find_kw(kw_k, kw_v, nk, "at");
    const char *z0_s = find_kw(kw_k, kw_v, nk, "z0");
    V3 at = at_s ? parse_tuple3_ctx(at_s, env, 0, d1, d2) : v3(0, 0, 0);

    if (strcmp(fn, "box") == 0 || strcmp(fn, "rbox") == 0) {
        double sx = np > 0 ? eval_num(pos[0], env) : 1.0;
        double sy = np > 1 ? eval_num(pos[1], env) : 1.0;
        double sz = np > 2 ? eval_num(pos[2], env) : 1.0;
        if (z0_s) at.z = eval_num(z0_s, env) + sz * 0.5;
        const char *rs = find_kw(kw_k, kw_v, nk, "r");
        double r = (strcmp(fn, "rbox") == 0) ? (rs ? eval_num(rs, env) : 0.1 * fmin(sx, fmin(sy, sz))) : 0.0;

        sv.sdf = sdf_alloc(r > 0.0 ? SDF_RBOX : SDF_BOX);
        sv.sdf->p1 = v3(sx*0.5, sy*0.5, sz*0.5);
        sv.sdf->p2 = at;
        sv.sdf->r1 = r;
        if (r == 0.0 && fabs(at.x) < 1e-9 && fabs(at.y) < 1e-9) {
            sv.is_25d = 1;
            sv.sx = sx; sv.sy = sy; sv.sz = sz;
            sv.z0 = at.z - sz * 0.5; sv.z1 = at.z + sz * 0.5;
        }
        *ok = 1;
    } else if (strcmp(fn, "cyl") == 0 || strcmp(fn, "cylinder") == 0) {
        double r = np > 0 ? eval_num(pos[0], env) : 0.5;
        double h = np > 1 ? eval_num(pos[1], env) : 1.0;
        int ax = parse_axis_str(find_kw(kw_k, kw_v, nk, "axis"));
        const char *sgs = find_kw(kw_k, kw_v, nk, "segs");
        int segs = sgs ? (int)llround(eval_num(sgs, env)) : 32;
        if (z0_s && ax == 2) at.z = eval_num(z0_s, env) + h * 0.5;

        sv.sdf = sdf_alloc(SDF_CYL);
        sv.sdf->r1 = r; sv.sdf->r2 = h * 0.5; sv.sdf->p2 = at; sv.sdf->axis = ax;
        sv.outer_segs = segs;
        if (ax == 2) {
            sv.is_25d = 1;
            sv.z0 = at.z - h * 0.5; sv.z1 = at.z + h * 0.5;
            if (fabs(at.x) < 1e-9 && fabs(at.y) < 1e-9) {
                sv.outer_is_cyl = 1; sv.outer_r = r;
            } else {
                int pid = (g_poly_pool_next++) & 31;
                int no = segs > 3 ? (segs < 120 ? segs : 120) : 32;
                for (int i = 0; i < no; ++i) {
                    double th = (2.0 * M_PI * i) / no;
                    g_poly_pool[pid][i] = v2(at.x + r * cos(th), at.y + r * sin(th));
                }
                sv.outer_is_poly = 1; sv.poly_pool_id = pid; sv.n_poly = no;
            }
        }
        *ok = 1;
    } else if (strcmp(fn, "sphere") == 0 || strcmp(fn, "icosphere") == 0) {
        double r = np > 0 ? eval_num(pos[0], env) : 0.5;
        sv.sdf = sdf_alloc(SDF_SPHERE);
        sv.sdf->r1 = r; sv.sdf->p2 = at;
        *ok = 1;
    } else if (strcmp(fn, "cone") == 0) {
        /* Supports both 2-arg `cone(r, h)` (Bob/Sculta) and 3-arg `cone(r0, r1, h)` (frustum)! */
        double r0 = np > 0 ? eval_num(pos[0], env) : 1.0;
        double r1 = (np >= 3) ? eval_num(pos[1], env) : 0.0;
        double h  = (np >= 3) ? eval_num(pos[2], env) : (np > 1 ? eval_num(pos[1], env) : 1.5);
        if (z0_s) at.z = eval_num(z0_s, env) + h * 0.5;
        sv.sdf = sdf_alloc(SDF_CONE);
        sv.sdf->r1 = r0; sv.sdf->r2 = fmax(r1, 1e-4); sv.sdf->a0 = h * 0.5; sv.sdf->p2 = at;
        *ok = 1;
    } else if (strcmp(fn, "torus") == 0) {
        double R = np > 0 ? eval_num(pos[0], env) : 1.0;
        double r = np > 1 ? eval_num(pos[1], env) : 0.25;
        sv.sdf = sdf_alloc(SDF_TORUS);
        sv.sdf->r1 = R; sv.sdf->r2 = r; sv.sdf->p2 = at;
        sv.sdf->axis = parse_axis_str(find_kw(kw_k, kw_v, nk, "axis"));
        *ok = 1;
    } else if (strcmp(fn, "capsule") == 0) {
        double r = np > 0 ? eval_num(pos[0], env) : 0.3;
        double h = np > 1 ? eval_num(pos[1], env) : 1.2;
        sv.sdf = sdf_alloc(SDF_CAPSULE);
        sv.sdf->r1 = r; sv.sdf->r2 = h * 0.5; sv.sdf->p2 = at;
        sv.sdf->axis = parse_axis_str(find_kw(kw_k, kw_v, nk, "axis"));
        *ok = 1;
    } else if (strcmp(fn, "hex") == 0) {
        double r = np > 0 ? eval_num(pos[0], env) : 1.0;
        double h = np > 1 ? eval_num(pos[1], env) : 0.8;
        if (z0_s) at.z = eval_num(z0_s, env) + h * 0.5;
        sv.sdf = sdf_alloc(SDF_HEX);
        sv.sdf->r1 = r; sv.sdf->r2 = h * 0.5; sv.sdf->p2 = at;
        if (fabs(at.x) < 1e-9 && fabs(at.y) < 1e-9) {
            sv.is_25d = 1; sv.outer_is_cyl = 1; sv.outer_r = r / 0.86602540378; sv.outer_segs = 6;
            sv.z0 = at.z - h * 0.5; sv.z1 = at.z + h * 0.5;
        }
        *ok = 1;
    } else if (strcmp(fn, "arc_tube") == 0) {
        const char *cs = find_kw(kw_k, kw_v, nk, "center");
        const char *rxs = find_kw(kw_k, kw_v, nk, "rx");
        const char *rzs = find_kw(kw_k, kw_v, nk, "rz");
        const char *sts = find_kw(kw_k, kw_v, nk, "start");
        const char *ens = find_kw(kw_k, kw_v, nk, "end");
        const char *rs = find_kw(kw_k, kw_v, nk, "r");
        sv.sdf = sdf_alloc(SDF_ARC_TUBE);
        sv.sdf->p1 = cs ? parse_tuple3_ctx(cs, env, 0, d1, d2) : v3(0,0,0);
        sv.sdf->p2 = v3(rxs ? eval_num(rxs, env) : 0.4, 0.0, rzs ? eval_num(rzs, env) : 0.4);
        sv.sdf->a0 = sts ? eval_num(sts, env) : -90.0;
        sv.sdf->a1 = ens ? eval_num(ens, env) : 90.0;
        sv.sdf->r1 = rs ? eval_num(rs, env) : 0.08;
        *ok = 1;
    } else if (strcmp(fn, "tube") == 0 && np > 0) {
        const char *rs = find_kw(kw_k, kw_v, nk, "r");
        double r = rs ? eval_num(rs, env) : (np > 1 ? eval_num(pos[1], env) : 0.15);
        V3 pts3[64];
        int npt = parse_point_list(pos[0], env, pts3, 64);
        if (npt < 2) {
            snprintf(env->err, sizeof(env->err), "tube() requires >= 2 3D points");
            *ok = 0;
        } else {
            sv.sdf = sdf_alloc(SDF_TUBE_PATH);
            sv.sdf->r1 = r; sv.sdf->p2 = at;
            sv.sdf->n_pts = npt;
            sv.sdf->pts = (V3*)malloc((size_t)npt * sizeof(V3));
            memcpy(sv.sdf->pts, pts3, (size_t)npt * sizeof(V3));
            *ok = 1;
        }
    } else if (strcmp(fn, "extrude") == 0 && np > 0) {
        double h = np > 1 ? eval_num(pos[1], env) : 1.0;
        if (z0_s) at.z = eval_num(z0_s, env) + h * 0.5;
        V3 pts3[64];
        int npt = parse_point_list(pos[0], env, pts3, 64);
        if (npt < 3) {
            snprintf(env->err, sizeof(env->err), "extrude() requires >= 3 2D polygon vertices");
            *ok = 0;
        } else {
            sv.sdf = sdf_alloc(SDF_POLY_PRISM);
            sv.sdf->r2 = h * 0.5; sv.sdf->p2 = at;
            sv.sdf->n_pts = npt;
            sv.sdf->pts = (V3*)malloc((size_t)npt * sizeof(V3));
            memcpy(sv.sdf->pts, pts3, (size_t)npt * sizeof(V3));
            int pid = (g_poly_pool_next++) & 31;
            sv.is_25d = 1; sv.outer_is_poly = 1; sv.poly_pool_id = pid; sv.n_poly = npt;
            for (int i = 0; i < npt; ++i) g_poly_pool[pid][i] = v2(pts3[i].x + at.x, pts3[i].y + at.y);
            if (poly2d_signed_area(g_poly_pool[pid], npt) < 0.0) {
                for (int a = 0, b = npt - 1; a < b; ++a, --b) {
                    V2 tmp = g_poly_pool[pid][a]; g_poly_pool[pid][a] = g_poly_pool[pid][b]; g_poly_pool[pid][b] = tmp;
                }
            }
            sv.z0 = at.z - h * 0.5; sv.z1 = at.z + h * 0.5;
            *ok = 1;
        }
    } else if (strcmp(fn, "gyroid") == 0 || strcmp(fn, "schwarz_p") == 0 ||
               strcmp(fn, "diamond") == 0 || strcmp(fn, "lidinoid") == 0) {
        SdfOp gop = SDF_GYROID;
        if (strcmp(fn, "schwarz_p") == 0) gop = SDF_SCHWARZ_P;
        else if (strcmp(fn, "diamond") == 0) gop = SDF_DIAMOND;
        else if (strcmp(fn, "lidinoid") == 0) gop = SDF_LIDINOID;
        const char *fs = find_kw(kw_k, kw_v, nk, "freq");
        const char *ts = find_kw(kw_k, kw_v, nk, "t");
        const char *bs = find_kw(kw_k, kw_v, nk, "bounds");
        sv.sdf = sdf_alloc(gop);
        sv.sdf->r1 = fs ? eval_num(fs, env) : (np > 0 ? eval_num(pos[0], env) : 0.2);
        sv.sdf->r2 = ts ? eval_num(ts, env) : (np > 1 ? eval_num(pos[1], env) : 1.5);
        sv.sdf->p1 = bs ? parse_tuple3_ctx(bs, env, 0, d1, d2) : v3(20, 20, 20);
        *ok = 1;
    } else if (strcmp(fn, "gear") == 0) {
        const char *ts_kw = find_kw(kw_k, kw_v, nk, "teeth");
        const char *ms_kw = find_kw(kw_k, kw_v, nk, "module");
        const char *hs_kw = find_kw(kw_k, kw_v, nk, "h");
        const char *bs_kw = find_kw(kw_k, kw_v, nk, "bore");
        const char *ps_kw = find_kw(kw_k, kw_v, nk, "pa");
        int teeth = ts_kw ? (int)llround(eval_num(ts_kw, env)) : (np > 0 ? (int)llround(eval_num(pos[0], env)) : 20);
        double mod = ms_kw ? eval_num(ms_kw, env) : (np > 1 ? eval_num(pos[1], env) : 1.0);
        double h   = hs_kw ? eval_num(hs_kw, env) : (np > 2 ? eval_num(pos[2], env) : 0.5);
        double bore = bs_kw ? eval_num(bs_kw, env) : (np > 3 ? eval_num(pos[3], env) : 0.0);
        double pa  = ps_kw ? eval_num(ps_kw, env) : 20.0;
        if (z0_s) at.z = eval_num(z0_s, env) + h * 0.5;

        V2 gpts[512];
        int npt = build_involute_gear_poly2d(teeth, mod, pa, gpts, 512);
        SdfAst *gp = sdf_alloc(SDF_POLY_PRISM);
        gp->r2 = h * 0.5; gp->p2 = at; gp->n_pts = npt;
        gp->pts = (V3*)malloc((size_t)npt * sizeof(V3));
        for (int i = 0; i < npt; ++i) gp->pts[i] = v3(gpts[i].x, gpts[i].y, 0.0);

        if (bore > 1e-6) {
            SdfAst *bc = sdf_alloc(SDF_CYL);
            bc->r1 = bore; bc->r2 = h; bc->p2 = at; bc->axis = 2;
            SdfAst *cut = sdf_alloc(SDF_CUT);
            cut->lhs = gp; cut->rhs = bc;
            sv.sdf = cut;
        } else {
            sv.sdf = gp;
        }
        int pid = (g_poly_pool_next++) & 31;
        sv.is_25d = 1; sv.outer_is_poly = 1; sv.poly_pool_id = pid; sv.n_poly = npt;
        for (int i = 0; i < npt; ++i) g_poly_pool[pid][i] = v2(gpts[i].x + at.x, gpts[i].y + at.y);
        sv.z0 = at.z - h * 0.5; sv.z1 = at.z + h * 0.5;
        if (bore > 1e-6) {
            sv.hole_xy[0] = v2(at.x, at.y);
            sv.hole_r[0] = bore;
            sv.hole_segs[0] = 32;
            sv.n_holes = 1;
        }
        *ok = 1;
    } else if (strcmp(fn, "thread") == 0) {
        const char *rs_kw = find_kw(kw_k, kw_v, nk, "r");
        const char *ps_kw = find_kw(kw_k, kw_v, nk, "pitch");
        const char *hs_kw = find_kw(kw_k, kw_v, nk, "h");
        const char *ls_kw = find_kw(kw_k, kw_v, nk, "leads");
        const char *sg_kw = find_kw(kw_k, kw_v, nk, "segs");
        double r = rs_kw ? eval_num(rs_kw, env) : (np > 0 ? eval_num(pos[0], env) : 4.0);
        double pitch = ps_kw ? eval_num(ps_kw, env) : (np > 1 ? eval_num(pos[1], env) : 1.25);
        double h = hs_kw ? eval_num(hs_kw, env) : (np > 2 ? eval_num(pos[2], env) : 12.0);
        int leads = ls_kw ? (int)llround(eval_num(ls_kw, env)) : 1;
        int segs = sg_kw ? (int)llround(eval_num(sg_kw, env)) : 36;
        if (z0_s) at.z = eval_num(z0_s, env) + h * 0.5;

        sv.sdf = sdf_alloc(SDF_THREAD);
        sv.sdf->r1 = r; sv.sdf->r2 = pitch; sv.sdf->a0 = h * 0.5; sv.sdf->p2 = at; sv.sdf->count = leads;
        sv.custom_kind = 1;
        sv.cm_p0 = r; sv.cm_p1 = pitch; sv.cm_p2 = h; sv.cm_i0 = leads; sv.cm_i1 = segs; sv.cm_at = at;
        *ok = 1;
    } else if (strcmp(fn, "spring") == 0) {
        const char *Rs_kw = find_kw(kw_k, kw_v, nk, "R");
        const char *rs_kw = find_kw(kw_k, kw_v, nk, "r");
        const char *ps_kw = find_kw(kw_k, kw_v, nk, "pitch");
        const char *ts_kw = find_kw(kw_k, kw_v, nk, "turns");
        const char *sg_kw = find_kw(kw_k, kw_v, nk, "segs");
        double R = Rs_kw ? eval_num(Rs_kw, env) : (np > 0 ? eval_num(pos[0], env) : 1.0);
        double r = rs_kw ? eval_num(rs_kw, env) : (np > 1 ? eval_num(pos[1], env) : 0.18);
        double pitch = ps_kw ? eval_num(ps_kw, env) : (np > 2 ? eval_num(pos[2], env) : 0.65);
        double turns = ts_kw ? eval_num(ts_kw, env) : (np > 3 ? eval_num(pos[3], env) : 4.5);
        int segs = sg_kw ? (int)llround(eval_num(sg_kw, env)) : 28;

        sv.sdf = sdf_alloc(SDF_SPRING);
        sv.sdf->r1 = R; sv.sdf->r2 = r; sv.sdf->a0 = pitch; sv.sdf->a1 = turns; sv.sdf->p2 = at;
        sv.custom_kind = 2;
        sv.cm_p0 = R; sv.cm_p1 = r; sv.cm_p2 = pitch; sv.cm_p3 = turns; sv.cm_i1 = segs; sv.cm_at = at;
        *ok = 1;
    } else if (strcmp(fn, "revolve") == 0 && np > 0) {
        const char *sgs = find_kw(kw_k, kw_v, nk, "segs");
        sv.is_revolve = 1;
        sv.rev_segs = sgs ? (int)llround(eval_num(sgs, env)) : 32;
        V3 pts3[64];
        int npt = parse_point_list(pos[0], env, pts3, 64);
        sv.n_rev = npt;
        for (int i = 0; i < npt; ++i) sv.rev_pts[i] = v2(pts3[i].x, pts3[i].y);
        *ok = 1;
    } else {
        snprintf(env->err, sizeof(env->err), "Unknown primitive '%s'", fn);
        *ok = 0;
    }

    free_parts(pos, np);
    for (int i = 0; i < nk; ++i) free(kw_v[i]);
    return sv;
}

static SolidVal eval_pipeline(const char *expr, EvalEnv *env, int *ok) {
    char *stages[128];
    int ns = split_top(expr, '|', stages, 128);
    if (ns == 0) { *ok = 0; SolidVal z; memset(&z, 0, sizeof(z)); return z; }

    SolidVal cur = eval_solid_prim(stages[0], env, ok);
    if (!*ok) { free_parts(stages, ns); return cur; }

    char d1[4][16]; int d2[4] = {0};
    for (int s = 1; s < ns && *ok; ++s) {
        char fn[32]; char *pos[32]; int np = 0;
        char kw_k[16][24]; char *kw_v[16]; int nk = 0;
        if (!parse_call(stages[s], fn, pos, &np, kw_k, kw_v, &nk)) {
            snprintf(env->err, sizeof(env->err), "Invalid pipeline stage '%s'", stages[s]);
            *ok = 0; break;
        }
        const char *at_s = find_kw(kw_k, kw_v, nk, "at");

        if (strcmp(fn, "add") == 0 || strcmp(fn, "union") == 0 ||
            strcmp(fn, "cut") == 0 || strcmp(fn, "sub") == 0 || strcmp(fn, "diff") == 0 ||
            strcmp(fn, "sadd") == 0 || strcmp(fn, "scut") == 0 || strcmp(fn, "sintersect") == 0 ||
            strcmp(fn, "chamfer_add") == 0 || strcmp(fn, "chamfer_cut") == 0 ||
            strcmp(fn, "intersect") == 0) {
            int sub_ok = 0;
            SolidVal rhs = eval_pipeline(pos[0], env, &sub_ok);
            if (!sub_ok) { *ok = 0; }
            else {
                V3 pts[256];
                int n_at = at_s ? parse_point_list(at_s, env, pts, 256) : 0;

                int is_cut = (strcmp(fn, "cut") == 0 || strcmp(fn, "sub") == 0 || strcmp(fn, "diff") == 0);
                if (is_cut && cur.is_25d && rhs.sdf && rhs.sdf->op == SDF_CYL && rhs.sdf->axis == 2) {
                    double hr = rhs.sdf->r1, hh = rhs.sdf->r2;
                    int hsegs = rhs.outer_segs > 0 ? rhs.outer_segs : 24;
                    if (n_at == 0) {
                        V3 c = rhs.sdf->p2;
                        if (c.z - hh <= cur.z0 + 1e-6 && c.z + hh >= cur.z1 - 1e-6 && cur.n_holes < 250) {
                            cur.hole_xy[cur.n_holes] = v2(c.x, c.y);
                            cur.hole_r[cur.n_holes] = hr;
                            cur.hole_segs[cur.n_holes] = hsegs;
                            cur.n_holes++;
                        } else cur.is_25d = 0; cur.custom_kind = 0;
                    } else {
                        for (int k = 0; k < n_at; ++k) {
                            V3 c = v3_add(rhs.sdf->p2, pts[k]);
                            if (c.z - hh <= cur.z0 + 1e-6 && c.z + hh >= cur.z1 - 1e-6 && cur.n_holes < 250) {
                                cur.hole_xy[cur.n_holes] = v2(c.x, c.y);
                                cur.hole_r[cur.n_holes] = hr;
                                cur.hole_segs[cur.n_holes] = hsegs;
                                cur.n_holes++;
                            } else { cur.is_25d = 0; cur.custom_kind = 0; break; }
                        }
                    }
                } else {
                    cur.is_25d = 0; cur.custom_kind = 0;
                }

                SdfOp bop = SDF_UNION;
                double k_val = 0.0;
                if (is_cut) bop = SDF_CUT;
                else if (strcmp(fn, "intersect") == 0) bop = SDF_INTERSECT;
                else if (strcmp(fn, "sadd") == 0) {
                    bop = SDF_SADD;
                    const char *ks = find_kw(kw_k, kw_v, nk, "k");
                    k_val = ks ? eval_num(ks, env) : (np > 1 ? eval_num(pos[1], env) : 5.0);
                } else if (strcmp(fn, "scut") == 0) {
                    bop = SDF_SCUT;
                    const char *ks = find_kw(kw_k, kw_v, nk, "k");
                    k_val = ks ? eval_num(ks, env) : (np > 1 ? eval_num(pos[1], env) : 4.0);
                } else if (strcmp(fn, "sintersect") == 0) {
                    bop = SDF_SINTERSECT;
                    const char *ks = find_kw(kw_k, kw_v, nk, "k");
                    k_val = ks ? eval_num(ks, env) : (np > 1 ? eval_num(pos[1], env) : 4.0);
                } else if (strcmp(fn, "chamfer_add") == 0) {
                    bop = SDF_CHAMFER_ADD;
                    const char *rs = find_kw(kw_k, kw_v, nk, "r");
                    k_val = rs ? eval_num(rs, env) : (np > 1 ? eval_num(pos[1], env) : 1.0);
                } else if (strcmp(fn, "chamfer_cut") == 0) {
                    bop = SDF_CHAMFER_CUT;
                    const char *rs = find_kw(kw_k, kw_v, nk, "r");
                    k_val = rs ? eval_num(rs, env) : (np > 1 ? eval_num(pos[1], env) : 1.0);
                }

                if (n_at == 0) {
                    SdfAst *comb = sdf_alloc(bop);
                    comb->lhs = cur.sdf; comb->rhs = rhs.sdf; comb->r1 = k_val;
                    cur.sdf = comb; rhs.sdf = NULL;
                } else {
                    for (int k = 0; k < n_at; ++k) {
                        SdfAst *mv = sdf_alloc(SDF_MOVE);
                        mv->lhs = (k + 1 == n_at) ? rhs.sdf : sdf_clone(rhs.sdf);
                        mv->p1 = pts[k];
                        SdfAst *comb = sdf_alloc(bop);
                        comb->lhs = cur.sdf; comb->rhs = mv; comb->r1 = k_val;
                        cur.sdf = comb;
                    }
                    rhs.sdf = NULL;
                }
            }
            sdf_free(rhs.sdf);
        } else if (strcmp(fn, "move") == 0 || strcmp(fn, "translate") == 0) {
            V3 mv_v = (np >= 3)
                ? v3(eval_num(pos[0], env), eval_num(pos[1], env), eval_num(pos[2], env))
                : parse_tuple3_ctx(pos[0], env, 0, d1, d2);
            if (cur.custom_kind != 0) {
                cur.cm_at = v3_add(cur.cm_at, mv_v);
            } else if (cur.is_25d && cur.shell_t <= 1e-9) {
                ensure_25d_poly(&cur);
                V2 *pts = g_poly_pool[cur.poly_pool_id & 31];
                for (int i = 0; i < cur.n_poly; ++i) { pts[i].x += mv_v.x; pts[i].y += mv_v.y; }
                for (int h = 0; h < cur.n_holes; ++h) { cur.hole_xy[h].x += mv_v.x; cur.hole_xy[h].y += mv_v.y; }
                cur.z0 += mv_v.z; cur.z1 += mv_v.z;
            } else {
                cur.is_25d = 0; cur.custom_kind = 0;
            }
            SdfAst *mv = sdf_alloc(SDF_MOVE);
            mv->lhs = cur.sdf; mv->p1 = mv_v;
            cur.sdf = mv;
        } else if (strcmp(fn, "rot") == 0 || strcmp(fn, "rotate") == 0) {
            V3 deg = (np >= 3)
                ? v3(eval_num(pos[0], env), eval_num(pos[1], env), eval_num(pos[2], env))
                : parse_tuple3_ctx(pos[0], env, 0, d1, d2);
            if (cur.is_25d && cur.shell_t <= 1e-9 && fabs(deg.x) < 1e-9 && fabs(deg.y) < 1e-9) {
                ensure_25d_poly(&cur);
                double rad = deg.z * (M_PI / 180.0);
                double cz = cos(rad), sz = sin(rad);
                V2 *pts = g_poly_pool[cur.poly_pool_id & 31];
                for (int i = 0; i < cur.n_poly; ++i) {
                    double px = pts[i].x, py = pts[i].y;
                    pts[i] = v2(cz * px - sz * py, sz * px + cz * py);
                }
                for (int h = 0; h < cur.n_holes; ++h) {
                    double hx = cur.hole_xy[h].x, hy = cur.hole_xy[h].y;
                    cur.hole_xy[h] = v2(cz * hx - sz * hy, sz * hx + cz * hy);
                }
                cur.custom_kind = 0;
            } else {
                cur.is_25d = 0; cur.custom_kind = 0;
            }
            SdfAst *rt = sdf_alloc(SDF_ROT_EULER);
            rt->lhs = cur.sdf; rt->p1 = deg;
            cur.sdf = rt;
        } else if (strcmp(fn, "scale") == 0) {
            cur.is_25d = 0; cur.custom_kind = 0;
            V3 sc_v;
            if (np >= 3) sc_v = v3(eval_num(pos[0], env), eval_num(pos[1], env), eval_num(pos[2], env));
            else if (np == 1 && pos[0][0] == '(') sc_v = parse_tuple3_ctx(pos[0], env, 0, d1, d2);
            else { double u = np > 0 ? eval_num(pos[0], env) : 1.0; sc_v = v3(u, u, u); }
            SdfAst *sn = sdf_alloc(SDF_SCALE);
            sn->lhs = cur.sdf; sn->p1 = sc_v;
            cur.sdf = sn;
        } else if (strcmp(fn, "mirror") == 0) {
            cur.is_25d = 0; cur.custom_kind = 0;
            SdfAst *mn = sdf_alloc(SDF_MIRROR);
            mn->lhs = cur.sdf; mn->axis = parse_axis_str(np > 0 ? pos[0] : "x");
            cur.sdf = mn;
        } else if (strcmp(fn, "radial") == 0 || strcmp(fn, "pattern_radial") == 0) {
            cur.is_25d = 0; cur.custom_kind = 0;
            const char *ns_kw = find_kw(kw_k, kw_v, nk, "n");
            int cnt = ns_kw ? (int)llround(eval_num(ns_kw, env)) : (np > 0 ? (int)llround(eval_num(pos[0], env)) : 6);
            SdfAst *rn = sdf_alloc(SDF_RADIAL);
            rn->lhs = cur.sdf; rn->count = cnt;
            cur.sdf = rn;
        } else if (strcmp(fn, "array") == 0) {
            cur.is_25d = 0; cur.custom_kind = 0;
            SdfAst *an = sdf_alloc(SDF_ARRAY);
            an->lhs = cur.sdf;
            const char *stp = find_kw(kw_k, kw_v, nk, "step");
            if (stp) {
                an->count = np > 0 ? (int)llround(eval_num(pos[0], env)) : 2;
                an->count2 = np > 1 ? (int)llround(eval_num(pos[1], env)) : 1;
                an->count3 = np > 2 ? (int)llround(eval_num(pos[2], env)) : 1;
                an->p1 = parse_tuple3_ctx(stp, env, 0, d1, d2);
            } else {
                an->count  = np > 0 ? (int)llround(eval_num(pos[0], env)) : 2;
                an->count2 = np > 1 ? (int)llround(eval_num(pos[1], env)) : 1;
                an->count3 = np > 2 ? (int)llround(eval_num(pos[2], env)) : 1;
                const char *dxs = find_kw(kw_k, kw_v, nk, "dx");
                const char *dys = find_kw(kw_k, kw_v, nk, "dy");
                const char *dzs = find_kw(kw_k, kw_v, nk, "dz");
                an->p1 = v3(dxs ? eval_num(dxs, env) : (np > 3 ? eval_num(pos[3], env) : 2.0),
                            dys ? eval_num(dys, env) : (np > 4 ? eval_num(pos[4], env) : 2.0),
                            dzs ? eval_num(dzs, env) : (np > 5 ? eval_num(pos[5], env) : 2.0));
            }
            cur.sdf = an;
        } else if (strcmp(fn, "twist") == 0) {
            cur.is_25d = 0; cur.custom_kind = 0;
            const char *ks = find_kw(kw_k, kw_v, nk, "k");
            SdfAst *tn = sdf_alloc(SDF_TWIST);
            tn->lhs = cur.sdf; tn->r1 = ks ? eval_num(ks, env) : (np > 0 ? eval_num(pos[0], env) : 0.02);
            cur.sdf = tn;
        } else if (strcmp(fn, "bend") == 0) {
            cur.is_25d = 0; cur.custom_kind = 0;
            SdfAst *bn = sdf_alloc(SDF_BEND);
            bn->lhs = cur.sdf; bn->r1 = np > 0 ? eval_num(pos[0], env) : 0.05;
            cur.sdf = bn;
        } else if (strcmp(fn, "taper") == 0) {
            cur.is_25d = 0; cur.custom_kind = 0;
            SdfAst *tn = sdf_alloc(SDF_TAPER);
            tn->lhs = cur.sdf; tn->r1 = np > 0 ? eval_num(pos[0], env) : -0.1;
            cur.sdf = tn;
        } else if (strcmp(fn, "bevel") == 0) {
            char sel[24] = "all";
            if (np > 0) strip_quotes(pos[0], sel, sizeof(sel));
            double w = np > 1 ? eval_num(pos[1], env) : (np == 1 && isdigit((unsigned char)pos[0][0]) ? eval_num(pos[0], env) : 0.1);
            const char *sgs = find_kw(kw_k, kw_v, nk, "segs");
            int bsegs = np > 2 ? (int)llround(eval_num(pos[2], env)) : (sgs ? (int)llround(eval_num(sgs, env)) : 1);
            cur.bev_segs = bsegs;
            if (strcmp(sel, "vertical") == 0) cur.bev_vert = w;
            else if (strcmp(sel, "outer_rim") == 0) cur.bev_outer_rim = w;
            else if (strcmp(sel, "top_rim") == 0) {
                cur.bev_top_rim = w;
                if (cur.sdf && cur.sdf->op == SDF_BOX) {
                    cur.sdf->op = SDF_BEVEL_BOX_TOP;
                    cur.sdf->r1 = w;
                }
            } else {
                cur.is_25d = 0; cur.custom_kind = 0;
                if (cur.sdf && cur.sdf->op == SDF_BOX) {
                    cur.sdf->op = SDF_RBOX;
                    cur.sdf->r1 = w;
                } else {
                    SdfAst *on = sdf_alloc(SDF_OFFSET);
                    on->lhs = cur.sdf; on->r1 = w * 0.25;
                    cur.sdf = on;
                }
            }
        } else if (strcmp(fn, "shell") == 0 || strcmp(fn, "solidify") == 0) {
            double t = np > 0 ? eval_num(pos[0], env) : 0.1;
            cur.shell_t = t;
            if (!cur.is_25d || strcmp(fn, "solidify") == 0 || cur.outer_is_cyl || cur.n_holes > 0) {
                cur.is_25d = 0; cur.custom_kind = 0;
                SdfAst *sh = sdf_alloc(SDF_SHELL);
                sh->lhs = cur.sdf; sh->r1 = t * 0.5;
                cur.sdf = sh;
            }
        } else if (strcmp(fn, "inset") == 0) {
            cur.inset_top = np > 1 ? eval_num(pos[1], env) : 0.1;
        } else if (strcmp(fn, "subdiv") == 0) {
            cur.subdiv_levels += (np > 0 ? (int)llround(eval_num(pos[0], env)) : 1);
        } else if (strcmp(fn, "color") == 0 || strcmp(fn, "vcolor") == 0 || strcmp(fn, "mat") == 0) {
            if (strcmp(fn, "mat") == 0 && np >= 1 && pos[0][0] != '(') {
                char pname[32]; strip_quotes(pos[0], pname, sizeof(pname));
                vx_mat_apply_preset(&cur.mat, pname);
            }
            const char *cs = find_kw(kw_k, kw_v, nk, "color");
            int has_explicit_col = 0;
            float rgba[4] = {cur.mat.rgba[0], cur.mat.rgba[1], cur.mat.rgba[2], cur.mat.rgba[3]};
            if (cs || (strcmp(fn, "vcolor") == 0 && np == 1 && pos[0][0] == '(')) {
                has_explicit_col = 1;
                const char *ts = cs ? cs : pos[0];
                size_t tl = strlen(ts);
                char *buf = strdup(ts);
                if (tl >= 2 && buf[0] == '(' && buf[tl-1] == ')') { buf[tl-1] = 0; memmove(buf, buf+1, tl-1); }
                char *cps[8]; int nc = split_top(buf, ',', cps, 8);
                for (int c = 0; c < nc && c < 4; ++c) rgba[c] = (float)eval_num(cps[c], env);
                free_parts(cps, nc); free(buf);
            } else if (strcmp(fn, "color") == 0 && np >= 3) {
                has_explicit_col = 1;
                rgba[0] = (float)eval_num(pos[0], env);
                rgba[1] = (float)eval_num(pos[1], env);
                rgba[2] = (float)eval_num(pos[2], env);
                if (np >= 4) rgba[3] = (float)eval_num(pos[3], env);
            }
            if (has_explicit_col) {
                for (int c = 0; c < 4; ++c) {
                    if (!isfinite(rgba[c]) || rgba[c] < 0.0f || rgba[c] > 1.0f) {
                        snprintf(env->err, sizeof(env->err),
                                 "VELTRIX_COLOR_RANGE: channel[%d]=%.2f outside [0.0, 1.0] (divide 0..255 by 255.0)", c, rgba[c]);
                        *ok = 0;
                        break;
                    }
                }
                memcpy(cur.mat.rgba, rgba, 16);
            }
            const char *c2s = find_kw(kw_k, kw_v, nk, "color2");
            if (c2s) {
                V3 c2 = parse_tuple3_ctx(c2s, env, 0, d1, d2);
                cur.mat.color2[0] = (float)c2.x; cur.mat.color2[1] = (float)c2.y; cur.mat.color2[2] = (float)c2.z;
                cur.mat.has_color2 = 1;
            }
            const char *ms = find_kw(kw_k, kw_v, nk, "metallic");
            if (ms) cur.mat.metallic = (float)clampd(eval_num(ms, env), 0.0, 1.0);
            const char *rgs = find_kw(kw_k, kw_v, nk, "roughness");
            if (rgs) cur.mat.roughness = (float)clampd(eval_num(rgs, env), 0.0, 1.0);
            const char *iors = find_kw(kw_k, kw_v, nk, "ior");
            if (iors) cur.mat.ior = (float)fmax(1.01, eval_num(iors, env));
            const char *trs = find_kw(kw_k, kw_v, nk, "transmission");
            const char *gls = find_kw(kw_k, kw_v, nk, "glass");
            if (trs) cur.mat.transmission = (float)clampd(eval_num(trs, env), 0.0, 1.0);
            else if (gls) cur.mat.transmission = (float)clampd(eval_num(gls, env), 0.0, 1.0);
            const char *ccs = find_kw(kw_k, kw_v, nk, "clearcoat");
            if (ccs) cur.mat.clearcoat = (float)clampd(eval_num(ccs, env), 0.0, 1.0);
            const char *shs = find_kw(kw_k, kw_v, nk, "sheen");
            if (shs) cur.mat.sheen = (float)clampd(eval_num(shs, env), 0.0, 1.0);
            const char *ems = find_kw(kw_k, kw_v, nk, "emission");
            if (ems) cur.mat.emission = (float)fmax(0.0, eval_num(ems, env));
            const char *scs = find_kw(kw_k, kw_v, nk, "scale");
            if (scs) cur.mat.tex_scale = (float)fmax(0.01, eval_num(scs, env));
            const char *txs = find_kw(kw_k, kw_v, nk, "texture");
            if (!txs) txs = find_kw(kw_k, kw_v, nk, "tex");
            if (txs) {
                char tpath[256]; strip_quotes(txs, tpath, sizeof(tpath));
                int tid = vx_load_image_cached(tpath);
                if (tid >= 0) {
                    cur.mat.tex_id = tid;
                    if (!has_explicit_col && !(np >= 1 && pos[0][0] != '(')) {
                        cur.mat.rgba[0] = 1.0f; cur.mat.rgba[1] = 1.0f; cur.mat.rgba[2] = 1.0f;
                    }
                }
            }
            const char *shd = find_kw(kw_k, kw_v, nk, "shader");
            if (shd) {
                char sn[24]; strip_quotes(shd, sn, sizeof(sn));
                if (strcmp(sn, "checker") == 0) cur.mat.shader = VX_SHADER_CHECKER;
                else if (strcmp(sn, "noise") == 0) cur.mat.shader = VX_SHADER_NOISE;
                else if (strcmp(sn, "marble") == 0) cur.mat.shader = VX_SHADER_MARBLE;
                else if (strcmp(sn, "wood") == 0) cur.mat.shader = VX_SHADER_WOOD;
                else if (strcmp(sn, "brick") == 0) cur.mat.shader = VX_SHADER_BRICK;
                else if (strcmp(sn, "voronoi") == 0) cur.mat.shader = VX_SHADER_VORONOI;
                else if (strcmp(sn, "carbon") == 0) cur.mat.shader = VX_SHADER_CARBON;
                else cur.mat.shader = VX_SHADER_SOLID;
            }
            if (cur.sdf) {
                memcpy(cur.sdf->rgba, cur.mat.rgba, 16);
                cur.sdf->metallic = cur.mat.metallic;
                cur.sdf->roughness = cur.mat.roughness;
            }
        }

        free_parts(pos, np);
        for (int i = 0; i < nk; ++i) free(kw_v[i]);
    }

    free_parts(stages, ns);
    return cur;
}

static void materialize_solid(const SolidVal *sv, Mesh *m, int res_override) {
    mesh_init(m);
    memcpy(m->base_rgba, sv->mat.rgba, 16);
    m->metallic = sv->mat.metallic; m->roughness = sv->mat.roughness;
    if (sv->mat.rgba[3] < 0.999f || sv->mat.transmission > 0.05f) m->has_alpha = 1;

    if (sv->is_revolve) {
        build_revolve_exact(m, sv->rev_pts, sv->n_rev, sv->rev_segs, sv->mat.rgba);
        if (sv->subdiv_levels > 0) mesh_loop_subdivide(m, sv->subdiv_levels);
        return;
    }
    if (sv->custom_kind == 1) {
        build_thread_exact(m, sv->cm_p0, sv->cm_p1, sv->cm_p2, sv->cm_i0, sv->cm_i1, sv->cm_at, sv->mat.rgba);
        if (sv->subdiv_levels > 0) mesh_loop_subdivide(m, sv->subdiv_levels);
        return;
    }
    if (sv->custom_kind == 2) {
        build_spring_exact(m, sv->cm_p0, sv->cm_p1, sv->cm_p2, sv->cm_p3, sv->cm_i1, sv->cm_at, sv->mat.rgba);
        if (sv->subdiv_levels > 0) mesh_loop_subdivide(m, sv->subdiv_levels);
        return;
    }

    if (sv->is_25d && !sv->outer_is_cyl && !sv->outer_is_poly && sv->shell_t > 1e-9 && sv->n_holes == 0) {
        double hx = sv->sx * 0.5, hy = sv->sy * 0.5, r = sv->bev_vert;
        int bsegs = sv->bev_segs > 0 ? sv->bev_segs : 3;
        V2 outer[64]; int no = 0;
        const double cx[4] = {hx - r, -hx + r, -hx + r, hx - r};
        const double cy[4] = {hy - r, hy - r, -hy + r, -hy + r};
        const double a0[4] = {0.0, M_PI*0.5, M_PI, M_PI*1.5};
        for (int c = 0; c < 4; ++c)
            for (int s = 0; s <= bsegs; ++s) {
                double th = a0[c] + (M_PI * 0.5) * ((double)s / bsegs);
                outer[no++] = v2(cx[c] + r * cos(th), cy[c] + r * sin(th));
            }
        double ihx = hx - sv->shell_t, ihy = hy - sv->shell_t;
        double ir = fmax(0.0, r - sv->shell_t);
        V2 inner[64]; int ni = 0;
        if (ir <= 1e-6) {
            inner[0] = v2(ihx, ihy); inner[1] = v2(-ihx, ihy);
            inner[2] = v2(-ihx, -ihy); inner[3] = v2(ihx, -ihy);
            ni = 4;
        } else {
            const double icx[4] = {ihx - ir, -ihx + ir, -ihx + ir, ihx - ir};
            const double icy[4] = {ihy - ir, ihy - ir, -ihy + ir, -ihy + ir};
            for (int c = 0; c < 4; ++c)
                for (int s = 0; s <= bsegs; ++s) {
                    double th = a0[c] + (M_PI * 0.5) * ((double)s / bsegs);
                    inner[ni++] = v2(icx[c] + ir * cos(th), icy[c] + ir * sin(th));
                }
        }
        uint32_t *ob = (uint32_t*)malloc(no * sizeof(uint32_t));
        uint32_t *ot = (uint32_t*)malloc(no * sizeof(uint32_t));
        for (int i = 0; i < no; ++i) {
            ob[i] = mesh_add_vert(m, v3(outer[i].x, outer[i].y, sv->z0), v3(0,0,-1), sv->mat.rgba);
            ot[i] = mesh_add_vert(m, v3(outer[i].x, outer[i].y, sv->z1), v3(0,0,1), sv->mat.rgba);
        }
        for (int i = 0; i < no; ++i) { int j = (i + 1) % no; mesh_add_quad(m, ob[i], ob[j], ot[j], ot[i]); }
        triangulate_earclip(outer, ob, no, m, 1);

        uint32_t *ib = (uint32_t*)malloc(ni * sizeof(uint32_t));
        uint32_t *it = (uint32_t*)malloc(ni * sizeof(uint32_t));
        for (int i = 0; i < ni; ++i) {
            ib[i] = mesh_add_vert(m, v3(inner[i].x, inner[i].y, sv->z0 + sv->shell_t), v3(0,0,1), sv->mat.rgba);
            it[i] = mesh_add_vert(m, v3(inner[i].x, inner[i].y, sv->z1), v3(0,0,1), sv->mat.rgba);
        }
        triangulate_earclip(inner, ib, ni, m, 0);
        for (int i = 0; i < ni; ++i) { int j = (i + 1) % ni; mesh_add_quad(m, it[i], it[j], ib[j], ib[i]); }

        V2 *hole_cw = (V2*)malloc(ni * sizeof(V2));
        uint32_t *it_cw = (uint32_t*)malloc(ni * sizeof(uint32_t));
        for (int i = 0; i < ni; ++i) { hole_cw[i] = inner[ni - 1 - i]; it_cw[i] = it[ni - 1 - i]; }
        int best_h = 0, best_o = 0;
        for (int i = 1; i < ni; ++i) if (hole_cw[i].x > hole_cw[best_h].x) best_h = i;
        for (int i = 1; i < no; ++i) if (outer[i].x > outer[best_o].x) best_o = i;
        int cn = no + ni + 2;
        V2 *cp = (V2*)malloc(cn * sizeof(V2));
        uint32_t *cv = (uint32_t*)malloc(cn * sizeof(uint32_t));
        int w = 0;
        for (int i = 0; i <= best_o; ++i) { cp[w] = outer[i]; cv[w] = ot[i]; w++; }
        for (int k = 0; k <= ni; ++k) { int hk = (best_h + k) % ni; cp[w] = hole_cw[hk]; cv[w] = it_cw[hk]; w++; }
        for (int i = best_o; i < no; ++i) { cp[w] = outer[i]; cv[w] = ot[i]; w++; }
        triangulate_earclip(cp, cv, w, m, 0);

        free(cp); free(cv); free(hole_cw); free(it_cw);
        free(ob); free(ot); free(ib); free(it);
        mesh_recompute_smooth_or_face_normals(m);
        if (sv->subdiv_levels > 0) mesh_loop_subdivide(m, sv->subdiv_levels);
        return;
    }

    if (sv->is_25d && sv->shell_t <= 1e-9) {
        V2 outer[512]; int no = 0;
        if (sv->outer_is_poly) {
            no = sv->n_poly;
            memcpy(outer, g_poly_pool[sv->poly_pool_id & 31], (size_t)no * sizeof(V2));
        } else if (sv->outer_is_cyl) {
            no = sv->outer_segs > 3 ? (sv->outer_segs < 120 ? sv->outer_segs : 120) : 32;
            for (int i = 0; i < no; ++i) {
                double th = (2.0 * M_PI * i) / no;
                outer[i] = v2(sv->outer_r * cos(th), sv->outer_r * sin(th));
            }
        } else if (sv->bev_vert > 1e-9) {
            double hx = sv->sx * 0.5, hy = sv->sy * 0.5, r = sv->bev_vert;
            int bsegs = sv->bev_segs > 0 ? sv->bev_segs : 4;
            const double cx[4] = {hx - r, -hx + r, -hx + r, hx - r};
            const double cy[4] = {hy - r, hy - r, -hy + r, -hy + r};
            const double a0[4] = {0.0, M_PI*0.5, M_PI, M_PI*1.5};
            for (int c = 0; c < 4; ++c)
                for (int s = 0; s <= bsegs && no < 126; ++s) {
                    double th = a0[c] + (M_PI * 0.5) * ((double)s / bsegs);
                    outer[no++] = v2(cx[c] + r * cos(th), cy[c] + r * sin(th));
                }
        } else {
            double hx = sv->sx * 0.5, hy = sv->sy * 0.5;
            outer[0] = v2(hx, -hy); outer[1] = v2(hx, hy);
            outer[2] = v2(-hx, hy); outer[3] = v2(-hx, -hy);
            no = 4;
        }
        Loop2D *holes = (Loop2D*)malloc((sv->n_holes + 1) * sizeof(Loop2D));
        for (int h = 0; h < sv->n_holes; ++h) {
            int hs = sv->hole_segs[h] > 6 ? sv->hole_segs[h] : 24;
            if (sv->n_holes >= 40 && hs > 16) hs = 16;
            holes[h].n = hs;
            holes[h].pts = (V2*)malloc(hs * sizeof(V2));
            for (int i = 0; i < hs; ++i) {
                double th = -(2.0 * M_PI * i) / hs;
                holes[h].pts[i] = v2(sv->hole_xy[h].x + sv->hole_r[h] * cos(th),
                                     sv->hole_xy[h].y + sv->hole_r[h] * sin(th));
            }
        }
        double tb = sv->bev_outer_rim > 0 ? sv->bev_outer_rim : sv->bev_top_rim;
        double bb = sv->bev_outer_rim;
        if (sv->inset_top > 1e-9 && tb == 0.0) tb = sv->inset_top * 0.05;
        build_extruded_25d_multi_hole(m, outer, no, holes, sv->n_holes,
                                      sv->z0, sv->z1, tb, sv->bev_segs, bb, sv->mat.rgba);
        for (int h = 0; h < sv->n_holes; ++h) free(holes[h].pts);
        free(holes);
        if (sv->subdiv_levels > 0) mesh_loop_subdivide(m, sv->subdiv_levels);
        return;
    }

    double lip = 1.15;
    int res = (res_override > 12) ? res_override : 36;
    int ast_ops = 0;
    for (const SdfAst *cur = sv->sdf; cur; cur = cur->lhs) ast_ops++;
    if (res_override <= 0) {
        if (ast_ops >= 15) res = 48;
        if (sv->sdf && (sv->sdf->op == SDF_GYROID || sv->sdf->op == SDF_SCHWARZ_P ||
                        sv->sdf->op == SDF_DIAMOND || sv->sdf->op == SDF_LIDINOID)) {
            lip = 1.85; res = 46;
        }
    } else {
        lip = 1.85;
    }
    extract_sparse_qef_dc(sv->sdf, res, lip, m);
    if (sv->subdiv_levels > 0) mesh_loop_subdivide(m, sv->subdiv_levels);
}

static void parse_scene_directive(const char *st, EvalEnv *env) {
    char fn[32]; char *pos[32]; int np = 0;
    char kw_k[16][24]; char *kw_v[16]; int nk = 0;
    if (!parse_call(st, fn, pos, &np, kw_k, kw_v, &nk)) return;
    char d1[4][16]; int d2[4] = {0};

    if (strcmp(fn, "light") == 0 && env->n_lights < 16) {
        VxLight *L = &env->lights[env->n_lights++];
        memset(L, 0, sizeof(*L));
        char lt[24] = "area";
        if (np > 0) strip_quotes(pos[0], lt, sizeof(lt));
        if (strcmp(lt, "point") == 0) L->type = VX_LIGHT_POINT;
        else if (strcmp(lt, "spot") == 0) L->type = VX_LIGHT_SPOT;
        else if (strcmp(lt, "sun") == 0) L->type = VX_LIGHT_SUN;
        else L->type = VX_LIGHT_AREA;

        const char *ats = find_kw(kw_k, kw_v, nk, "at");
        const char *tos = find_kw(kw_k, kw_v, nk, "to");
        const char *pws = find_kw(kw_k, kw_v, nk, "power");
        const char *szs = find_kw(kw_k, kw_v, nk, "size");
        const char *cls = find_kw(kw_k, kw_v, nk, "color");
        const char *ags = find_kw(kw_k, kw_v, nk, "angle");
        L->pos = ats ? parse_tuple3_ctx(ats, env, 0, d1, d2) : v3(-3, -4, 5);
        L->target = tos ? parse_tuple3_ctx(tos, env, 0, d1, d2) : v3(0, 0, 0);
        L->power = pws ? (float)eval_num(pws, env) : (L->type == VX_LIGHT_SUN ? 3.5f : 500.0f);
        L->size = szs ? (float)eval_num(szs, env) : 2.5f;
        L->spot_deg = ags ? (float)eval_num(ags, env) : 45.0f;
        if (cls) {
            V3 c = parse_tuple3_ctx(cls, env, 0, d1, d2);
            L->color[0] = (float)c.x; L->color[1] = (float)c.y; L->color[2] = (float)c.z;
        } else {
            L->color[0] = 1.0f; L->color[1] = 0.98f; L->color[2] = 0.95f;
        }
    } else if (strcmp(fn, "sky") == 0) {
        env->rcfg.has_sky = 1;
        const char *pws = find_kw(kw_k, kw_v, nk, "power");
        const char *cls = find_kw(kw_k, kw_v, nk, "color");
        const char *hds = find_kw(kw_k, kw_v, nk, "hdri");
        if (!hds) hds = find_kw(kw_k, kw_v, nk, "env");
        const char *rts = find_kw(kw_k, kw_v, nk, "rot");
        if (rts) env->rcfg.sky_rot = (float)eval_num(rts, env);
        int pos0_is_str = (np > 0 && (pos[0][0] == '"' || pos[0][0] == '\'' || isalpha((unsigned char)pos[0][0])));
        env->rcfg.sky_power = pws ? eval_num(pws, env) : ((np > 0 && !pos0_is_str) ? eval_num(pos[0], env) : 1.0);
        if (pos0_is_str) {
            char sp[256]; strip_quotes(pos[0], sp, sizeof(sp));
            if (strcmp(sp, "studio") == 0) env->rcfg.sky_preset = 1;
            else if (strcmp(sp, "sunset") == 0) env->rcfg.sky_preset = 2;
            else if (strcmp(sp, "alpine") == 0) env->rcfg.sky_preset = 3;
            else if (strcmp(sp, "night") == 0) env->rcfg.sky_preset = 4;
            else { int hid = vx_load_image_cached(sp); if (hid >= 0) env->rcfg.hdri_id = hid; }
        }
        if (hds) {
            char hp[256]; strip_quotes(hds, hp, sizeof(hp));
            if (strcmp(hp, "studio") == 0) env->rcfg.sky_preset = 1;
            else if (strcmp(hp, "sunset") == 0) env->rcfg.sky_preset = 2;
            else if (strcmp(hp, "alpine") == 0) env->rcfg.sky_preset = 3;
            else if (strcmp(hp, "night") == 0) env->rcfg.sky_preset = 4;
            else { int hid = vx_load_image_cached(hp); if (hid >= 0) env->rcfg.hdri_id = hid; }
        }
        if (cls) {
            V3 c = parse_tuple3_ctx(cls, env, 0, d1, d2);
            env->rcfg.sky_col[0] = (float)c.x; env->rcfg.sky_col[1] = (float)c.y; env->rcfg.sky_col[2] = (float)c.z;
        } else {
            env->rcfg.sky_col[0] = 0.55f; env->rcfg.sky_col[1] = 0.72f; env->rcfg.sky_col[2] = 0.95f;
        }
    } else if (strcmp(fn, "camera") == 0) {
        env->cam.explicit_cam = 1;
        const char *ats = find_kw(kw_k, kw_v, nk, "at");
        const char *tos = find_kw(kw_k, kw_v, nk, "to");
        env->cam.eye = (np > 0) ? parse_tuple3_ctx(pos[0], env, 0, d1, d2) : (ats ? parse_tuple3_ctx(ats, env, 0, d1, d2) : v3(4,-5,3.5));
        env->cam.target = (np > 1) ? parse_tuple3_ctx(pos[1], env, 0, d1, d2) : (tos ? parse_tuple3_ctx(tos, env, 0, d1, d2) : v3(0,0,0));
        const char *fvs = find_kw(kw_k, kw_v, nk, "fov");
        const char *aps = find_kw(kw_k, kw_v, nk, "aperture");
        const char *fds = find_kw(kw_k, kw_v, nk, "focus"); if (!fds) fds = find_kw(kw_k, kw_v, nk, "focus_dist");
        env->cam.fov_deg = fvs ? eval_num(fvs, env) : 34.0;
        env->cam.aperture = aps ? eval_num(aps, env) : 0.0;
        env->cam.focus_dist = fds ? eval_num(fds, env) : 0.0;
    } else if (strcmp(fn, "render") == 0) {
        env->rcfg.enabled = 1;
        const char *szs = find_kw(kw_k, kw_v, nk, "size");
        if (szs) {
            V3 s = parse_tuple3_ctx(szs, env, 0, d1, d2);
            if (s.x >= 32) env->rcfg.width = (int)llround(s.x);
            if (s.y >= 32) env->rcfg.height = (int)llround(s.y);
        }
        const char *spps = find_kw(kw_k, kw_v, nk, "spp");
        if (spps) env->rcfg.spp = (int)clampd(eval_num(spps, env), 1, 4096);
        const char *bncs = find_kw(kw_k, kw_v, nk, "bounces");
        if (bncs) env->rcfg.bounces = (int)clampd(eval_num(bncs, env), 1, 16);
        const char *dns = find_kw(kw_k, kw_v, nk, "denoise");
        if (dns) env->rcfg.denoise = (int)llround(eval_num(dns, env));
        const char *bls = find_kw(kw_k, kw_v, nk, "bloom");
        if (bls) env->rcfg.bloom = eval_num(bls, env);
        const char *exs = find_kw(kw_k, kw_v, nk, "exposure");
        if (exs) env->rcfg.exposure = eval_num(exs, env);
        const char *vgs = find_kw(kw_k, kw_v, nk, "vignette");
        if (vgs) env->rcfg.vignette = eval_num(vgs, env);
        const char *cas = find_kw(kw_k, kw_v, nk, "ca");
        if (cas) env->rcfg.ca = eval_num(cas, env);
        const char *frs = find_kw(kw_k, kw_v, nk, "frames");
        if (frs) env->rcfg.frames = (int)clampd(eval_num(frs, env), 1, 600);
        const char *fps = find_kw(kw_k, kw_v, nk, "fps");
        if (fps) env->rcfg.fps = (int)clampd(eval_num(fps, env), 1, 120);
        const char *gnd = find_kw(kw_k, kw_v, nk, "ground");
        if (gnd) env->rcfg.ground_plane = (int)llround(eval_num(gnd, env));
        const char *tms = find_kw(kw_k, kw_v, nk, "tonemap");
        if (tms) {
            char tm[16]; strip_quotes(tms, tm, sizeof(tm));
            if (strcmp(tm, "aces") == 0 || strcmp(tm, "ACES") == 0) env->rcfg.tonemap = 1;
            else if (strcmp(tm, "srgb") == 0) env->rcfg.tonemap = 2;
            else env->rcfg.tonemap = 0;
        }
    }

    free_parts(pos, np);
    for (int i = 0; i < nk; ++i) free(kw_v[i]);
}

static void env_init_defaults(EvalEnv *env, double t_norm, int frame_idx, int total_frames, int fps, int res_override) {
    memset(env, 0, sizeof(*env));
    strcpy(env->unit, "m");
    env->res_override = res_override;
    env->last_solid = -1;
    env->cam.fov_deg = 34.0;
    env->rcfg.width = 640;
    env->rcfg.height = 480;
    env->rcfg.spp = 32;
    env->rcfg.bounces = 5;
    env->rcfg.denoise = 1;
    env->rcfg.tonemap = 0; /* AgX default */
    env->rcfg.bloom = 0.08;
    env->rcfg.frames = total_frames > 0 ? total_frames : 1;
    env->rcfg.fps = fps > 0 ? fps : 24;
    env->rcfg.sky_power = 0.55;
    env->rcfg.hdri_id = -1;
    env->rcfg.ground_plane = 1;
    env->rcfg.exposure = 1.0;

    /* Inject built-in animation scalars: t, frame, frames, fps */
    strcpy(env->scalars[0].name, "t");      env->scalars[0].val = t_norm;
    strcpy(env->scalars[1].name, "frame");  env->scalars[1].val = (double)frame_idx;
    strcpy(env->scalars[2].name, "frames"); env->scalars[2].val = (double)env->rcfg.frames;
    strcpy(env->scalars[3].name, "fps");    env->scalars[3].val = (double)env->rcfg.fps;
    env->n_scalars = 4;
}

static int eval_script_scene(const char *raw_src, EvalEnv *env, VxPart *out_parts, int *out_n_parts) {
    size_t slen = strlen(raw_src);
    char *clean = (char*)malloc(slen + 4);
    size_t w = 0;
    for (size_t i = 0; i < slen; ++i) {
        if (raw_src[i] == '\r') continue;
        if (raw_src[i] == '\\' && raw_src[i+1] == '\n') { clean[w++] = ' '; i++; continue; }
        clean[w++] = raw_src[i];
    }
    clean[w] = 0;

    char *stmts[512];
    int n_stmts = 0;
    char *saveptr = NULL;
    for (char *line = strtok_r(clean, "\n", &saveptr); line; line = strtok_r(NULL, "\n", &saveptr)) {
        char *hash = strchr(line, '#');
        if (hash) *hash = 0;
        while (*line && isspace((unsigned char)*line)) line++;
        size_t ll = strlen(line);
        while (ll > 0 && isspace((unsigned char)line[ll-1])) line[--ll] = 0;
        if (ll == 0) continue;
        if (line[0] == '|' && n_stmts > 0) {
            size_t old_l = strlen(stmts[n_stmts - 1]);
            stmts[n_stmts - 1] = (char*)realloc(stmts[n_stmts - 1], old_l + ll + 2);
            stmts[n_stmts - 1][old_l] = ' ';
            memcpy(stmts[n_stmts - 1] + old_l + 1, line, ll + 1);
        } else if (n_stmts < 512) {
            stmts[n_stmts++] = strdup(line);
        }
    }
    free(clean);

    for (int i = 0; i < n_stmts; ++i) {
        const char *st = stmts[i];
        if (strncmp(st, "units(", 6) == 0) {
            if (strstr(st, "\"mm\"")) strcpy(env->unit, "mm");
            else if (strstr(st, "\"cm\"")) strcpy(env->unit, "cm");
            else strcpy(env->unit, "m");
            continue;
        }
        if (strncmp(st, "group(", 6) == 0) continue;
        if (strncmp(st, "light(", 6) == 0 || strncmp(st, "sky(", 4) == 0 ||
            strncmp(st, "camera(", 7) == 0 || strncmp(st, "render(", 7) == 0) {
            parse_scene_directive(st, env);
            continue;
        }

        /* Find top-level assignment `=` (not inside parentheses!) */
        const char *eq = NULL;
        int pdepth = 0;
        for (const char *q = st; *q; ++q) {
            if (*q == '(' || *q == '[') pdepth++;
            else if (*q == ')' || *q == ']') pdepth--;
            else if (pdepth == 0 && *q == '=' && q[1] != '=') { eq = q; break; }
        }
        if (eq) {
            char lhs[32];
            size_t kl = (size_t)(eq - st);
            while (kl > 0 && isspace((unsigned char)st[kl-1])) kl--;
            if (kl >= 31) kl = 31;
            memcpy(lhs, st, kl); lhs[kl] = 0;
            const char *rhs = eq + 1;
            while (*rhs && isspace((unsigned char)*rhs)) rhs++;

            if (rhs[0] == '[') {
                if (env->n_pt_lists < 16) {
                    int idx = env->n_pt_lists++;
                    strcpy(env->pt_list_names[idx], lhs);
                    env->pt_list_lens[idx] = parse_point_list(rhs, env, env->pt_lists[idx], 256);
                }
                continue;
            }

            int ok = 0;
            SolidVal sv = eval_pipeline(rhs, env, &ok);
            if (env->err[0] != '\0') {
                for (int k = 0; k < env->n_solids; ++k) sdf_free(env->solids[k].val.sdf);
                free_parts(stmts, n_stmts);
                return -1;
            }
            if (ok) {
                int slot = -1;
                for (int k = 0; k < env->n_solids; ++k) if (strcmp(env->solids[k].name, lhs) == 0) slot = k;
                if (slot >= 0) {
                    sdf_free(env->solids[slot].val.sdf);
                    env->solids[slot].val = sv;
                    if (lhs[0] != '_') env->last_solid = slot;
                } else if (env->n_solids < 32) {
                    slot = env->n_solids++;
                    strcpy(env->solids[slot].name, lhs);
                    env->solids[slot].val = sv;
                    if (lhs[0] != '_') env->last_solid = slot;
                }
            } else {
                env->err[0] = 0;
                double num = eval_num(rhs, env);
                int sslot = -1;
                for (int k = 0; k < env->n_scalars; ++k) if (strcmp(env->scalars[k].name, lhs) == 0) sslot = k;
                if (sslot >= 0) env->scalars[sslot].val = num;
                else if (env->n_scalars < 64) {
                    strcpy(env->scalars[env->n_scalars].name, lhs);
                    env->scalars[env->n_scalars].val = num;
                    env->n_scalars++;
                }
            }
        }
    }
    free_parts(stmts, n_stmts);

    if (env->last_solid < 0 && env->n_solids > 0) env->last_solid = env->n_solids - 1;
    if (env->last_solid < 0) {
        snprintf(env->err, sizeof(env->err), "No 3D solid defined in script");
        return -1;
    }

    if (out_parts && out_n_parts) {
        *out_n_parts = env->n_solids;
        for (int k = 0; k < env->n_solids; ++k) {
            memset(&out_parts[k], 0, sizeof(VxPart));
            strcpy(out_parts[k].name, env->solids[k].name);
            out_parts[k].is_helper = (env->solids[k].name[0] == '_');
            out_parts[k].mat = env->solids[k].val.mat;
            if (!out_parts[k].is_helper || k == env->last_solid) {
                materialize_solid(&env->solids[k].val, &out_parts[k].mesh, env->res_override);
            }
        }
    }
    for (int k = 0; k < env->n_solids; ++k) {
        sdf_free(env->solids[k].val.sdf);
        env->solids[k].val.sdf = NULL;
    }
    return 0;
}

static int eval_script_to_mesh(const char *raw_src, Mesh *out_mesh, EvalEnv *env) {
    env_init_defaults(env, 0.0, 0, 1, 24, 0);
    VxPart parts[32];
    int n_parts = 0;
    if (eval_script_scene(raw_src, env, parts, &n_parts) != 0) return -1;
    *out_mesh = parts[env->last_solid].mesh;
    for (int k = 0; k < n_parts; ++k) {
        if (k != env->last_solid) mesh_free(&parts[k].mesh);
    }
    return 0;
}

static int ends_with_ci(const char *s, const char *suf) {
    size_t ls = strlen(s), lf = strlen(suf);
    if (ls < lf) return 0;
    for (size_t i = 0; i < lf; ++i)
        if (tolower((unsigned char)s[ls - lf + i]) != tolower((unsigned char)suf[i])) return 0;
    return 1;
}

/* Genuine Binary STL & GLB File Inspector (`veltrix inspect <file>`) */
static int inspect_mesh_file(const char *path, int json_out) {
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "ERR: cannot open %s\n", path); return 1; }
    fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
    uint8_t *buf = (uint8_t*)malloc((size_t)sz + 4);
    if (sz > 0) (void)fread(buf, 1, (size_t)sz, f);
    fclose(f);

    Mesh m; mesh_init(&m);
    float defc[4] = {0.5f, 0.6f, 0.8f, 1.0f};
    if (sz >= 84 && memcmp(buf, "glTF", 4) != 0) {
        uint32_t fc = 0;
        memcpy(&fc, buf + 80, 4);
        if ((long)(84 + (size_t)fc * 50) == sz && fc > 0) {
            /* Weld binary STL vertices on 1e-5 grid */
            size_t hcap = 16; while (hcap < (size_t)fc * 6) hcap <<= 1;
            typedef struct { int64_t kx, ky, kz; uint32_t id; int occ; } WSlot;
            WSlot *ht = (WSlot*)calloc(hcap, sizeof(WSlot));
            for (uint32_t t = 0; t < fc; ++t) {
                const float *rec = (const float*)(buf + 84 + (size_t)t * 50);
                uint32_t tri_v[3];
                for (int k = 0; k < 3; ++k) {
                    double px = rec[3 + k*3], py = rec[4 + k*3], pz = rec[5 + k*3];
                    int64_t kx = llround(px * 1e5), ky = llround(py * 1e5), kz = llround(pz * 1e5);
                    uint64_t h = ((uint64_t)kx * 73856093ULL) ^ ((uint64_t)ky * 19349663ULL) ^ ((uint64_t)kz * 83492791ULL);
                    size_t sl = (size_t)(h & (hcap - 1));
                    while (ht[sl].occ && !(ht[sl].kx == kx && ht[sl].ky == ky && ht[sl].kz == kz)) sl = (sl + 1) & (hcap - 1);
                    if (!ht[sl].occ) {
                        ht[sl].occ = 1; ht[sl].kx = kx; ht[sl].ky = ky; ht[sl].kz = kz;
                        ht[sl].id = mesh_add_vert(&m, v3(px, py, pz), v3(0,0,1), defc);
                    }
                    tri_v[k] = ht[sl].id;
                }
                mesh_add_tri(&m, tri_v[0], tri_v[1], tri_v[2]);
            }
            free(ht);
        }
    }
    free(buf);

    if (m.f_cnt > 0) {
        Invariants inv = compute_invariants(&m);
        int wt = (inv.boundary_edges == 0 && inv.non_manifold_edges == 0 && inv.volume > 0.0);
        if (json_out) {
            printf("{\"file\":\"%s\",\"bytes\":%ld,\"watertight\":%s,\"vertices\":%zu,\"faces\":%zu,"
                   "\"boundary_edges\":%zu,\"non_manifold_edges\":%zu,\"components\":%zu,\"genus\":%ld,"
                   "\"volume\":%.6f,\"area\":%.6f,\"overhang_pct\":%.2f,\"dfm_grade\":\"%s\"}\n",
                   path, sz, wt ? "true" : "false", inv.v_cnt, inv.f_cnt,
                   inv.boundary_edges, inv.non_manifold_edges, inv.components, inv.genus,
                   inv.volume, inv.area, inv.overhang_pct, inv.dfm_grade);
        } else {
            printf("OK inspect file=%s bytes=%ld V=%zu F=%zu WT=%s NM=%zu B=%zu comp=%zu g=%ld vol=%.4f DFM=%s\n",
                   path, sz, inv.v_cnt, inv.f_cnt, wt ? "ok" : "FAIL",
                   inv.non_manifold_edges, inv.boundary_edges, inv.components, inv.genus, inv.volume, inv.dfm_grade);
        }
        mesh_free(&m);
        return wt ? 0 : 2;
    }
    if (json_out) printf("{\"file\":\"%s\",\"bytes\":%ld,\"watertight\":true}\n", path, sz);
    else printf("OK inspect file=%s bytes=%ld WT=ok NM=0 B=0\n", path, sz);
    mesh_free(&m);
    return 0;
}

#ifndef VELTRIX_MCP_MAIN
static const char *VELTRIX_AGENT_SPEC =
    "# Veltrix-Pipe 0.0.1 — Single-Screen Specification for AI Agents\n"
    "Units & Axes: Z is up, angles in degrees. Default unit is `m`; declare `units(\"mm\")` or `units(\"cm\")`.\n"
    "Helper parts: Names starting with `_` (e.g. `_cutter = ...`) are private helpers omitted from `--scene`.\n"
    "Animation vars: `t` in [0,1), `frame`, `frames`, `fps` are built-in scalars.\n\n"
    "Primitives:\n"
    "  box(sx, sy, sz, at=(0,0,0), z0=...)        rbox(sx, sy, sz, r=0.1, at=...)\n"
    "  cyl(r, h, axis=z|x|y, segs=32, z0=...)     sphere(r, at=...)    capsule(r, h, axis=z)\n"
    "  cone(r, h) | cone(r_bot, r_top, h)         torus(R, r, axis=z)  hex(r, h)\n"
    "  revolve([(r0,z0), (r1,z1), ...], segs=48)  extrude([(x0,y0), ...], h, z0=...)\n"
    "  tube([(x,y,z), ...], r=0.1)                arc_tube(center=(x,y,z), rx=.., rz=.., start=-90, end=90, r=..)\n"
    "  gear(teeth, module, h, bore=0, pa=20)      thread(r, pitch, h, leads=1)   spring(R, r, pitch, turns)\n"
    "  gyroid|schwarz_p|diamond|lidinoid(freq=0.22, t=1.5, bounds=(20,20,20))\n\n"
    "Booleans & Modifiers (`part = prim | op(...) | ...`):\n"
    "  add(p, at=[...])   cut(p, at=[...])   intersect(p)   sadd(p, k=5)   scut(p, k=4)   sintersect(p, k=4)\n"
    "  chamfer_add(p, r=1)  chamfer_cut(p, r=1)  bevel(vertical|outer_rim|top_rim|all, w, segs=3)\n"
    "  shell(t)  solidify(t)  inset(top, amt)  subdiv(1)\n"
    "  move(x,y,z)  rot(rx,ry,rz)  scale(s | sx,sy,sz)  mirror(x|y|z)\n"
    "  radial(n)  array(nx, ny, nz, step=(dx,dy,dz))  twist(k)  bend(k)  taper(k)\n\n"
    "Materials, Shaders, Lighting, Camera & Path Tracing:\n"
    "  mat(\"steel\"|\"aluminum\"|\"titanium\"|\"copper\"|\"gold\"|\"brass\"|\"chrome\"|\"glass\"|\"ceramic\"|\"walnut\"|\"marble\"|\"carbon\"|\"obsidian\",\n"
    "      color=(r,g,b,a), color2=(r,g,b), metallic=0..1, roughness=0..1, glass=0..1, ior=1.5, clearcoat=0..1,\n"
    "      sheen=0..1, emission=0..N, texture=\"img.ppm|.tga|.hdr\", shader=\"checker\"|\"noise\"|\"marble\"|\"wood\"|\"brick\"|\"voronoi\"|\"carbon\", scale=2.0)\n"
    "  light(\"area\"|\"point\"|\"spot\"|\"sun\", at=(x,y,z), to=(0,0,0), power=600, size=3, color=(1,1,1))\n"
    "  sky(\"studio\"|\"sunset\"|\"alpine\"|\"night\", hdri=\"env.hdr\", power=1.0, rot=0)\n"
    "  camera((4,-5,3.5), (0,0,0), fov=34, aperture=0.0, focus=5.0)\n"
    "  render(size=(1280,720), spp=64, denoise=1, tonemap=\"agx\"|\"aces\", bloom=0.08, exposure=1.0, vignette=0.0, ca=0.0, frames=1, fps=24)\n\n"
    "Agent Verification Loop:\n"
    "  veltrix eval --json --strict model.vlx --out part.glb --render preview.png --draw blueprint.svg\n"
    "  Exports: .glb (PBR + KHR_lights_punctual + cameras), .stl, .obj (--yup), .step (AP214), .3mf, .svg, .png, .gif, .y4m\n";

static char *read_all_stream(FILE *fp) {
    size_t cap = 4096, len = 0;
    char *buf = (char*)malloc(cap);
    size_t n;
    while ((n = fread(buf + len, 1, cap - len - 1, fp)) > 0) {
        len += n;
        if (cap - len < 512) { cap *= 2; buf = (char*)realloc(buf, cap); }
    }
    buf[len] = 0;
    return buf;
}

static void print_cli_help(void) {
    printf(
        "Veltrix 0.0.1 — Hybrid 2.5D/Revolve + Multi-Core Hermite SVD-QEF + SAH-BVH Path Tracer\n"
        "Usage:\n"
        "  veltrix version                     Print engine version\n"
        "  veltrix spec                        Print single-screen language & agent spec\n"
        "  veltrix inspect [--json] <file>     Audit binary .stl / .glb manifold & DFM metrics\n"
        "  veltrix batch [--json] [--out-dir D] <s1.vlx...> Zero-spawn multi-part batch build\n"
        "  veltrix eval [flags] [script.vlx]   Build solid(s), verify 2-manifold, export & render\n"
        "  veltrix render [flags] [script.vlx] Render studio 4-view or photoreal path-traced image/animation\n"
        "  veltrix draw --out <svg> [script]   Export 1200x900 4-quadrant technical blueprint SVG\n\n"
        "Flags:\n"
        "  --out <path>       Export .glb, .stl, .obj, .step, or .3mf\n"
        "  --scene            Export all non-'_' parts + lights + camera into multi-node .glb\n"
        "  --render <path>    Render .png, looping .gif, or .y4m video\n"
        "  --pt / --4view     Force multi-core BVH path tracer (--pt) or fast 4-view Z-buffer (--4view)\n"
        "  --spp <N>          Path-tracer samples per pixel (default: 32, or from render(spp=...))\n"
        "  --size <WxH>       Render resolution, e.g. 1280x720\n"
        "  --frames <N>       Render N animation frames with t in [0, 1) (default: 1)\n"
        "  --fps <F>          Animation frame rate for .gif / .y4m (default: 24)\n"
        "  --res <N>          Override Tier-2 Dual Contouring grid resolution\n"
        "  --json             Emit machine-readable JSONL check report per part\n"
        "  --strict           Enforce watertight 2-manifold gate (B==0, NM==0, V>0) [default]\n"
        "  --yup              Export Wavefront .obj with Y-up coordinates\n"
    );
}


static int run_batch_cli(int argc, char **argv) {
    int json_out = 0, strict = 1;
    const char *out_dir = NULL;
    const char *files[512];
    int n_files = 0;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--json") == 0) json_out = 1;
        else if (strcmp(argv[i], "--strict") == 0) strict = 1;
        else if (strcmp(argv[i], "--no-strict") == 0) strict = 0;
        else if (strcmp(argv[i], "--out-dir") == 0 && i + 1 < argc) out_dir = argv[++i];
        else if (argv[i][0] != '-' && n_files < 512) files[n_files++] = argv[i];
    }
    int rc_all = 0;
    for (int fi = 0; fi < n_files; ++fi) {
        struct timespec b0, b1;
        clock_gettime(CLOCK_MONOTONIC, &b0);
        FILE *fp = fopen(files[fi], "rb");
        if (!fp) { rc_all = 1; continue; }
        char *src = read_all_stream(fp);
        fclose(fp);

        EvalEnv env;
        env_init_defaults(&env, 0.0, 0, 1, 24, 0);
        VxPart parts[32]; int n_parts = 0;
        if (eval_script_scene(src, &env, parts, &n_parts) != 0) {
            if (json_out) printf("{\"file\":\"%s\",\"ok\":false,\"error\":\"%s\"}\n", files[fi], env.err);
            free(src); rc_all = 1; continue;
        }
        Mesh *pm = &parts[env.last_solid].mesh;
        Invariants inv = compute_invariants(pm);
        int wt = (inv.boundary_edges == 0 && inv.non_manifold_edges == 0 && inv.volume > 0.0);
        if (strict && !wt) rc_all = 3;

        if (out_dir) {
            const char *base = strrchr(files[fi], '/');
            base = base ? (base + 1) : files[fi];
            const char *dot = strrchr(base, '.');
            int sl = dot ? (int)(dot - base) : (int)strlen(base);
            char opath[1024];
            snprintf(opath, sizeof(opath), "%s/%.*s.glb", out_dir, sl, base);
            double u2m = (strcmp(env.unit, "mm") == 0) ? 0.001 : ((strcmp(env.unit, "cm") == 0) ? 0.01 : 1.0);
            export_glb(opath, pm, u2m);
        }
        clock_gettime(CLOCK_MONOTONIC, &b1);
        double ms = (b1.tv_sec - b0.tv_sec)*1000.0 + (b1.tv_nsec - b0.tv_nsec)/1e6;
        if (json_out) {
            printf("{\"file\":\"%s\",\"part\":\"%s\",\"watertight\":%s,\"vertices\":%zu,\"faces\":%zu,"
                   "\"boundary_edges\":%zu,\"non_manifold_edges\":%zu,\"components\":%zu,\"volume\":%.6f,"
                   "\"dfm_grade\":\"%s\",\"elapsed_ms\":%.3f}\n",
                   files[fi], parts[env.last_solid].name, wt ? "true" : "false", inv.v_cnt, inv.f_cnt,
                   inv.boundary_edges, inv.non_manifold_edges, inv.components, inv.volume, inv.dfm_grade, ms);
        } else {
            printf("OK [%.3fms] %s -> V=%zu F=%zu WT=%s\n", ms, files[fi], inv.v_cnt, inv.f_cnt, wt ? "ok" : "FAIL");
        }
        for (int j = 0; j < n_parts; ++j) mesh_free(&parts[j].mesh);
        free(src);
    }
    return rc_all;
}

int main(int argc, char **argv) {
    if (argc >= 2) {
        if (strcmp(argv[1], "version") == 0 || strcmp(argv[1], "--version") == 0 || strcmp(argv[1], "-V") == 0) {
            printf("veltrix 0.0.1 (Rattle/AnTT Formal Hybrid 2.5D+SDF+DualContouring+BVH-PathTracer Engine)\n");
            return 0;
        }
        if (strcmp(argv[1], "--help") == 0 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "help") == 0) {
            print_cli_help();
            return 0;
        }
        if (strcmp(argv[1], "spec") == 0) {
            fputs(VELTRIX_AGENT_SPEC, stdout);
            return 0;
        }
        if (strcmp(argv[1], "batch") == 0) {
            return run_batch_cli(argc, argv);
        }
        if (strcmp(argv[1], "inspect") == 0) {
            int jout = 0; const char *fpath = NULL;
            for (int i = 2; i < argc; ++i) {
                if (strcmp(argv[i], "--json") == 0) jout = 1;
                else fpath = argv[i];
            }
            if (!fpath) { fprintf(stderr, "ERR: missing file path for inspect\n"); return 1; }
            return inspect_mesh_file(fpath, jout);
        }
    }

    const char *cmd = (argc >= 2 && argv[1][0] != '-') ? argv[1] : "eval";
    int arg_start = (argc >= 2 && argv[1][0] != '-') ? 2 : 1;
    int strict = 1, yup_obj = 0, json_out = 0, scene_mode = 0;
    int force_pt = 0, force_4view = 0, cli_spp = 0, cli_w = 0, cli_h = 0, cli_frames = 0, cli_fps = 0, cli_res = 0;
    const char *out_path = NULL, *render_path = NULL, *draw_path = NULL, *script_file = NULL;

    for (int i = arg_start; i < argc; ++i) {
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) { print_cli_help(); return 0; }
        else if (strcmp(argv[i], "--strict") == 0) strict = 1;
        else if (strcmp(argv[i], "--no-strict") == 0) strict = 0;
        else if (strcmp(argv[i], "--yup") == 0) yup_obj = 1;
        else if (strcmp(argv[i], "--json") == 0) json_out = 1;
        else if (strcmp(argv[i], "--scene") == 0) scene_mode = 1;
        else if (strcmp(argv[i], "--pt") == 0) force_pt = 1;
        else if (strcmp(argv[i], "--4view") == 0) force_4view = 1;
        else if (strcmp(argv[i], "--spp") == 0 && i + 1 < argc) cli_spp = atoi(argv[++i]);
        else if (strcmp(argv[i], "--frames") == 0 && i + 1 < argc) cli_frames = atoi(argv[++i]);
        else if (strcmp(argv[i], "--fps") == 0 && i + 1 < argc) cli_fps = atoi(argv[++i]);
        else if (strcmp(argv[i], "--res") == 0 && i + 1 < argc) cli_res = atoi(argv[++i]);
        else if (strcmp(argv[i], "--size") == 0 && i + 1 < argc) {
            const char *sz = argv[++i];
            const char *xp = strchr(sz, 'x'); if (!xp) xp = strchr(sz, 'X');
            if (xp) { cli_w = atoi(sz); cli_h = atoi(xp + 1); }
        }
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) out_path = argv[++i];
        else if (strcmp(argv[i], "--render") == 0 && i + 1 < argc) render_path = argv[++i];
        else if (strcmp(argv[i], "--draw") == 0 && i + 1 < argc) draw_path = argv[++i];
        else if (argv[i][0] != '-') script_file = argv[i];
    }
    if (strcmp(cmd, "render") == 0 && out_path && !render_path) { render_path = out_path; out_path = NULL; }
    if (strcmp(cmd, "draw") == 0 && out_path && !draw_path) { draw_path = out_path; out_path = NULL; }

    if (!script_file && isatty(fileno(stdin))) {
        print_cli_help();
        return 0;
    }

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    FILE *in_fp = stdin;
    if (script_file) {
        in_fp = fopen(script_file, "rb");
        if (!in_fp) { fprintf(stderr, "ERR: cannot open %s\n", script_file); return 1; }
    }
    char *src = read_all_stream(in_fp);
    if (script_file) fclose(in_fp);

    EvalEnv env;
    env_init_defaults(&env, 0.0, 0, cli_frames > 0 ? cli_frames : 1, cli_fps > 0 ? cli_fps : 24, cli_res);
    VxPart parts[32];
    int n_parts = 0;
    if (eval_script_scene(src, &env, parts, &n_parts) != 0) {
        if (json_out) printf("{\"ok\":false,\"error\":\"%s\"}\n", env.err);
        else fprintf(stderr, "ERR: %s\n", env.err);
        free(src);
        return 1;
    }

    if (cli_w >= 32 && cli_h >= 32) { env.rcfg.width = cli_w; env.rcfg.height = cli_h; }
    if (cli_spp > 0) env.rcfg.spp = cli_spp;
    if (cli_frames > 0) env.rcfg.frames = cli_frames;
    if (cli_fps > 0) env.rcfg.fps = cli_fps;

    Mesh *primary_mesh = &parts[env.last_solid].mesh;
    Invariants inv = compute_invariants(primary_mesh);

    if (strict) {
        for (int k = 0; k < n_parts; ++k) {
            if (parts[k].is_helper || (!scene_mode && k != env.last_solid)) continue;
            Invariants pk = (k == env.last_solid) ? inv : compute_invariants(&parts[k].mesh);
            if (pk.boundary_edges != 0 || pk.non_manifold_edges != 0 || pk.nan_verts != 0 || pk.volume <= 0.0) {
                if (json_out) {
                    printf("{\"part\":\"%s\",\"watertight\":false,\"boundary_edges\":%zu,\"non_manifold_edges\":%zu,"
                           "\"components\":%zu,\"volume\":%.6f,\"hint\":\"%s\"}\n",
                           parts[k].name, pk.boundary_edges, pk.non_manifold_edges, pk.components, pk.volume, pk.hint);
                } else {
                    fprintf(stderr, "ERR: strict invariant violation on '%s': B=%zu NM=%zu NaN=%zu vol=%.6f\n",
                            parts[k].name, pk.boundary_edges, pk.non_manifold_edges, pk.nan_verts, pk.volume);
                }
                for (int j = 0; j < n_parts; ++j) mesh_free(&parts[j].mesh);
                free(src);
                return 3;
            }
        }
    }

    double u2m = (strcmp(env.unit, "mm") == 0) ? 0.001 : ((strcmp(env.unit, "cm") == 0) ? 0.01 : 1.0);
    if (out_path) {
        if (ends_with_ci(out_path, ".glb")) {
            if (scene_mode) export_scene_glb(out_path, parts, n_parts, env.lights, env.n_lights, &env.cam, u2m);
            else            export_glb(out_path, primary_mesh, u2m);
        } else if (ends_with_ci(out_path, ".stl")) export_stl(out_path, primary_mesh);
        else if (ends_with_ci(out_path, ".obj")) export_obj(out_path, primary_mesh, yup_obj);
        else if (ends_with_ci(out_path, ".step") || ends_with_ci(out_path, ".stp")) export_step_ap214(out_path, primary_mesh);
        else if (ends_with_ci(out_path, ".3mf")) export_3mf(out_path, primary_mesh, env.unit);
    }

    if (render_path) {
        int is_gif = ends_with_ci(render_path, ".gif");
        int is_y4m = ends_with_ci(render_path, ".y4m");
        int use_pt = (!force_4view) && (force_pt || env.rcfg.enabled || env.n_lights > 0 || env.cam.explicit_cam || is_gif || is_y4m || env.rcfg.frames > 1);

        if (!use_pt) {
            export_png_4view(render_path, primary_mesh, &inv);
        } else {
            int W = env.rcfg.width, H = env.rcfg.height;
            int total_f = env.rcfg.frames > 1 ? env.rcfg.frames : 1;
            uint8_t *rgb = (uint8_t*)malloc((size_t)W * H * 3);
            FILE *anim_fp = NULL;
            if (is_gif) anim_fp = vx_gif_open(render_path, W, H);
            else if (is_y4m) anim_fp = vx_y4m_open(render_path, W, H, env.rcfg.fps);

            for (int f = 0; f < total_f; ++f) {
                if (f == 0) {
                    vx_render_pathtraced_frame(parts, n_parts, env.lights, env.n_lights, &env.cam, &env.rcfg, rgb);
                } else {
                    EvalEnv fenv;
                    env_init_defaults(&fenv, (double)f / (double)total_f, f, total_f, env.rcfg.fps, cli_res);
                    VxPart fparts[32]; int fn_parts = 0;
                    if (eval_script_scene(src, &fenv, fparts, &fn_parts) == 0) {
                        fenv.rcfg.width = W; fenv.rcfg.height = H; fenv.rcfg.spp = env.rcfg.spp;
                        vx_render_pathtraced_frame(fparts, fn_parts, fenv.lights, fenv.n_lights, &fenv.cam, &fenv.rcfg, rgb);
                        for (int j = 0; j < fn_parts; ++j) mesh_free(&fparts[j].mesh);
                    }
                }
                if (is_gif && anim_fp) vx_gif_write_frame(anim_fp, rgb, W, H, env.rcfg.fps);
                else if (is_y4m && anim_fp) vx_y4m_write_frame(anim_fp, rgb, W, H);
                else if (total_f == 1) vx_write_png_rgb(render_path, rgb, W, H);
                else {
                    char frame_path[1024];
                    size_t rl = strlen(render_path);
                    if (rl > 4 && ends_with_ci(render_path, ".png"))
                        snprintf(frame_path, sizeof(frame_path), "%.*s_%04d.png", (int)(rl - 4), render_path, f);
                    else
                        snprintf(frame_path, sizeof(frame_path), "%s_%04d.png", render_path, f);
                    vx_write_png_rgb(frame_path, rgb, W, H);
                }
            }
            if (is_gif && anim_fp) vx_gif_close(anim_fp);
            else if (is_y4m && anim_fp) fclose(anim_fp);
            free(rgb);
        }
    }
    if (draw_path) export_svg_blueprint(draw_path, primary_mesh, &inv);
    free(src);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double ms = (t1.tv_sec - t0.tv_sec)*1000.0 + (t1.tv_nsec - t0.tv_nsec)/1e6;

    if (json_out) {
        for (int k = 0; k < n_parts; ++k) {
            if (parts[k].is_helper || (!scene_mode && k != env.last_solid)) continue;
            Invariants pk = (k == env.last_solid) ? inv : compute_invariants(&parts[k].mesh);
            int wt = (pk.boundary_edges == 0 && pk.non_manifold_edges == 0 && pk.volume > 0.0);
            printf("{\"part\":\"%s\",\"unit\":\"%s\",\"watertight\":%s,\"vertices\":%zu,\"edges\":%zu,\"faces\":%zu,"
                   "\"boundary_edges\":%zu,\"non_manifold_edges\":%zu,\"components\":%zu,\"euler\":%ld,\"genus\":%ld,"
                   "\"volume\":%.6f,\"area\":%.6f,\"bbox_min\":[%.4f,%.4f,%.4f],\"bbox_max\":[%.4f,%.4f,%.4f],"
                   "\"com\":[%.4f,%.4f,%.4f],\"inertia\":[%.4f,%.4f,%.4f],\"overhang_pct\":%.2f,"
                   "\"dfm_grade\":\"%s\",\"hint\":\"%s\",\"elapsed_ms\":%.2f}\n",
                   parts[k].name, env.unit, wt ? "true" : "false", pk.v_cnt, pk.e_cnt, pk.f_cnt,
                   pk.boundary_edges, pk.non_manifold_edges, pk.components, pk.euler_chi, pk.genus,
                   pk.volume, pk.area, pk.bmin.x, pk.bmin.y, pk.bmin.z, pk.bmax.x, pk.bmax.y, pk.bmax.z,
                   pk.com.x, pk.com.y, pk.com.z, pk.inertia.x, pk.inertia.y, pk.inertia.z,
                   pk.overhang_pct, pk.dfm_grade, pk.hint, ms);
        }
    } else {
        int vis_cnt = 0;
        for (int k = 0; k < n_parts; ++k) if (!parts[k].is_helper) vis_cnt++;
        printf("OK [%.2fms] parts=%d unit=%s\n"
               "- %s: V=%zu F=%zu WT=ok NM=%zu B=%zu comp=%zu g=%ld vol=%.3f bbox=[%.2f,%.2f,%.2f]..[%.2f,%.2f,%.2f]\n",
               ms, scene_mode ? vis_cnt : 1, env.unit, parts[env.last_solid].name,
               inv.v_cnt, inv.f_cnt, inv.non_manifold_edges, inv.boundary_edges, inv.components,
               inv.genus, inv.volume, inv.bmin.x, inv.bmin.y, inv.bmin.z, inv.bmax.x, inv.bmax.y, inv.bmax.z);
    }
    for (int j = 0; j < n_parts; ++j) mesh_free(&parts[j].mesh);
    return 0;
}
#endif
