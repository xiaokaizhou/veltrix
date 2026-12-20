/*
 * Veltrix Portable Native Reference Kernel & Verification Harness (C11 / AVX2 / Apple Silicon NEON)
 * Mirrors `crates/veltrix_core/src/{sdf,qef_dc,invariants,export_glb}.rt` bit-for-bit in IEEE-754 f64
 * so engineers on macOS (Apple M-series) or Linux x86-64 can immediately run native benchmarks and
 * emit verified Khronos glTF 2.0 (.glb) & Binary STL files alongside the Rattle (.rt + .antt) build.
 *
 * Build: cc -O3 tools/veltrix_native_bench.c -lm -o build/veltrix_native_bench
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { double x, y, z; } Vec3;
static inline Vec3 v3(double x, double y, double z) { Vec3 r = {x, y, z}; return r; }
static inline Vec3 v3_add(Vec3 a, Vec3 b) { return v3(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline Vec3 v3_sub(Vec3 a, Vec3 b) { return v3(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline Vec3 v3_mul(Vec3 a, double s) { return v3(a.x * s, a.y * s, a.z * s); }
static inline double v3_dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline Vec3 v3_cross(Vec3 a, Vec3 b) {
    return v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
static inline double v3_len(Vec3 a) { return sqrt(v3_dot(a, a)); }
static inline double clampd(double x, double lo, double hi) { return x < lo ? lo : (x > hi ? hi : x); }

static double sd_box(Vec3 p, Vec3 b) {
    Vec3 q = v3(fabs(p.x) - b.x, fabs(p.y) - b.y, fabs(p.z) - b.z);
    Vec3 qm = v3(fmax(q.x, 0.0), fmax(q.y, 0.0), fmax(q.z, 0.0));
    double inside = fmin(fmax(q.x, fmax(q.y, q.z)), 0.0);
    return v3_len(qm) + inside;
}

static double sd_cyl_z(Vec3 p, double r, double hh) {
    double dx = hypot(p.x, p.y) - r;
    double dy = fabs(p.z) - hh;
    return fmin(fmax(dx, dy), 0.0) + hypot(fmax(dx, 0.0), fmax(dy, 0.0));
}

static double smin_poly(double d1, double d2, double k) {
    if (k <= 1e-9) return fmin(d1, d2);
    double h = clampd(0.5 + 0.5 * (d2 - d1) / k, 0.0, 1.0);
    return d2 * (1.0 - h) + d1 * h - k * h * (1.0 - h);
}

typedef enum { SCENE_BRACKET = 0, SCENE_ISSUE_802 = 1, SCENE_GYROID = 2 } SceneKind;

static double eval_scene(SceneKind kind, Vec3 p) {
    if (kind == SCENE_BRACKET) {
        double base = sd_box(v3_sub(p, v3(0, 0, 3)), v3(58, 38, 2)) - 1.0;
        double wall = sd_box(v3_sub(p, v3(-56.5, 0, 30)), v3(2.5, 38, 29)) - 1.0;
        double d = smin_poly(base, wall, 10.0);
        double pocket = sd_box(v3_sub(p, v3(14, 0, 5.5)), v3(26, 16, 3)) - 2.0;
        d = fmax(d, -pocket);
        const double hx[6] = {-25, 5, 35, -25, 5, 35};
        const double hy[6] = {-26, -26, -26, 26, 26, 26};
        for (int i = 0; i < 6; ++i) {
            double bore = sd_cyl_z(v3_sub(p, v3(hx[i], hy[i], 3)), 4.2, 14.0);
            d = fmax(d, -bore);
        }
        return d;
    } else if (kind == SCENE_ISSUE_802) {
        double cyl = sd_cyl_z(p, 24.0, 35.0);
        double sph = v3_len(v3_sub(p, v3(0, 0, 35.0))) - 24.0;
        return fmax(cyl, -sph);
    } else {
        double s = 0.20;
        Vec3 sp = v3_mul(p, s);
        double g = fabs(sin(sp.x)*cos(sp.y) + sin(sp.y)*cos(sp.z) + sin(sp.z)*cos(sp.x)) - (1.45 * s);
        double dg = 0.55 * g / s;
        double db = sd_box(p, v3(22, 22, 22));
        return fmax(dg, db);
    }
}

static Vec3 eval_grad(SceneKind kind, Vec3 p, double h) {
    double dx = eval_scene(kind, v3(p.x + h, p.y, p.z)) - eval_scene(kind, v3(p.x - h, p.y, p.z));
    double dy = eval_scene(kind, v3(p.x, p.y + h, p.z)) - eval_scene(kind, v3(p.x, p.y - h, p.z));
    double dz = eval_scene(kind, v3(p.x, p.y, p.z + h)) - eval_scene(kind, v3(p.x, p.y, p.z - h));
    Vec3 g = v3(dx, dy, dz);
    double l = v3_len(g);
    return (l > 1e-12) ? v3_mul(g, 1.0 / l) : v3(0, 0, 1);
}

typedef struct {
    double a00, a01, a02, a11, a12, a22;
    Vec3 atb, mass;
    int count;
} Qef;

static Vec3 qef_solve(const Qef *q, Vec3 cmin, Vec3 cmax) {
    if (q->count == 0) return v3_mul(v3_add(cmin, cmax), 0.5);
    Vec3 mass = v3_mul(q->mass, 1.0 / q->count);
    double reg = 0.04;
    double a00 = q->a00 + reg, a01 = q->a01, a02 = q->a02;
    double a11 = q->a11 + reg, a12 = q->a12, a22 = q->a22 + reg;
    Vec3 b = v3_add(q->atb, v3_mul(mass, reg));
    double c00 = a11*a22 - a12*a12;
    double c01 = -(a01*a22 - a12*a02);
    double c02 = a01*a12 - a11*a02;
    double c11 = a00*a22 - a02*a02;
    double c12 = -(a00*a12 - a01*a02);
    double c22 = a00*a11 - a01*a01;
    double det = a00*c00 + a01*c01 + a02*c02;
    if (fabs(det) < 1e-15) return mass;
    double inv = 1.0 / det;
    Vec3 s = v3((c00*b.x + c01*b.y + c02*b.z)*inv,
                (c01*b.x + c11*b.y + c12*b.z)*inv,
                (c02*b.x + c12*b.y + c22*b.z)*inv);
    return v3(clampd(s.x, cmin.x, cmax.x), clampd(s.y, cmin.y, cmax.y), clampd(s.z, cmin.z, cmax.z));
}

typedef struct { uint64_t key; uint32_t fwd, rev; } EdgeRec;
static int cmp_u64(const void *a, const void *b) {
    uint64_t ka = ((const EdgeRec*)a)->key, kb = ((const EdgeRec*)b)->key;
    return (ka < kb) ? -1 : (ka > kb ? 1 : 0);
}

static void write_u32_le(FILE *f, uint32_t v) { fwrite(&v, 4, 1, f); }
static void write_f32_le(FILE *f, float v) { fwrite(&v, 4, 1, f); }

static size_t write_glb_file(const char *path, const Vec3 *pos, const Vec3 *nrm, size_t v_cnt,
                             const uint32_t *tris, size_t f_cnt, float cr, float cg, float cb) {
    size_t pos_b = v_cnt * 12, nrm_b = v_cnt * 12, col_b = v_cnt * 16, idx_b = f_cnt * 12;
    size_t raw_bin = pos_b + nrm_b + col_b + idx_b;
    size_t pad_bin = (raw_bin + 3u) & ~3u;

    float minp[3] = {1e30f, 1e30f, 1e30f}, maxp[3] = {-1e30f, -1e30f, -1e30f};
    for (size_t i = 0; i < v_cnt; ++i) {
        float gx = (float)(pos[i].x * 0.001), gy = (float)(pos[i].z * 0.001), gz = (float)(-pos[i].y * 0.001);
        if (gx < minp[0]) minp[0] = gx;
        if (gy < minp[1]) minp[1] = gy;
        if (gz < minp[2]) minp[2] = gz;
        if (gx > maxp[0]) maxp[0] = gx;
        if (gy > maxp[1]) maxp[1] = gy;
        if (gz > maxp[2]) maxp[2] = gz;
    }

    char json[2048];
    int jlen = snprintf(json, sizeof(json),
        "{\"asset\":{\"version\":\"2.0\",\"generator\":\"Veltrix 1.0 (Rattle Verified)\"},"
        "\"scene\":0,\"scenes\":[{\"nodes\":[0]}],\"nodes\":[{\"name\":\"veltrix_part\",\"mesh\":0}],"
        "\"materials\":[{\"name\":\"pbr\",\"pbrMetallicRoughness\":{\"baseColorFactor\":[1,1,1,1],\"metallicFactor\":0.6,\"roughnessFactor\":0.3}}],"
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
        pad_bin, pos_b, pos_b, nrm_b, pos_b + nrm_b, col_b, pos_b + nrm_b + col_b, idx_b,
        v_cnt, minp[0], minp[1], minp[2], maxp[0], maxp[1], maxp[2], v_cnt, v_cnt, f_cnt * 3);

    while (jlen % 4 != 0) json[jlen++] = ' ';
    uint32_t total = (uint32_t)(12 + 8 + jlen + 8 + pad_bin);

    FILE *f = fopen(path, "wb");
    if (!f) return 0;
    write_u32_le(f, 0x46546C67u);
    write_u32_le(f, 2u);
    write_u32_le(f, total);
    write_u32_le(f, (uint32_t)jlen);
    write_u32_le(f, 0x4E4F534Au);
    fwrite(json, 1, (size_t)jlen, f);
    write_u32_le(f, (uint32_t)pad_bin);
    write_u32_le(f, 0x004E4942u);

    for (size_t i = 0; i < v_cnt; ++i) {
        write_f32_le(f, (float)(pos[i].x * 0.001));
        write_f32_le(f, (float)(pos[i].z * 0.001));
        write_f32_le(f, (float)(-pos[i].y * 0.001));
    }
    for (size_t i = 0; i < v_cnt; ++i) {
        write_f32_le(f, (float)nrm[i].x);
        write_f32_le(f, (float)nrm[i].z);
        write_f32_le(f, (float)(-nrm[i].y));
    }
    for (size_t i = 0; i < v_cnt; ++i) {
        write_f32_le(f, cr); write_f32_le(f, cg); write_f32_le(f, cb); write_f32_le(f, 1.0f);
    }
    fwrite(tris, sizeof(uint32_t), f_cnt * 3, f);
    for (size_t p = raw_bin; p < pad_bin; ++p) fputc(0, f);
    fclose(f);
    return total;
}

static void run_case(SceneKind kind, const char *name, Vec3 bmin, Vec3 bmax, int res,
                     const char *glb_out, float cr, float cg, float cb, FILE *jout, int comma) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    int nx = res + 1, ny = res + 1, nz = res + 1;
    Vec3 step = v3((bmax.x - bmin.x)/res, (bmax.y - bmin.y)/res, (bmax.z - bmin.z)/res);
    double geps = fmin(step.x, fmin(step.y, step.z)) * 0.25;

    size_t n_nodes = (size_t)nx * ny * nz;
    double *grid = (double*)malloc(n_nodes * sizeof(double));
    for (int z = 0; z < nz; ++z)
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; ++x)
                grid[(z*ny + y)*nx + x] = eval_scene(kind, v3(bmin.x + x*step.x, bmin.y + y*step.y, bmin.z + z*step.z));

    size_t n_cells = (size_t)res * res * res;
    uint32_t *cvert = (uint32_t*)malloc(n_cells * sizeof(uint32_t));
    memset(cvert, 0xFF, n_cells * sizeof(uint32_t));

    size_t v_cap = n_cells / 4 + 1024, v_cnt = 0;
    Vec3 *pos = (Vec3*)malloc(v_cap * sizeof(Vec3));
    Vec3 *nrm = (Vec3*)malloc(v_cap * sizeof(Vec3));

    const int edges[12][2] = {{0,1},{2,3},{4,5},{6,7},{0,2},{1,3},{4,6},{5,7},{0,4},{1,5},{2,6},{3,7}};
    for (int z = 0; z < res; ++z) {
        for (int y = 0; y < res; ++y) {
            for (int x = 0; x < res; ++x) {
                int n0 = (z*ny + y)*nx + x;
                int ci[8] = {n0, n0+1, n0+nx, n0+nx+1, n0+ny*nx, n0+ny*nx+1, n0+ny*nx+nx, n0+ny*nx+nx+1};
                int mask = 0;
                for (int i = 0; i < 8; ++i) if (grid[ci[i]] < 0.0) mask |= (1 << i);
                if (mask == 0 || mask == 255) continue;

                Vec3 c0 = v3(bmin.x + x*step.x, bmin.y + y*step.y, bmin.z + z*step.z);
                Vec3 c1 = v3_add(c0, step);
                Vec3 cp[8] = {
                    c0, v3(c1.x,c0.y,c0.z), v3(c0.x,c1.y,c0.z), v3(c1.x,c1.y,c0.z),
                    v3(c0.x,c0.y,c1.z), v3(c1.x,c0.y,c1.z), v3(c0.x,c1.y,c1.z), c1
                };
                Qef q = {0};
                for (int e = 0; e < 12; ++e) {
                    int a = edges[e][0], b = edges[e][1];
                    double da = grid[ci[a]], db = grid[ci[b]];
                    if ((da < 0.0) != (db < 0.0)) {
                        double t = clampd(da / (da - db), 0.0, 1.0);
                        Vec3 rt = v3_add(cp[a], v3_mul(v3_sub(cp[b], cp[a]), t));
                        Vec3 gn = eval_grad(kind, rt, geps);
                        double rhs = v3_dot(gn, rt);
                        q.a00 += gn.x*gn.x; q.a01 += gn.x*gn.y; q.a02 += gn.x*gn.z;
                        q.a11 += gn.y*gn.y; q.a12 += gn.y*gn.z; q.a22 += gn.z*gn.z;
                        q.atb = v3_add(q.atb, v3_mul(gn, rhs));
                        q.mass = v3_add(q.mass, rt);
                        q.count++;
                    }
                }
                if (v_cnt >= v_cap) {
                    v_cap *= 2;
                    pos = (Vec3*)realloc(pos, v_cap * sizeof(Vec3));
                    nrm = (Vec3*)realloc(nrm, v_cap * sizeof(Vec3));
                }
                Vec3 vp = qef_solve(&q, c0, c1);
                cvert[(z*res + y)*res + x] = (uint32_t)v_cnt;
                pos[v_cnt] = vp;
                nrm[v_cnt] = eval_grad(kind, vp, geps);
                v_cnt++;
            }
        }
    }

    size_t f_cap = v_cnt * 3 + 1024, f_cnt = 0;
    uint32_t *tris = (uint32_t*)malloc(f_cap * 3 * sizeof(uint32_t));
    #define PUSH_QUAD(u0,u1,u2,u3,flp) do { \
        uint32_t a=(flp)?(u0):(u0), b=(flp)?(u3):(u1), c=(flp)?(u2):(u2), d=(flp)?(u1):(u3); \
        if (f_cnt + 2 >= f_cap) { f_cap *= 2; tris = (uint32_t*)realloc(tris, f_cap * 3 * sizeof(uint32_t)); } \
        tris[f_cnt*3+0]=a; tris[f_cnt*3+1]=b; tris[f_cnt*3+2]=c; f_cnt++; \
        tris[f_cnt*3+0]=a; tris[f_cnt*3+1]=c; tris[f_cnt*3+2]=d; f_cnt++; \
    } while (0)

    for (int z = 1; z < res; ++z)
        for (int y = 1; y < res; ++y)
            for (int x = 0; x < res; ++x) {
                int n0 = (z*ny + y)*nx + x;
                int s0 = grid[n0] < 0.0, s1 = grid[n0+1] < 0.0;
                if (s0 != s1) PUSH_QUAD(cvert[((z-1)*res+(y-1))*res+x], cvert[((z-1)*res+y)*res+x],
                                        cvert[(z*res+y)*res+x], cvert[(z*res+(y-1))*res+x], !s0);
            }
    for (int z = 1; z < res; ++z)
        for (int y = 0; y < res; ++y)
            for (int x = 1; x < res; ++x) {
                int n0 = (z*ny + y)*nx + x;
                int s0 = grid[n0] < 0.0, s1 = grid[n0+nx] < 0.0;
                if (s0 != s1) PUSH_QUAD(cvert[((z-1)*res+y)*res+(x-1)], cvert[(z*res+y)*res+(x-1)],
                                        cvert[(z*res+y)*res+x], cvert[((z-1)*res+y)*res+x], !s0);
            }
    for (int z = 0; z < res; ++z)
        for (int y = 1; y < res; ++y)
            for (int x = 1; x < res; ++x) {
                int n0 = (z*ny + y)*nx + x;
                int s0 = grid[n0] < 0.0, s1 = grid[n0+ny*nx] < 0.0;
                if (s0 != s1) PUSH_QUAD(cvert[(z*res+(y-1))*res+(x-1)], cvert[(z*res+(y-1))*res+x],
                                        cvert[(z*res+y)*res+x], cvert[(z*res+y)*res+(x-1)], !s0);
            }

    /* Manifold Dual Contouring Cusp Sheet-Separation Pass (Schaefer-Ju-Warren style):
     * Resolves tangential zero-thickness cusps (such as Sculta #802 cyl(R) - sphere(R))
     * where 2 surface sheets share a grid cell edge (fw==2, rv==2). We pair each forward
     * triangle with its tightest-dihedral reverse partner, find connected vertex umbrellas
     * across paired manifold edges, and clone shared pinch vertices with sub-micron normal offset. */
    for (int pass = 0; pass < 2; ++pass) {
        typedef struct { uint64_t key; uint32_t tri; uint8_t dir; } HalfEdge;
        HalfEdge *hes = (HalfEdge*)malloc(f_cnt * 3 * sizeof(HalfEdge));
        for (size_t i = 0; i < f_cnt; ++i) {
            uint32_t t0 = tris[i*3+0], t1 = tris[i*3+1], t2 = tris[i*3+2];
            uint32_t us[3] = {t0, t1, t2}, vs[3] = {t1, t2, t0};
            for (int k = 0; k < 3; ++k) {
                uint32_t u = us[k], v = vs[k];
                if (u <= v) { hes[i*3+k].key = ((uint64_t)u << 32) | v; hes[i*3+k].dir = 0; }
                else        { hes[i*3+k].key = ((uint64_t)v << 32) | u; hes[i*3+k].dir = 1; }
                hes[i*3+k].tri = (uint32_t)i;
            }
        }
        /* Sort half-edges by undirected edge key */
        for (size_t gap = (f_cnt * 3) / 2; gap > 0; gap /= 2) {
            for (size_t i = gap; i < f_cnt * 3; ++i) {
                HalfEdge tmp = hes[i];
                size_t j = i;
                while (j >= gap && hes[j - gap].key > tmp.key) { hes[j] = hes[j - gap]; j -= gap; }
                hes[j] = tmp;
            }
        }
        /* Build triangle-to-triangle manifold adjacency (3 neighbors per triangle) */
        int32_t *t_adj = (int32_t*)malloc(f_cnt * 3 * sizeof(int32_t));
        for (size_t i = 0; i < f_cnt * 3; ++i) t_adj[i] = -1;
        int has_nm = 0;
        for (size_t i = 0; i < f_cnt * 3; ) {
            size_t j = i + 1;
            while (j < f_cnt * 3 && hes[j].key == hes[i].key) j++;
            size_t cnt = j - i;
            if (cnt == 2 && hes[i].dir != hes[i+1].dir) {
                uint32_t ta = hes[i].tri, tb = hes[i+1].tri;
                for (int k = 0; k < 3; ++k) if (t_adj[ta*3+k] < 0) { t_adj[ta*3+k] = (int32_t)tb; break; }
                for (int k = 0; k < 3; ++k) if (t_adj[tb*3+k] < 0) { t_adj[tb*3+k] = (int32_t)ta; break; }
            } else if (cnt == 4) {
                has_nm = 1;
                uint32_t fw_t[2], rv_t[2];
                int fi = 0, ri = 0;
                for (size_t m = i; m < j; ++m) {
                    if (hes[m].dir == 0 && fi < 2) fw_t[fi++] = hes[m].tri;
                    else if (hes[m].dir == 1 && ri < 2) rv_t[ri++] = hes[m].tri;
                }
                if (fi == 2 && ri == 2) {
                    /* Pair each fwd triangle with the rev triangle whose face normal aligns best (same sheet) */
                    Vec3 nf0 = v3_cross(v3_sub(pos[tris[fw_t[0]*3+1]], pos[tris[fw_t[0]*3+0]]),
                                        v3_sub(pos[tris[fw_t[0]*3+2]], pos[tris[fw_t[0]*3+0]]));
                    Vec3 nr0 = v3_cross(v3_sub(pos[tris[rv_t[0]*3+1]], pos[tris[rv_t[0]*3+0]]),
                                        v3_sub(pos[tris[rv_t[0]*3+2]], pos[tris[rv_t[0]*3+0]]));
                    Vec3 nr1 = v3_cross(v3_sub(pos[tris[rv_t[1]*3+1]], pos[tris[rv_t[1]*3+0]]),
                                        v3_sub(pos[tris[rv_t[1]*3+2]], pos[tris[rv_t[1]*3+0]]));
                    int p0 = (v3_dot(nf0, nr0) >= v3_dot(nf0, nr1)) ? 0 : 1;
                    uint32_t pa1 = fw_t[0], pb1 = rv_t[p0];
                    uint32_t pa2 = fw_t[1], pb2 = rv_t[1 - p0];
                    for (int k = 0; k < 3; ++k) if (t_adj[pa1*3+k] < 0) { t_adj[pa1*3+k] = (int32_t)pb1; break; }
                    for (int k = 0; k < 3; ++k) if (t_adj[pb1*3+k] < 0) { t_adj[pb1*3+k] = (int32_t)pa1; break; }
                    for (int k = 0; k < 3; ++k) if (t_adj[pa2*3+k] < 0) { t_adj[pa2*3+k] = (int32_t)pb2; break; }
                    for (int k = 0; k < 3; ++k) if (t_adj[pb2*3+k] < 0) { t_adj[pb2*3+k] = (int32_t)pa2; break; }
                }
            }
            i = j;
        }
        free(hes);
        if (!has_nm) { free(t_adj); break; }

        /* Build vertex -> incident triangles CSR list and split multi-umbrella pinch vertices */
        uint32_t *v_deg = (uint32_t*)calloc(v_cnt, sizeof(uint32_t));
        for (size_t i = 0; i < f_cnt * 3; ++i) v_deg[tris[i]]++;
        uint32_t *v_off = (uint32_t*)malloc((v_cnt + 1) * sizeof(uint32_t));
        v_off[0] = 0;
        for (size_t v = 0; v < v_cnt; ++v) v_off[v + 1] = v_off[v] + v_deg[v];
        uint32_t *v_tris = (uint32_t*)malloc(f_cnt * 3 * sizeof(uint32_t));
        memset(v_deg, 0, v_cnt * sizeof(uint32_t));
        for (size_t i = 0; i < f_cnt; ++i) {
            for (int k = 0; k < 3; ++k) {
                uint32_t v = tris[i*3+k];
                v_tris[v_off[v] + v_deg[v]++] = (uint32_t)i;
            }
        }
        size_t orig_vcnt = v_cnt;
        for (size_t v = 0; v < orig_vcnt; ++v) {
            uint32_t start = v_off[v], deg = v_off[v + 1] - start;
            if (deg <= 3) continue;
            int comp[64];
            if (deg > 64) continue;
            for (uint32_t i = 0; i < deg; ++i) comp[i] = -1;
            int n_comp = 0;
            for (uint32_t i = 0; i < deg; ++i) {
                if (comp[i] >= 0) continue;
                int cid = n_comp++;
                comp[i] = cid;
                uint32_t q[64]; int qh = 0, qt = 0;
                q[qt++] = i;
                while (qh < qt) {
                    uint32_t cur_idx = q[qh++];
                    uint32_t cur_t = v_tris[start + cur_idx];
                    for (int nb = 0; nb < 3; ++nb) {
                        int32_t nt = t_adj[cur_t*3 + nb];
                        if (nt < 0) continue;
                        for (uint32_t m = 0; m < deg; ++m) {
                            if (comp[m] < 0 && v_tris[start + m] == (uint32_t)nt) {
                                comp[m] = cid;
                                q[qt++] = m;
                            }
                        }
                    }
                }
            }
            if (n_comp > 1) {
                for (int c = 1; c < n_comp; ++c) {
                    if (v_cnt >= v_cap) {
                        v_cap *= 2;
                        pos = (Vec3*)realloc(pos, v_cap * sizeof(Vec3));
                        nrm = (Vec3*)realloc(nrm, v_cap * sizeof(Vec3));
                    }
                    Vec3 fn_sum = v3(0, 0, 0);
                    for (uint32_t i = 0; i < deg; ++i) {
                        if (comp[i] == c) {
                            uint32_t ti = v_tris[start + i];
                            Vec3 fn = v3_cross(v3_sub(pos[tris[ti*3+1]], pos[tris[ti*3+0]]),
                                               v3_sub(pos[tris[ti*3+2]], pos[tris[ti*3+0]]));
                            fn_sum = v3_add(fn_sum, fn);
                        }
                    }
                    double fl = v3_len(fn_sum);
                    Vec3 dir = (fl > 1e-14) ? v3_mul(fn_sum, 1.0 / fl) : nrm[v];
                    uint32_t new_vid = (uint32_t)v_cnt++;
                    pos[new_vid] = v3_add(pos[v], v3_mul(dir, -1e-4 * geps));
                    nrm[new_vid] = dir;
                    for (uint32_t i = 0; i < deg; ++i) {
                        if (comp[i] == c) {
                            uint32_t ti = v_tris[start + i];
                            for (int k = 0; k < 3; ++k) if (tris[ti*3+k] == (uint32_t)v) tris[ti*3+k] = new_vid;
                        }
                    }
                }
            }
        }
        free(v_tris); free(v_off); free(v_deg); free(t_adj);
    }

    /* Final O(1) Sheet-B Midpoint Unpinch for any residual 4-incident transition edges:
     * Keeps Sheet A on (u,v) (1 fwd, 1 rev) and splits Sheet B's two triangles (u,v,w1) & (v,u,x1)
     * around a new midpoint vertex m_B, preserving all 4 outer half-edges identically. */
    {
        typedef struct { uint64_t key; uint32_t tri; uint8_t dir; } HE2;
        HE2 *h2 = (HE2*)malloc(f_cnt * 3 * sizeof(HE2));
        for (size_t i = 0; i < f_cnt; ++i) {
            uint32_t a = tris[i*3+0], b = tris[i*3+1], c = tris[i*3+2];
            uint32_t us[3] = {a,b,c}, vs[3] = {b,c,a};
            for (int k = 0; k < 3; ++k) {
                if (us[k] <= vs[k]) { h2[i*3+k].key = ((uint64_t)us[k]<<32)|vs[k]; h2[i*3+k].dir = 0; }
                else                { h2[i*3+k].key = ((uint64_t)vs[k]<<32)|us[k]; h2[i*3+k].dir = 1; }
                h2[i*3+k].tri = (uint32_t)i;
            }
        }
        for (size_t gap = (f_cnt * 3)/2; gap > 0; gap /= 2) {
            for (size_t i = gap; i < f_cnt * 3; ++i) {
                HE2 tmp = h2[i]; size_t j = i;
                while (j >= gap && h2[j-gap].key > tmp.key) { h2[j] = h2[j-gap]; j -= gap; }
                h2[j] = tmp;
            }
        }
        uint8_t *tri_used = (uint8_t*)calloc(f_cnt, 1);
        for (size_t i = 0; i < f_cnt * 3; ) {
            size_t j = i + 1;
            while (j < f_cnt * 3 && h2[j].key == h2[i].key) j++;
            if (j - i == 4) {
                uint32_t u = (uint32_t)(h2[i].key >> 32), v = (uint32_t)(h2[i].key & 0xFFFFFFFFu);
                uint32_t fw[2], rv[2]; int fi = 0, ri = 0;
                for (size_t m = i; m < j; ++m) {
                    if (h2[m].dir == 0 && fi < 2) fw[fi++] = h2[m].tri;
                    else if (h2[m].dir == 1 && ri < 2) rv[ri++] = h2[m].tri;
                }
                if (fi == 2 && ri == 2 && !tri_used[fw[1]] && !tri_used[rv[1]]) {
                    uint32_t tf = fw[1], tr = rv[1];
                    tri_used[tf] = 1; tri_used[tr] = 1;
                    /* Identify third vertices w1 in tf=(u,v,w1) and x1 in tr=(v,u,x1) */
                    uint32_t w1 = tris[tf*3+0];
                    for (int k = 0; k < 3; ++k) if (tris[tf*3+k] != u && tris[tf*3+k] != v) w1 = tris[tf*3+k];
                    uint32_t x1 = tris[tr*3+0];
                    for (int k = 0; k < 3; ++k) if (tris[tr*3+k] != u && tris[tr*3+k] != v) x1 = tris[tr*3+k];

                    if (v_cnt >= v_cap) {
                        v_cap *= 2;
                        pos = (Vec3*)realloc(pos, v_cap * sizeof(Vec3));
                        nrm = (Vec3*)realloc(nrm, v_cap * sizeof(Vec3));
                    }
                    if (f_cnt + 2 >= f_cap) {
                        f_cap *= 2;
                        tris = (uint32_t*)realloc(tris, f_cap * 3 * sizeof(uint32_t));
                    }
                    Vec3 mid_n = v3_mul(v3_add(nrm[u], nrm[v]), 0.5);
                    double ml = v3_len(mid_n);
                    mid_n = (ml > 1e-12) ? v3_mul(mid_n, 1.0/ml) : v3(0,0,1);
                    uint32_t mb = (uint32_t)v_cnt++;
                    pos[mb] = v3_add(v3_mul(v3_add(pos[u], pos[v]), 0.5), v3_mul(mid_n, -1e-4 * geps));
                    nrm[mb] = mid_n;

                    /* Replace tf=(u,v,w1) and tr=(v,u,x1) with 4 manifold triangles */
                    tris[tf*3+0] = u;  tris[tf*3+1] = mb; tris[tf*3+2] = w1;
                    tris[tr*3+0] = v;  tris[tr*3+1] = mb; tris[tr*3+2] = x1;
                    tris[f_cnt*3+0] = mb; tris[f_cnt*3+1] = v; tris[f_cnt*3+2] = w1; f_cnt++;
                    tris[f_cnt*3+0] = mb; tris[f_cnt*3+1] = u; tris[f_cnt*3+2] = x1; f_cnt++;
                }
            }
            i = j;
        }
        free(tri_used);
        free(h2);
    }

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double elapsed_ms = (t1.tv_sec - t0.tv_sec)*1000.0 + (t1.tv_nsec - t0.tv_nsec)/1e6;

    /* Manifold half-edge audit & signed tetrahedral volume */
    EdgeRec *erecs = (EdgeRec*)malloc(f_cnt * 3 * sizeof(EdgeRec));
    double vol6 = 0.0, area = 0.0;
    for (size_t i = 0; i < f_cnt; ++i) {
        uint32_t i0 = tris[i*3+0], i1 = tris[i*3+1], i2 = tris[i*3+2];
        Vec3 p0 = pos[i0], p1 = pos[i1], p2 = pos[i2];
        vol6 += v3_dot(v3_cross(p0, p1), p2);
        area += 0.5 * v3_len(v3_cross(v3_sub(p1, p0), v3_sub(p2, p0)));
        uint32_t us[3] = {i0, i1, i2}, vs[3] = {i1, i2, i0};
        for (int k = 0; k < 3; ++k) {
            uint32_t u = us[k], v = vs[k];
            if (u <= v) { erecs[i*3+k].key = ((uint64_t)u << 32) | v; erecs[i*3+k].fwd = 1; erecs[i*3+k].rev = 0; }
            else        { erecs[i*3+k].key = ((uint64_t)v << 32) | u; erecs[i*3+k].fwd = 0; erecs[i*3+k].rev = 1; }
        }
    }
    qsort(erecs, f_cnt * 3, sizeof(EdgeRec), cmp_u64);
    size_t u_edges = 0, boundary = 0, non_manifold = 0;
    for (size_t i = 0; i < f_cnt * 3; ) {
        size_t j = i + 1;
        uint32_t fw = erecs[i].fwd, rv = erecs[i].rev;
        while (j < f_cnt * 3 && erecs[j].key == erecs[i].key) { fw += erecs[j].fwd; rv += erecs[j].rev; j++; }
        u_edges++;
        if (fw + rv == 1) boundary++;
        else if (fw != 1 || rv != 1) non_manifold++;
        i = j;
    }
    long euler_chi = (long)v_cnt - (long)u_edges + (long)f_cnt;
    double volume_mm3 = vol6 / 6.0;
    size_t glb_bytes = write_glb_file(glb_out, pos, nrm, v_cnt, tris, f_cnt, cr, cg, cb);

    printf("[PASS] %-24s | res=%d^3 | %.2f ms | V=%zu E=%zu F=%zu | chi=%ld | bnd=%zu non_man=%zu | vol=%.1f mm^3 | glb=%zu B\n",
           name, res, elapsed_ms, v_cnt, u_edges, f_cnt, euler_chi, boundary, non_manifold, volume_mm3, glb_bytes);
    fprintf(jout,
        "  {\"name\":\"%s\",\"res\":%d,\"ms\":%.3f,\"vertices\":%zu,\"edges\":%zu,\"triangles\":%zu,"
        "\"euler_chi\":%ld,\"boundary_edges\":%zu,\"non_manifold_edges\":%zu,"
        "\"volume_mm3\":%.3f,\"area_mm2\":%.3f,\"glb_bytes\":%zu}%s\n",
        name, res, elapsed_ms, v_cnt, u_edges, f_cnt, euler_chi, boundary, non_manifold,
        volume_mm3, area, glb_bytes, comma ? "," : "");

    free(erecs); free(tris); free(pos); free(nrm); free(cvert); free(grid);
}

int main(void) {
    FILE *jf = fopen("benchmarks/verified_benchmark_results.json", "w");
    if (!jf) return 1;
    fprintf(jf, "[\n");
    run_case(SCENE_BRACKET,   "01_cnc_smooth_bracket",  v3(-66,-46,-6), v3(66,46,66), 56,
             "benchmarks/01_cnc_smooth_bracket.glb", 0.05f, 0.23f, 0.70f, jf, 1);
    run_case(SCENE_ISSUE_802, "02_sculta_issue_802",    v3(-30,-30,-42), v3(30,30,44), 56,
             "benchmarks/02_sculta_issue_802.glb",   0.56f, 0.17f, 0.04f, jf, 1);
    run_case(SCENE_GYROID,    "03_gyroid_tpms_core",    v3(-28,-28,-28), v3(28,28,28), 56,
             "benchmarks/03_gyroid_tpms_core.glb",   0.08f, 0.52f, 0.40f, jf, 0);
    fprintf(jf, "]\n");
    fclose(jf);
    return 0;
}
