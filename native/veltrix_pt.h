/*
 * Veltrix 0.0.1 — Multi-Core SAH-BVH Monte Carlo Path Tracer, Principled BSDF,
 * 3D UV-Free Procedural Shaders, Edge-Stopping A-Trous SVGF Denoiser, AgX/ACES
 * Tone Mapper, and Pure-C GIF89a / Y4M Animation Encoders.
 * SPDX-License-Identifier: Apache-2.0
 */
#ifndef VELTRIX_PT_H
#define VELTRIX_PT_H

#include <pthread.h>
#include <unistd.h>

static inline int vx_cpu_count(void) {
#if defined(_SC_NPROCESSORS_ONLN)
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    if (n > 0) return (int)n;
#endif
    return 8;
}


typedef enum {
    VX_SHADER_SOLID = 0,
    VX_SHADER_CHECKER = 1,
    VX_SHADER_NOISE = 2,
    VX_SHADER_MARBLE = 3,
    VX_SHADER_WOOD = 4,
    VX_SHADER_BRICK = 5,
    VX_SHADER_VORONOI = 6,
    VX_SHADER_CARBON = 7
} VxShaderType;

typedef struct {
    char name[32];
    float rgba[4];
    float color2[3];
    int has_color2;
    float metallic;
    float roughness;
    float ior;
    float transmission;
    float clearcoat;
    float sheen;
    float emission;
    VxShaderType shader;
    float tex_scale;
    int tex_id;
} VxMat;

typedef enum {
    VX_LIGHT_AREA = 0,
    VX_LIGHT_POINT = 1,
    VX_LIGHT_SPOT = 2,
    VX_LIGHT_SUN = 3
} VxLightType;

typedef struct {
    VxLightType type;
    V3 pos;
    V3 target;
    float color[3];
    float power;
    float size;
    float spot_deg;
} VxLight;

typedef struct {
    int explicit_cam;
    V3 eye;
    V3 target;
    double fov_deg;
    double aperture;
    double focus_dist;
} VxCamera;

typedef struct {
    int enabled;
    int width, height;
    int spp;
    int bounces;
    int denoise;
    int tonemap; /* 0 = AgX, 1 = ACES, 2 = sRGB */
    double bloom;
    int frames;
    int fps;
    double sky_power;
    double sky_turbidity;
    int has_sky;
    int sky_preset; /* 0=custom/default, 1=studio, 2=sunset, 3=alpine, 4=night */
    int hdri_id;
    float sky_rot;
    float sky_col[3];
    int ground_plane;
    double exposure;
    double vignette;
    double ca;
} VxRenderCfg;

typedef struct {
    char name[32];
    int is_helper;
    Mesh mesh;
    VxMat mat;
} VxPart;

static inline void vx_mat_default(VxMat *m) {
    memset(m, 0, sizeof(*m));
    strcpy(m->name, "veltrix_pbr");
    m->rgba[0] = 0.22f; m->rgba[1] = 0.52f; m->rgba[2] = 0.88f; m->rgba[3] = 1.0f;
    m->color2[0] = 0.08f; m->color2[1] = 0.12f; m->color2[2] = 0.20f;
    m->metallic = 0.45f;
    m->roughness = 0.35f;
    m->ior = 1.50f;
    m->tex_scale = 2.0f;
    m->tex_id = -1;
}

static inline void vx_mat_apply_preset(VxMat *m, const char *preset) {
    vx_mat_default(m);
    snprintf(m->name, sizeof(m->name), "%.31s", preset);
    if (strcmp(preset, "steel") == 0 || strcmp(preset, "stainless") == 0) {
        m->rgba[0] = 0.72f; m->rgba[1] = 0.75f; m->rgba[2] = 0.79f;
        m->metallic = 0.96f; m->roughness = 0.24f;
    } else if (strcmp(preset, "chrome") == 0) {
        m->rgba[0] = 0.88f; m->rgba[1] = 0.90f; m->rgba[2] = 0.93f;
        m->metallic = 1.0f; m->roughness = 0.06f;
    } else if (strcmp(preset, "aluminum") == 0 || strcmp(preset, "aluminium") == 0) {
        m->rgba[0] = 0.84f; m->rgba[1] = 0.86f; m->rgba[2] = 0.88f;
        m->metallic = 0.92f; m->roughness = 0.28f;
    } else if (strcmp(preset, "titanium") == 0) {
        m->rgba[0] = 0.58f; m->rgba[1] = 0.57f; m->rgba[2] = 0.55f;
        m->metallic = 0.90f; m->roughness = 0.32f;
    } else if (strcmp(preset, "copper") == 0) {
        m->rgba[0] = 0.93f; m->rgba[1] = 0.52f; m->rgba[2] = 0.36f;
        m->metallic = 0.98f; m->roughness = 0.20f;
    } else if (strcmp(preset, "gold") == 0) {
        m->rgba[0] = 0.98f; m->rgba[1] = 0.78f; m->rgba[2] = 0.28f;
        m->metallic = 1.0f; m->roughness = 0.14f;
    } else if (strcmp(preset, "brass") == 0 || strcmp(preset, "bronze") == 0) {
        m->rgba[0] = 0.86f; m->rgba[1] = 0.65f; m->rgba[2] = 0.28f;
        m->metallic = 0.94f; m->roughness = 0.25f;
    } else if (strcmp(preset, "glass") == 0) {
        m->rgba[0] = 0.94f; m->rgba[1] = 0.98f; m->rgba[2] = 1.0f; m->rgba[3] = 0.25f;
        m->metallic = 0.0f; m->roughness = 0.03f; m->transmission = 0.96f; m->ior = 1.52f;
    } else if (strcmp(preset, "ceramic") == 0 || strcmp(preset, "porcelain") == 0) {
        m->rgba[0] = 0.92f; m->rgba[1] = 0.93f; m->rgba[2] = 0.95f;
        m->metallic = 0.02f; m->roughness = 0.15f; m->clearcoat = 0.85f;
    } else if (strcmp(preset, "walnut") == 0 || strcmp(preset, "wood") == 0 || strcmp(preset, "oak") == 0) {
        m->rgba[0] = 0.46f; m->rgba[1] = 0.26f; m->rgba[2] = 0.13f;
        m->color2[0] = 0.22f; m->color2[1] = 0.11f; m->color2[2] = 0.05f; m->has_color2 = 1;
        m->metallic = 0.0f; m->roughness = 0.42f; m->clearcoat = 0.35f;
        m->shader = VX_SHADER_WOOD; m->tex_scale = 4.0f;
    } else if (strcmp(preset, "marble") == 0) {
        m->rgba[0] = 0.92f; m->rgba[1] = 0.92f; m->rgba[2] = 0.90f;
        m->color2[0] = 0.24f; m->color2[1] = 0.27f; m->color2[2] = 0.32f; m->has_color2 = 1;
        m->metallic = 0.0f; m->roughness = 0.16f; m->clearcoat = 0.70f;
        m->shader = VX_SHADER_MARBLE; m->tex_scale = 2.6f;
    } else if (strcmp(preset, "carbon") == 0) {
        m->rgba[0] = 0.16f; m->rgba[1] = 0.17f; m->rgba[2] = 0.20f;
        m->color2[0] = 0.05f; m->color2[1] = 0.05f; m->color2[2] = 0.07f; m->has_color2 = 1;
        m->metallic = 0.35f; m->roughness = 0.26f; m->clearcoat = 0.90f;
        m->shader = VX_SHADER_CARBON; m->tex_scale = 18.0f;
    } else if (strcmp(preset, "obsidian") == 0) {
        m->rgba[0] = 0.07f; m->rgba[1] = 0.08f; m->rgba[2] = 0.12f;
        m->metallic = 0.10f; m->roughness = 0.08f; m->clearcoat = 0.90f;
    } else if (strcmp(preset, "rubber") == 0) {
        m->rgba[0] = 0.12f; m->rgba[1] = 0.13f; m->rgba[2] = 0.15f;
        m->metallic = 0.0f; m->roughness = 0.85f;
    } else if (strcmp(preset, "plastic") == 0) {
        m->rgba[0] = 0.20f; m->rgba[1] = 0.54f; m->rgba[2] = 0.90f;
        m->metallic = 0.0f; m->roughness = 0.30f; m->clearcoat = 0.40f;
    } else if (strcmp(preset, "velvet") == 0 || strcmp(preset, "fabric") == 0) {
        m->rgba[0] = 0.55f; m->rgba[1] = 0.10f; m->rgba[2] = 0.18f;
        m->metallic = 0.0f; m->roughness = 0.78f; m->sheen = 0.92f;
    }
}

/* ============================================================================
 * FAST PCG32 RNG + 3D PROCEDURAL SOLID TEXTURES (NO UVS REQUIRED)
 * ============================================================================ */
typedef struct { uint64_t state, inc; } VxRng;

static inline uint32_t vx_rng_u32(VxRng *r) {
    uint64_t old = r->state;
    r->state = old * 6364136223846793005ULL + r->inc;
    uint32_t xsh = (uint32_t)(((old >> 18u) ^ old) >> 27u);
    uint32_t rot = (uint32_t)(old >> 59u);
    return (xsh >> rot) | (xsh << ((-rot) & 31));
}
static inline float vx_rng_f32(VxRng *r) {
    return (float)(vx_rng_u32(r) >> 8) * (1.0f / 16777216.0f);
}
static inline void vx_rng_seed(VxRng *r, uint64_t seed, uint64_t seq) {
    r->state = 0U;
    r->inc = (seq << 1u) | 1u;
    vx_rng_u32(r);
    r->state += seed;
    vx_rng_u32(r);
}

typedef struct { float x, y, z; } F3;
static inline F3 f3(float x, float y, float z) { F3 r = {x, y, z}; return r; }
static inline F3 f3_add(F3 a, F3 b) { return f3(a.x+b.x, a.y+b.y, a.z+b.z); }
static inline F3 f3_sub(F3 a, F3 b) { return f3(a.x-b.x, a.y-b.y, a.z-b.z); }
static inline F3 f3_mul(F3 a, float s) { return f3(a.x*s, a.y*s, a.z*s); }
static inline F3 f3_mulv(F3 a, F3 b) { return f3(a.x*b.x, a.y*b.y, a.z*b.z); }
static inline float f3_dot(F3 a, F3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static inline F3 f3_cross(F3 a, F3 b) {
    return f3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}
static inline float f3_len(F3 a) { return sqrtf(f3_dot(a, a)); }
static inline F3 f3_norm(F3 a) {
    float l = f3_len(a);
    return (l > 1e-12f) ? f3_mul(a, 1.0f / l) : f3(0.0f, 0.0f, 1.0f);
}
static inline F3 f3_lerp(F3 a, F3 b, float t) {
    return f3(a.x + (b.x - a.x)*t, a.y + (b.y - a.y)*t, a.z + (b.z - a.z)*t);
}
static inline float clampf(float x, float lo, float hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static inline uint32_t vx_hash3i(int x, int y, int z) {
    uint32_t h = (uint32_t)x * 374761393U + (uint32_t)y * 668265263U + (uint32_t)z * 2246822519U;
    h = (h ^ (h >> 13)) * 1274126177U;
    return h ^ (h >> 16);
}

static inline float vx_noise3(float x, float y, float z) {
    int ix = (int)floorf(x), iy = (int)floorf(y), iz = (int)floorf(z);
    float fx = x - ix, fy = y - iy, fz = z - iz;
    float ux = fx*fx*(3.0f - 2.0f*fx), uy = fy*fy*(3.0f - 2.0f*fy), uz = fz*fz*(3.0f - 2.0f*fz);
    float c[8];
    for (int i = 0; i < 8; ++i) {
        uint32_t h = vx_hash3i(ix + (i & 1), iy + ((i >> 1) & 1), iz + ((i >> 2) & 1));
        c[i] = (float)(h & 0xFFFFu) * (1.0f / 65535.0f);
    }
    float x00 = c[0] + (c[1] - c[0])*ux, x10 = c[2] + (c[3] - c[2])*ux;
    float x01 = c[4] + (c[5] - c[4])*ux, x11 = c[6] + (c[7] - c[6])*ux;
    float y0 = x00 + (x10 - x00)*uy, y1 = x01 + (x11 - x01)*uy;
    return y0 + (y1 - y0)*uz;
}

static inline float vx_fbm3(F3 p) {
    float sum = 0.0f, amp = 0.5f;
    for (int o = 0; o < 4; ++o) {
        sum += amp * vx_noise3(p.x, p.y, p.z);
        p = f3_mul(p, 2.03f);
        amp *= 0.5f;
    }
    return sum;
}

static inline float vx_voronoi3(F3 p, float *out_edge) {
    int ix = (int)floorf(p.x), iy = (int)floorf(p.y), iz = (int)floorf(p.z);
    float d1 = 1e9f, d2 = 1e9f;
    for (int dz = -1; dz <= 1; ++dz)
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx) {
                uint32_t h = vx_hash3i(ix + dx, iy + dy, iz + dz);
                float jx = (float)(h & 0x3FFu) / 1023.0f;
                float jy = (float)((h >> 10) & 0x3FFu) / 1023.0f;
                float jz = (float)((h >> 20) & 0x3FFu) / 1023.0f;
                F3 fp = f3(ix + dx + jx - p.x, iy + dy + jy - p.y, iz + dz + jz - p.z);
                float d = f3_dot(fp, fp);
                if (d < d1) { d2 = d1; d1 = d; }
                else if (d < d2) { d2 = d; }
            }
    d1 = sqrtf(d1); d2 = sqrtf(d2);
    if (out_edge) *out_edge = clampf(d2 - d1, 0.0f, 1.0f);
    return clampf(d1, 0.0f, 1.0f);
}


/* ============================================================================
 * ZERO-DEPENDENCY RADIANCE .HDR / .PPM / .TGA LOADER & TRI-PLANAR / HDRI SAMPLER
 * ============================================================================ */
typedef struct {
    char path[256];
    int w, h;
    F3 *pix;
} VxImage;

static VxImage g_vx_imgs[16];
static int g_vx_n_imgs = 0;

static void vx_ppm_skip_ws_comments(FILE *f) {
    int c;
    while ((c = fgetc(f)) != EOF) {
        if (isspace(c)) continue;
        if (c == '#') { while ((c = fgetc(f)) != EOF && c != '\n') {} continue; }
        ungetc(c, f);
        break;
    }
}

static inline F3 vx_rgbe_to_f3(const uint8_t rgbe[4]) {
    if (rgbe[3] == 0) return f3(0.0f, 0.0f, 0.0f);
    float s = ldexpf(1.0f, (int)rgbe[3] - (128 + 8));
    return f3((rgbe[0] + 0.5f) * s, (rgbe[1] + 0.5f) * s, (rgbe[2] + 0.5f) * s);
}

static int vx_load_image_cached(const char *path) {
    if (!path || !path[0]) return -1;
    for (int i = 0; i < g_vx_n_imgs; ++i)
        if (strcmp(g_vx_imgs[i].path, path) == 0) return i;
    if (g_vx_n_imgs >= 16) return -1;

    FILE *f = fopen(path, "rb");
    if (!f) return -1;

    uint8_t head[16] = {0};
    size_t nr = fread(head, 1, sizeof(head), f);
    fseek(f, 0, SEEK_SET);
    if (nr < 4) { fclose(f); return -1; }

    int W = 0, H = 0;
    F3 *pix = NULL;

    /* 1. Radiance .HDR (#?RADIANCE or #?RGBE) */
    if (memcmp(head, "#?", 2) == 0) {
        char line[256];
        while (fgets(line, sizeof(line), f)) {
            if (line[0] == '\n' || (line[0] == '\r' && line[1] == '\n')) break;
        }
        if (fgets(line, sizeof(line), f)) {
            char ys[8] = {0}, xs[8] = {0};
            if (sscanf(line, "%7s %d %7s %d", ys, &H, xs, &W) != 4 || W <= 0 || H <= 0 || W > 16384 || H > 16384) {
                fclose(f); return -1;
            }
            pix = (F3*)malloc((size_t)W * H * sizeof(F3));
            uint8_t *scan = (uint8_t*)malloc((size_t)W * 4);
            for (int y = 0; y < H; ++y) {
                uint8_t rgbe[4];
                if (fread(rgbe, 1, 4, f) != 4) break;
                if (rgbe[0] == 2 && rgbe[1] == 2 && !(rgbe[2] & 0x80) && (((int)rgbe[2] << 8) | rgbe[3]) == W) {
                    for (int ch = 0; ch < 4; ++ch) {
                        int x = 0;
                        while (x < W) {
                            int code = fgetc(f);
                            if (code == EOF) { x = W; break; }
                            if (code > 128) {
                                int run = code - 128;
                                int val = fgetc(f);
                                for (int k = 0; k < run && x < W; ++k) scan[(x++) * 4 + ch] = (uint8_t)val;
                            } else {
                                int run = code;
                                for (int k = 0; k < run && x < W; ++k) scan[(x++) * 4 + ch] = (uint8_t)fgetc(f);
                            }
                        }
                    }
                    for (int x = 0; x < W; ++x) pix[(size_t)y * W + x] = vx_rgbe_to_f3(&scan[x * 4]);
                } else {
                    pix[(size_t)y * W + 0] = vx_rgbe_to_f3(rgbe);
                    for (int x = 1; x < W; ++x) {
                        if (fread(rgbe, 1, 4, f) == 4) pix[(size_t)y * W + x] = vx_rgbe_to_f3(rgbe);
                    }
                }
            }
            free(scan);
        }
    }
    /* 2. Netpbm .PPM (P6 binary or P3 ASCII) */
    else if (head[0] == 'P' && (head[1] == '6' || head[1] == '3')) {
        char magic[4] = {0};
        if (fscanf(f, "%2s", magic) == 1) {
            int maxv = 255;
            vx_ppm_skip_ws_comments(f); if (fscanf(f, "%d", &W) != 1) W = 0;
            vx_ppm_skip_ws_comments(f); if (fscanf(f, "%d", &H) != 1) H = 0;
            vx_ppm_skip_ws_comments(f); if (fscanf(f, "%d", &maxv) != 1) maxv = 255;
            (void)fgetc(f);
            if (W > 0 && H > 0 && W <= 8192 && H <= 8192 && maxv > 0) {
                pix = (F3*)malloc((size_t)W * H * sizeof(F3));
                float inv = 1.0f / (float)maxv;
                if (magic[1] == '6') {
                    uint8_t *raw = (uint8_t*)malloc((size_t)W * H * 3);
                    size_t got = fread(raw, 1, (size_t)W * H * 3, f);
                    for (size_t i = 0; i < (size_t)W * H; ++i) {
                        uint8_t r = (i*3+2 < got) ? raw[i*3+0] : 0;
                        uint8_t g = (i*3+2 < got) ? raw[i*3+1] : 0;
                        uint8_t b = (i*3+2 < got) ? raw[i*3+2] : 0;
                        pix[i] = f3(srgb_to_lin(r * inv), srgb_to_lin(g * inv), srgb_to_lin(b * inv));
                    }
                    free(raw);
                } else {
                    for (size_t i = 0; i < (size_t)W * H; ++i) {
                        int r = 0, g = 0, b = 0;
                        if (fscanf(f, "%d %d %d", &r, &g, &b) != 3) break;
                        pix[i] = f3(srgb_to_lin(r * inv), srgb_to_lin(g * inv), srgb_to_lin(b * inv));
                    }
                }
            }
        }
    }
    /* 3. Uncompressed Truevision .TGA (24-bit or 32-bit BGR/BGRA) */
    else {
        uint8_t thdr[18];
        if (fread(thdr, 1, 18, f) == 18 && thdr[2] == 2 && (thdr[16] == 24 || thdr[16] == 32)) {
            W = (int)thdr[12] | ((int)thdr[13] << 8);
            H = (int)thdr[14] | ((int)thdr[15] << 8);
            int bpp = thdr[16] / 8;
            int top_down = (thdr[17] & 0x20) != 0;
            if (thdr[0] > 0) fseek(f, thdr[0], SEEK_CUR);
            if (W > 0 && H > 0 && W <= 8192 && H <= 8192) {
                pix = (F3*)malloc((size_t)W * H * sizeof(F3));
                uint8_t *row = (uint8_t*)malloc((size_t)W * bpp);
                for (int y = 0; y < H; ++y) {
                    int dst_y = top_down ? y : (H - 1 - y);
                    if (fread(row, 1, (size_t)W * bpp, f) != (size_t)W * bpp) break;
                    for (int x = 0; x < W; ++x) {
                        const uint8_t *p = &row[x * bpp];
                        pix[(size_t)dst_y * W + x] = f3(srgb_to_lin(p[2]/255.0f), srgb_to_lin(p[1]/255.0f), srgb_to_lin(p[0]/255.0f));
                    }
                }
                free(row);
            }
        }
    }

    fclose(f);
    if (!pix || W <= 0 || H <= 0) { free(pix); return -1; }
    int id = g_vx_n_imgs++;
    snprintf(g_vx_imgs[id].path, sizeof(g_vx_imgs[id].path), "%.255s", path);
    g_vx_imgs[id].w = W; g_vx_imgs[id].h = H; g_vx_imgs[id].pix = pix;
    return id;
}

static inline F3 vx_sample_img_wrap(int id, float u, float v) {
    if (id < 0 || id >= g_vx_n_imgs) return f3(1, 1, 1);
    const VxImage *im = &g_vx_imgs[id];
    u = u - floorf(u);
    v = v - floorf(v);
    float fx = u * im->w - 0.5f, fy = v * im->h - 0.5f;
    int x0 = (int)floorf(fx), y0 = (int)floorf(fy);
    float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % im->w) + im->w) % im->w, xb = (xa + 1) % im->w;
    int ya = ((y0 % im->h) + im->h) % im->h, yb = (ya + 1) % im->h;
    F3 c00 = im->pix[(size_t)ya * im->w + xa], c10 = im->pix[(size_t)ya * im->w + xb];
    F3 c01 = im->pix[(size_t)yb * im->w + xa], c11 = im->pix[(size_t)yb * im->w + xb];
    return f3_lerp(f3_lerp(c00, c10, tx), f3_lerp(c01, c11, tx), ty);
}

static inline F3 vx_sample_img_equirect(int id, F3 rd) {
    if (id < 0 || id >= g_vx_n_imgs) return f3(0, 0, 0);
    const VxImage *im = &g_vx_imgs[id];
    float u = atan2f(rd.y, rd.x) * (0.5f / (float)M_PI) + 0.5f;
    float v = acosf(clampf(rd.z, -1.0f, 1.0f)) * (1.0f / (float)M_PI);
    u = u - floorf(u);
    v = clampf(v, 0.0f, 0.99999f);
    float fx = u * im->w - 0.5f, fy = v * (im->h - 1);
    int x0 = (int)floorf(fx), y0 = (int)floorf(fy);
    float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % im->w) + im->w) % im->w, xb = (xa + 1) % im->w;
    int ya = y0 < 0 ? 0 : (y0 >= im->h ? im->h - 1 : y0);
    int yb = (ya + 1 < im->h) ? (ya + 1) : (im->h - 1);
    F3 c00 = im->pix[(size_t)ya * im->w + xa], c10 = im->pix[(size_t)ya * im->w + xb];
    F3 c01 = im->pix[(size_t)yb * im->w + xa], c11 = im->pix[(size_t)yb * im->w + xb];
    return f3_lerp(f3_lerp(c00, c10, tx), f3_lerp(c01, c11, tx), ty);
}

static inline F3 vx_eval_surface_shader(const VxMat *m, F3 wp, F3 wn, float *io_rough) {
    F3 c1 = f3(srgb_to_lin(m->rgba[0]), srgb_to_lin(m->rgba[1]), srgb_to_lin(m->rgba[2]));
    if (m->tex_id >= 0) {
        /* UV-Free Tri-Planar Box Projection onto arbitrary 3D geometry */
        float s = fmaxf(m->tex_scale, 0.01f);
        float wx = powf(fabsf(wn.x), 4.0f), wy = powf(fabsf(wn.y), 4.0f), wz = powf(fabsf(wn.z), 4.0f);
        float wsum = fmaxf(wx + wy + wz, 1e-6f);
        F3 cx = vx_sample_img_wrap(m->tex_id, wp.y * s, -wp.z * s);
        F3 cy = vx_sample_img_wrap(m->tex_id, wp.x * s, -wp.z * s);
        F3 cz = vx_sample_img_wrap(m->tex_id, wp.x * s, -wp.y * s);
        F3 tex = f3_mul(f3_add(f3_mul(cx, wx), f3_add(f3_mul(cy, wy), f3_mul(cz, wz))), 1.0f / wsum);
        return f3_mulv(tex, c1);
    }
    if (m->shader == VX_SHADER_SOLID) return c1;
    F3 c2 = m->has_color2
        ? f3(srgb_to_lin(m->color2[0]), srgb_to_lin(m->color2[1]), srgb_to_lin(m->color2[2]))
        : f3_mul(c1, 0.22f);
    float s = fmaxf(m->tex_scale, 0.05f);
    F3 q = f3_mul(wp, s);
    switch (m->shader) {
        case VX_SHADER_CHECKER: {
            int p = ((int)floorf(q.x + 1e-4f) + (int)floorf(q.y + 1e-4f) + (int)floorf(q.z + 1e-4f)) & 1;
            return p ? c2 : c1;
        }
        case VX_SHADER_NOISE: {
            float n = clampf(vx_fbm3(q) * 1.25f - 0.1f, 0.0f, 1.0f);
            return f3_lerp(c2, c1, n);
        }
        case VX_SHADER_MARBLE: {
            float v = 0.5f + 0.5f * sinf(q.x * 2.2f + q.z * 0.9f + 6.5f * vx_fbm3(q));
            v = powf(clampf(v, 0.0f, 1.0f), 0.65f);
            *io_rough = clampf(*io_rough + (1.0f - v) * 0.12f, 0.02f, 1.0f);
            return f3_lerp(c2, c1, v);
        }
        case VX_SHADER_WOOD: {
            float r = hypotf(q.x, q.y * 0.85f) + 1.8f * vx_fbm3(f3_mul(q, 0.45f));
            float grain = 0.5f - 0.5f * cosf(2.0f * (float)M_PI * r);
            *io_rough = clampf(*io_rough + (1.0f - grain) * 0.15f, 0.05f, 1.0f);
            return f3_lerp(c2, c1, grain);
        }
        case VX_SHADER_BRICK: {
            float row = floorf(q.z * 2.0f);
            float bx = q.x + 0.5f * fmodf(fabsf(row), 2.0f);
            float fx = bx - floorf(bx), fz = (q.z * 2.0f) - row;
            int mortar = (fx < 0.07f || fx > 0.93f || fz < 0.10f || fz > 0.90f);
            if (mortar) { *io_rough = 0.88f; return c2; }
            float tint = 0.85f + 0.30f * vx_noise3(floorf(bx), floorf(q.y), row);
            return f3_mul(c1, tint);
        }
        case VX_SHADER_VORONOI: {
            float edge = 0.0f;
            float d = vx_voronoi3(q, &edge);
            float border = (edge < 0.07f) ? (edge / 0.07f) : 1.0f;
            return f3_mul(f3_lerp(c1, c2, clampf(d * 0.85f, 0.0f, 1.0f)), 0.35f + 0.65f * border);
        }
        case VX_SHADER_CARBON: {
            int ix = (int)floorf(q.x), iy = (int)floorf(q.y);
            int weave = ((ix + iy) & 2) ? 1 : 0;
            *io_rough = weave ? 0.22f : 0.36f;
            return weave ? c1 : c2;
        }
        default: return c1;
    }
}

/* ============================================================================
 * 12-BIN SURFACE AREA HEURISTIC (SAH) FLAT BVH ACCELERATOR
 * ============================================================================ */
typedef struct {
    F3 p0, e1, e2;
    F3 n0, n1, n2;
    F3 c;
    F3 bmin, bmax;
    uint32_t part_id;
} VxTri;

typedef struct {
    F3 bmin, bmax;
    uint32_t left_or_first;
    uint32_t count; /* 0 = interior node (children at left_or_first and left_or_first+1) */
} VxBvhNode;

static inline F3 f3_min(F3 a, F3 b) { return f3(fminf(a.x,b.x), fminf(a.y,b.y), fminf(a.z,b.z)); }
static inline F3 f3_max(F3 a, F3 b) { return f3(fmaxf(a.x,b.x), fmaxf(a.y,b.y), fmaxf(a.z,b.z)); }
static inline float vx_aabb_area(F3 lo, F3 hi) {
    F3 d = f3_max(f3_sub(hi, lo), f3(0,0,0));
    return 2.0f * (d.x*d.y + d.y*d.z + d.z*d.x);
}

static void vx_bvh_subdivide(VxBvhNode *nodes, uint32_t *n_used, uint32_t cap,
                             VxTri *tris, uint32_t node_idx) {
    VxBvhNode *nd = &nodes[node_idx];
    if (nd->count <= 4 || *n_used + 2 > cap) return;

    F3 cmin = f3(1e30f,1e30f,1e30f), cmax = f3(-1e30f,-1e30f,-1e30f);
    for (uint32_t i = 0; i < nd->count; ++i) {
        F3 c = tris[nd->left_or_first + i].c;
        cmin = f3_min(cmin, c); cmax = f3_max(cmax, c);
    }
    F3 ext = f3_sub(cmax, cmin);
    int axis = 0;
    if (ext.y > ext.x && ext.y >= ext.z) axis = 1;
    else if (ext.z > ext.x && ext.z > ext.y) axis = 2;
    float span = (axis == 0) ? ext.x : ((axis == 1) ? ext.y : ext.z);
    if (span < 1e-7f) return;

    /* 12-Bin SAH Split Search */
    enum { NBINS = 12 };
    F3 b_lo[NBINS], b_hi[NBINS];
    uint32_t b_cnt[NBINS] = {0};
    for (int b = 0; b < NBINS; ++b) {
        b_lo[b] = f3(1e30f,1e30f,1e30f);
        b_hi[b] = f3(-1e30f,-1e30f,-1e30f);
    }
    float c0 = (axis == 0) ? cmin.x : ((axis == 1) ? cmin.y : cmin.z);
    float inv_s = (float)NBINS / span;
    for (uint32_t i = 0; i < nd->count; ++i) {
        const VxTri *t = &tris[nd->left_or_first + i];
        float cv = (axis == 0) ? t->c.x : ((axis == 1) ? t->c.y : t->c.z);
        int b = (int)((cv - c0) * inv_s);
        if (b < 0) b = 0; else if (b >= NBINS) b = NBINS - 1;
        b_cnt[b]++;
        b_lo[b] = f3_min(b_lo[b], t->bmin);
        b_hi[b] = f3_max(b_hi[b], t->bmax);
    }

    float l_area[NBINS - 1], r_area[NBINS - 1];
    uint32_t l_cnt[NBINS - 1], r_cnt[NBINS - 1];
    F3 clo = f3(1e30f,1e30f,1e30f), chi = f3(-1e30f,-1e30f,-1e30f);
    uint32_t csum = 0;
    for (int i = 0; i < NBINS - 1; ++i) {
        if (b_cnt[i]) { clo = f3_min(clo, b_lo[i]); chi = f3_max(chi, b_hi[i]); csum += b_cnt[i]; }
        l_cnt[i] = csum; l_area[i] = csum ? vx_aabb_area(clo, chi) : 0.0f;
    }
    clo = f3(1e30f,1e30f,1e30f); chi = f3(-1e30f,-1e30f,-1e30f); csum = 0;
    for (int i = NBINS - 1; i > 0; --i) {
        if (b_cnt[i]) { clo = f3_min(clo, b_lo[i]); chi = f3_max(chi, b_hi[i]); csum += b_cnt[i]; }
        r_cnt[i - 1] = csum; r_area[i - 1] = csum ? vx_aabb_area(clo, chi) : 0.0f;
    }

    float best_cost = 1e30f;
    int best_split = -1;
    for (int i = 0; i < NBINS - 1; ++i) {
        if (l_cnt[i] == 0 || r_cnt[i] == 0) continue;
        float cost = l_cnt[i] * l_area[i] + r_cnt[i] * r_area[i];
        if (cost < best_cost) { best_cost = cost; best_split = i; }
    }
    float leaf_cost = (float)nd->count * vx_aabb_area(nd->bmin, nd->bmax);
    if (best_split < 0 || best_cost >= leaf_cost * 0.98f) return;

    float split_pos = c0 + (span * (float)(best_split + 1)) / (float)NBINS;
    uint32_t i = nd->left_or_first;
    uint32_t j = i + nd->count - 1;
    while (i <= j) {
        float cv = (axis == 0) ? tris[i].c.x : ((axis == 1) ? tris[i].c.y : tris[i].c.z);
        if (cv < split_pos) {
            i++;
        } else {
            VxTri tmp = tris[i]; tris[i] = tris[j]; tris[j] = tmp;
            if (j == 0) break;
            j--;
        }
    }
    uint32_t left_cnt = i - nd->left_or_first;
    if (left_cnt == 0 || left_cnt == nd->count) return;

    uint32_t l_idx = *n_used;
    uint32_t r_idx = *n_used + 1;
    *n_used += 2;

    nodes[l_idx].left_or_first = nd->left_or_first;
    nodes[l_idx].count = left_cnt;
    nodes[r_idx].left_or_first = i;
    nodes[r_idx].count = nd->count - left_cnt;

    for (int c = 0; c < 2; ++c) {
        VxBvhNode *ch = &nodes[c == 0 ? l_idx : r_idx];
        F3 lo = f3(1e30f,1e30f,1e30f), hi = f3(-1e30f,-1e30f,-1e30f);
        for (uint32_t k = 0; k < ch->count; ++k) {
            lo = f3_min(lo, tris[ch->left_or_first + k].bmin);
            hi = f3_max(hi, tris[ch->left_or_first + k].bmax);
        }
        ch->bmin = lo; ch->bmax = hi;
    }

    nd->left_or_first = l_idx;
    nd->count = 0;
    vx_bvh_subdivide(nodes, n_used, cap, tris, l_idx);
    vx_bvh_subdivide(nodes, n_used, cap, tris, r_idx);
}

typedef struct {
    VxTri *tris;
    uint32_t n_tris;
    VxBvhNode *nodes;
    uint32_t n_nodes;
    const VxPart *parts;
    int n_parts;
    const VxLight *lights;
    int n_lights;
    VxRenderCfg cfg;
    F3 scene_min, scene_max;
    float ground_z;
} VxPtScene;

typedef struct {
    float t;
    F3 p, ng, ns;
    int part_id; /* -1 = studio ground shadow-catcher */
} VxHit;

static inline float vx_ray_aabb(F3 ro, F3 inv_d, F3 lo, F3 hi, float tmax) {
    float tx1 = (lo.x - ro.x) * inv_d.x, tx2 = (hi.x - ro.x) * inv_d.x;
    float tmin = fminf(tx1, tx2), tmx = fmaxf(tx1, tx2);
    float ty1 = (lo.y - ro.y) * inv_d.y, ty2 = (hi.y - ro.y) * inv_d.y;
    tmin = fmaxf(tmin, fminf(ty1, ty2)); tmx = fminf(tmx, fmaxf(ty1, ty2));
    float tz1 = (lo.z - ro.z) * inv_d.z, tz2 = (hi.z - ro.z) * inv_d.z;
    tmin = fmaxf(tmin, fminf(tz1, tz2)); tmx = fminf(tmx, fmaxf(tz1, tz2));
    return (tmx >= fmaxf(tmin, 0.0f) && tmin < tmax) ? fmaxf(tmin, 0.0f) : 1e30f;
}

static int vx_bvh_intersect(const VxPtScene *sc, F3 ro, F3 rd, float tmin, float tmax, VxHit *hit, int any_hit) {
    F3 inv_d = f3(
        1.0f / (fabsf(rd.x) > 1e-8f ? rd.x : (rd.x >= 0 ? 1e-8f : -1e-8f)),
        1.0f / (fabsf(rd.y) > 1e-8f ? rd.y : (rd.y >= 0 ? 1e-8f : -1e-8f)),
        1.0f / (fabsf(rd.z) > 1e-8f ? rd.z : (rd.z >= 0 ? 1e-8f : -1e-8f))
    );
    int found = 0;
    hit->t = tmax;

    if (sc->n_nodes > 0) {
        uint32_t stack[64];
        int sp = 0;
        if (vx_ray_aabb(ro, inv_d, sc->nodes[0].bmin, sc->nodes[0].bmax, hit->t) < 1e29f)
            stack[sp++] = 0;

        while (sp > 0) {
            const VxBvhNode *nd = &sc->nodes[stack[--sp]];
            if (nd->count > 0) {
                for (uint32_t i = 0; i < nd->count; ++i) {
                    const VxTri *tr = &sc->tris[nd->left_or_first + i];
                    F3 h = f3_cross(rd, tr->e2);
                    float a = f3_dot(tr->e1, h);
                    if (fabsf(a) < 1e-8f) continue;
                    float f = 1.0f / a;
                    F3 s = f3_sub(ro, tr->p0);
                    float u = f * f3_dot(s, h);
                    if (u < 0.0f || u > 1.0f) continue;
                    F3 q = f3_cross(s, tr->e1);
                    float v = f * f3_dot(rd, q);
                    if (v < 0.0f || u + v > 1.0f) continue;
                    float t = f * f3_dot(tr->e2, q);
                    if (t > tmin && t < hit->t) {
                        hit->t = t;
                        found = 1;
                        if (any_hit) return 1;
                        float w = 1.0f - u - v;
                        hit->p = f3_add(ro, f3_mul(rd, t));
                        hit->ng = f3_norm(f3_cross(tr->e1, tr->e2));
                        F3 sn = f3_norm(f3_add(f3_mul(tr->n0, w), f3_add(f3_mul(tr->n1, u), f3_mul(tr->n2, v))));
                        /* Respect CAD hard creases & planar caps: keep crisp face normal across 90-deg rims */
                        float min_vd = fminf(f3_dot(tr->n0, hit->ng), fminf(f3_dot(tr->n1, hit->ng), f3_dot(tr->n2, hit->ng)));
                        hit->ns = (fabsf(hit->ng.z) < 0.9995f && min_vd >= 0.940f && f3_dot(sn, hit->ng) >= 0.940f) ? sn : hit->ng;
                        hit->part_id = (int)tr->part_id;
                    }
                }
            } else {
                uint32_t c0 = nd->left_or_first, c1 = c0 + 1;
                float d0 = vx_ray_aabb(ro, inv_d, sc->nodes[c0].bmin, sc->nodes[c0].bmax, hit->t);
                float d1 = vx_ray_aabb(ro, inv_d, sc->nodes[c1].bmin, sc->nodes[c1].bmax, hit->t);
                if (d0 > d1) { float td = d0; d0 = d1; d1 = td; uint32_t tc = c0; c0 = c1; c1 = tc; }
                if (d1 < 1e29f && sp < 63) stack[sp++] = c1;
                if (d0 < 1e29f && sp < 63) stack[sp++] = c0;
            }
        }
    }

    /* Infinite studio shadow-catcher floor plane */
    if (sc->cfg.ground_plane && fabsf(rd.z) > 1e-6f) {
        float tg = (sc->ground_z - ro.z) / rd.z;
        if (tg > tmin && tg < hit->t) {
            F3 gp = f3_add(ro, f3_mul(rd, tg));
            F3 ctr = f3_mul(f3_add(sc->scene_min, sc->scene_max), 0.5f);
            float span = fmaxf(f3_len(f3_sub(sc->scene_max, sc->scene_min)), 1.0f);
            if (hypotf(gp.x - ctr.x, gp.y - ctr.y) < span * 6.5f) {
                hit->t = tg;
                if (any_hit) return 1;
                hit->p = gp;
                hit->ng = f3(0.0f, 0.0f, 1.0f);
                hit->ns = f3(0.0f, 0.0f, 1.0f);
                hit->part_id = -1;
                found = 1;
            }
        }
    }
    return found;
}

/* ============================================================================
 * PHYSICAL SKY, PRINCIPLED GGX/GLASS/CLEARCOAT BSDF & MIS PATH INTEGRATOR
 * ============================================================================ */
static inline F3 vx_eval_sky(const VxPtScene *sc, F3 rd) {
    float pwr = (float)sc->cfg.sky_power;
    if (pwr <= 0.0f) return f3(0, 0, 0);
    if (fabsf(sc->cfg.sky_rot) > 1e-4f) {
        float ang = sc->cfg.sky_rot * ((float)M_PI / 180.0f);
        float c = cosf(ang), s = sinf(ang);
        rd = f3(c * rd.x - s * rd.y, s * rd.x + c * rd.y, rd.z);
    }
    if (sc->cfg.hdri_id >= 0) {
        return f3_mul(vx_sample_img_equirect(sc->cfg.hdri_id, rd), pwr);
    }
    float up = clampf(rd.z, -1.0f, 1.0f);
    if (sc->cfg.sky_preset == 1) { /* "studio" 3-panel HDRI softbox dome */
        F3 base = (up >= 0.0f) ? f3_lerp(f3(0.09f,0.11f,0.14f), f3(0.04f,0.05f,0.08f), up) : f3(0.05f,0.06f,0.08f);
        float k1 = powf(fmaxf(0.0f, f3_dot(rd, f3_norm(f3(-0.6f, -0.65f, 0.48f)))), 14.0f);
        float k2 = powf(fmaxf(0.0f, f3_dot(rd, f3_norm(f3( 0.72f,-0.35f, 0.58f)))), 16.0f);
        float kr = powf(fmaxf(0.0f, f3_dot(rd, f3_norm(f3( 0.10f, 0.80f, 0.59f)))), 22.0f);
        F3 dome = f3_add(base, f3_add(f3_mul(f3(3.4f,3.2f,2.9f), k1),
                         f3_add(f3_mul(f3(1.5f,1.9f,2.5f), k2), f3_mul(f3(1.2f,2.2f,2.6f), kr))));
        return f3_mul(dome, pwr);
    }
    if (sc->cfg.sky_preset == 2) { /* "sunset" golden-hour HDRI dome */
        if (up < 0.0f) return f3_mul(f3(0.10f, 0.06f, 0.05f), pwr);
        F3 sky = f3_lerp(f3(1.45f, 0.54f, 0.18f), f3(0.10f, 0.16f, 0.44f), powf(up, 0.45f));
        float sd = fmaxf(0.0f, f3_dot(rd, f3_norm(f3(0.75f, -0.60f, 0.22f))));
        sky = f3_add(sky, f3_mul(f3(4.5f, 2.2f, 0.75f), powf(sd, 36.0f)));
        return f3_mul(sky, pwr);
    }
    if (sc->cfg.sky_preset == 3) { /* "alpine" high-altitude daylight dome */
        if (up < 0.0f) return f3_mul(f3(0.28f, 0.32f, 0.38f), pwr);
        F3 sky = f3_lerp(f3(0.82f, 0.90f, 1.05f), f3(0.12f, 0.30f, 0.76f), powf(up, 0.52f));
        float sd = fmaxf(0.0f, f3_dot(rd, f3_norm(f3(0.42f, -0.55f, 0.72f))));
        sky = f3_add(sky, f3_mul(f3(3.6f, 3.5f, 3.2f), powf(sd, 48.0f)));
        return f3_mul(sky, pwr);
    }
    if (sc->cfg.sky_preset == 4) { /* "night" moonlit city sky */
        if (up < 0.0f) return f3_mul(f3(0.02f, 0.025f, 0.04f), pwr);
        F3 sky = f3_lerp(f3(0.06f, 0.09f, 0.18f), f3(0.01f, 0.018f, 0.045f), powf(up, 0.5f));
        float md = fmaxf(0.0f, f3_dot(rd, f3_norm(f3(-0.45f, -0.50f, 0.74f))));
        sky = f3_add(sky, f3_mul(f3(0.9f, 1.1f, 1.5f), powf(md, 64.0f)));
        return f3_mul(sky, pwr);
    }
    if (up >= 0.0f) {
        F3 horizon = sc->cfg.has_sky
            ? f3(sc->cfg.sky_col[0]*1.1f, sc->cfg.sky_col[1]*1.1f, sc->cfg.sky_col[2]*1.1f)
            : f3(0.68f, 0.78f, 0.92f);
        F3 zenith = sc->cfg.has_sky
            ? f3(sc->cfg.sky_col[0]*0.6f, sc->cfg.sky_col[1]*0.7f, sc->cfg.sky_col[2])
            : f3(0.18f, 0.34f, 0.68f);
        F3 sky = f3_lerp(horizon, zenith, powf(up, 0.55f));
        F3 sun_d = f3_norm(f3(0.45f, -0.58f, 0.68f));
        float sd = fmaxf(0.0f, f3_dot(rd, sun_d));
        sky = f3_add(sky, f3_mul(f3(1.0f, 0.96f, 0.88f), 1.8f * powf(sd, 18.0f)));
        return f3_mul(sky, pwr);
    } else {
        return f3_mul(f3(0.09f, 0.11f, 0.14f), pwr);
    }
}

static inline void vx_make_onb(F3 n, F3 *t, F3 *b) {
    if (n.z < -0.99998f) { *t = f3(0.0f, -1.0f, 0.0f); *b = f3(-1.0f, 0.0f, 0.0f); return; }
    float a = 1.0f / (1.0f + n.z);
    float d = -n.x * n.y * a;
    *t = f3(1.0f - n.x * n.x * a, d, -n.x);
    *b = f3(d, 1.0f - n.y * n.y * a, -n.y);
}

static inline F3 vx_sample_cosine_hemi(F3 n, VxRng *rng) {
    float r1 = 2.0f * (float)M_PI * vx_rng_f32(rng);
    float r2 = vx_rng_f32(rng);
    float sr = sqrtf(r2);
    F3 t, b; vx_make_onb(n, &t, &b);
    return f3_norm(f3_add(f3_mul(t, cosf(r1)*sr), f3_add(f3_mul(b, sinf(r1)*sr), f3_mul(n, sqrtf(fmaxf(0.0f, 1.0f - r2))))));
}

static inline F3 vx_sample_ggx_half(F3 n, float alpha, VxRng *rng) {
    float u1 = vx_rng_f32(rng), u2 = vx_rng_f32(rng);
    float a2 = alpha * alpha;
    float cos_th = sqrtf(fmaxf(0.0f, (1.0f - u1) / fmaxf(1.0f + (a2 - 1.0f) * u1, 1e-7f)));
    float sin_th = sqrtf(fmaxf(0.0f, 1.0f - cos_th * cos_th));
    float phi = 2.0f * (float)M_PI * u2;
    F3 t, b; vx_make_onb(n, &t, &b);
    return f3_norm(f3_add(f3_mul(t, cosf(phi)*sin_th), f3_add(f3_mul(b, sinf(phi)*sin_th), f3_mul(n, cos_th))));
}

static inline float vx_schlick(float cos_t, float f0) {
    float m = clampf(1.0f - cos_t, 0.0f, 1.0f);
    float m2 = m * m;
    return f0 + (1.0f - f0) * m2 * m2 * m;
}

static inline F3 vx_schlick3(float cos_t, F3 f0) {
    float m = clampf(1.0f - cos_t, 0.0f, 1.0f);
    float m5 = m * m * m * m * m;
    return f3(f0.x + (1.0f - f0.x)*m5, f0.y + (1.0f - f0.y)*m5, f0.z + (1.0f - f0.z)*m5);
}

static inline float vx_d_ggx(float ndoth, float alpha) {
    float a2 = alpha * alpha;
    float d = ndoth * ndoth * (a2 - 1.0f) + 1.0f;
    return a2 / fmaxf((float)M_PI * d * d, 1e-7f);
}

static inline float vx_g_smith(float ndotv, float ndotl, float alpha) {
    float k = 0.5f * alpha;
    float gv = ndotv / (ndotv * (1.0f - k) + k + 1e-6f);
    float gl = ndotl / (ndotl * (1.0f - k) + k + 1e-6f);
    return gv * gl;
}

static F3 vx_eval_direct_lights(const VxPtScene *sc, F3 p, F3 n, F3 v,
                                F3 albedo, float metallic, float alpha, float clearcoat, float sheen, VxRng *rng) {
    F3 acc = f3(0, 0, 0);
    F3 f0 = f3_lerp(f3(0.04f, 0.04f, 0.04f), albedo, metallic);
    float ndotv = fmaxf(f3_dot(n, v), 1e-4f);

    for (int li = 0; li < sc->n_lights; ++li) {
        const VxLight *L = &sc->lights[li];
        F3 ldir;
        float dist = 1e20f;
        F3 Li = f3(L->color[0] * L->power, L->color[1] * L->power, L->color[2] * L->power);

        if (L->type == VX_LIGHT_SUN) {
            F3 base_d = f3_norm(f3((float)(L->pos.x - L->target.x), (float)(L->pos.y - L->target.y), (float)(L->pos.z - L->target.z)));
            /* Soft solar disk jitter */
            F3 t, b; vx_make_onb(base_d, &t, &b);
            float r = 0.025f * sqrtf(vx_rng_f32(rng)), ang = 2.0f * (float)M_PI * vx_rng_f32(rng);
            ldir = f3_norm(f3_add(base_d, f3_add(f3_mul(t, cosf(ang)*r), f3_mul(b, sinf(ang)*r))));
        } else {
            F3 lp = f3((float)L->pos.x, (float)L->pos.y, (float)L->pos.z);
            if (L->type == VX_LIGHT_AREA && L->size > 1e-4f) {
                F3 ln = f3_norm(f3((float)(L->target.x - L->pos.x), (float)(L->target.y - L->pos.y), (float)(L->target.z - L->pos.z)));
                F3 lt, lb; vx_make_onb(ln, &lt, &lb);
                float u = (vx_rng_f32(rng) - 0.5f) * L->size;
                float w = (vx_rng_f32(rng) - 0.5f) * L->size;
                lp = f3_add(lp, f3_add(f3_mul(lt, u), f3_mul(lb, w)));
            }
            F3 diff = f3_sub(lp, p);
            float d2 = fmaxf(f3_dot(diff, diff), 1e-4f);
            dist = sqrtf(d2);
            ldir = f3_mul(diff, 1.0f / dist);
            float atten = 1.0f / (4.0f * (float)M_PI * d2);
            if (L->type == VX_LIGHT_SPOT) {
                F3 sd = f3_norm(f3((float)(L->target.x - L->pos.x), (float)(L->target.y - L->pos.y), (float)(L->target.z - L->pos.z)));
                float ca = f3_dot(f3_mul(ldir, -1.0f), sd);
                float cutoff = cosf(L->spot_deg * ((float)M_PI / 360.0f));
                if (ca < cutoff) continue;
                atten *= powf((ca - cutoff) / fmaxf(1.0f - cutoff, 1e-4f), 1.5f);
            }
            Li = f3_mul(Li, atten);
        }

        float ndotl = f3_dot(n, ldir);
        if (ndotl <= 0.0f) continue;

        VxHit sh;
        if (vx_bvh_intersect(sc, f3_add(p, f3_mul(n, 1e-4f)), ldir, 1e-4f, dist - 2e-4f, &sh, 1))
            continue;

        F3 h = f3_norm(f3_add(v, ldir));
        float ndoth = fmaxf(f3_dot(n, h), 0.0f);
        float vdoth = fmaxf(f3_dot(v, h), 0.0f);

        F3 F = vx_schlick3(vdoth, f0);
        float D = vx_d_ggx(ndoth, alpha);
        float G = vx_g_smith(ndotv, ndotl, alpha);
        F3 spec = f3_mul(F, (D * G) / fmaxf(4.0f * ndotv * ndotl, 1e-5f));
        F3 kd = f3_mul(f3(1.0f - F.x, 1.0f - F.y, 1.0f - F.z), 1.0f - metallic);
        F3 diff = f3_mul(f3_mulv(kd, albedo), 1.0f / (float)M_PI);

        if (clearcoat > 0.01f) {
            float Fc = vx_schlick(vdoth, 0.04f) * clearcoat;
            float Dc = vx_d_ggx(ndoth, 0.03f);
            float Gc = vx_g_smith(ndotv, ndotl, 0.03f);
            float cs = (Fc * Dc * Gc) / fmaxf(4.0f * ndotv * ndotl, 1e-5f);
            spec = f3_add(spec, f3(cs, cs, cs));
        }
        if (sheen > 0.01f) {
            /* Estevez-Kulla Charlie Microfacet Grazing Sheen Lobe */
            float sin_th = sqrtf(fmaxf(0.0f, 1.0f - ndoth * ndoth));
            float inv_a = 1.0f / fmaxf(alpha, 0.07f);
            float D_ch = ((2.0f + inv_a) * powf(sin_th, inv_a)) / (2.0f * (float)M_PI);
            float G_ch = 1.0f / fmaxf(4.0f * (ndotl + ndotv - ndotl * ndotv), 0.12f);
            F3 sh_col = f3_lerp(f3(1.0f, 1.0f, 1.0f), albedo, 0.35f);
            spec = f3_add(spec, f3_mul(sh_col, sheen * (1.0f - metallic) * D_ch * G_ch));
        }
        F3 brdf = f3_add(diff, spec);
        acc = f3_add(acc, f3_mul(f3_mulv(brdf, Li), ndotl));
    }
    return acc;
}

static F3 vx_trace_ray(const VxPtScene *sc, F3 ro, F3 rd, VxRng *rng,
                       F3 *first_albedo, F3 *first_normal, float *first_depth) {
    F3 radiance = f3(0, 0, 0);
    F3 throughput = f3(1, 1, 1);

    for (int bounce = 0; bounce < sc->cfg.bounces; ++bounce) {
        VxHit hit;
        if (!vx_bvh_intersect(sc, ro, rd, 1e-4f, 1e20f, &hit, 0)) {
            F3 sky = vx_eval_sky(sc, rd);
            if (bounce == 0) {
                /* Clean dark studio backdrop gradient on primary rays unless custom sky requested */
                if (!sc->cfg.has_sky) {
                    float g = clampf(0.5f + 0.5f * rd.z, 0.0f, 1.0f);
                    sky = f3_lerp(f3(0.014f, 0.020f, 0.034f), f3(0.038f, 0.058f, 0.095f), g);
                }
                *first_albedo = f3(1, 1, 1);
                *first_normal = f3(0, 0, 1);
                *first_depth = 1e6f;
            }
            radiance = f3_add(radiance, f3_mulv(throughput, sky));
            break;
        }

        VxMat mat;
        if (hit.part_id < 0) {
            vx_mat_default(&mat);
            /* Subtle dark studio floor with soft reflection */
            mat.rgba[0] = 0.055f; mat.rgba[1] = 0.068f; mat.rgba[2] = 0.095f;
            mat.metallic = 0.12f; mat.roughness = 0.32f;
        } else {
            mat = sc->parts[hit.part_id].mat;
        }

        float rough = clampf(mat.roughness, 0.03f, 1.0f);
        F3 albedo = vx_eval_surface_shader(&mat, hit.p, hit.ns, &rough);
        float alpha = fmaxf(rough * rough, 0.0015f);
        F3 v = f3_mul(rd, -1.0f);
        int front_face = f3_dot(hit.ng, rd) < 0.0f;
        F3 n = front_face ? hit.ns : f3_mul(hit.ns, -1.0f);
        if (f3_dot(n, v) < 0.0f) n = front_face ? hit.ng : f3_mul(hit.ng, -1.0f);

        if (bounce == 0) {
            *first_albedo = (mat.transmission > 0.5f || mat.metallic > 0.85f)
                ? f3_max(albedo, f3(0.25f, 0.25f, 0.25f))
                : f3_max(albedo, f3(0.06f, 0.06f, 0.06f));
            *first_normal = n;
            *first_depth = hit.t;
        }

        if (mat.emission > 0.0f) {
            radiance = f3_add(radiance, f3_mulv(throughput, f3_mul(albedo, mat.emission)));
        }

        /* Dielectric Glass / Transmission lobe (with direct light specular highlight!) */
        if (mat.transmission > 0.05f) {
            F3 gl_spec = vx_eval_direct_lights(sc, hit.p, n, v, f3(0,0,0), 0.0f, fmaxf(alpha, 0.004f), 1.0f, 0.0f, rng);
            float gm = fmaxf(gl_spec.x, fmaxf(gl_spec.y, gl_spec.z));
            if (gm > 14.0f) gl_spec = f3_mul(gl_spec, 14.0f / gm);
            radiance = f3_add(radiance, f3_mulv(throughput, gl_spec));
        }
        if (mat.transmission > 0.05f && vx_rng_f32(rng) < mat.transmission) {
            float eta = front_face ? (1.0f / fmaxf(mat.ior, 1.01f)) : fmaxf(mat.ior, 1.01f);
            float cos_t = fminf(fmaxf(f3_dot(v, n), 0.0f), 1.0f);
            float sin2_t = eta * eta * (1.0f - cos_t * cos_t);
            float f0 = ((1.0f - mat.ior) / (1.0f + mat.ior)); f0 *= f0;
            float F = vx_schlick(cos_t, f0);
            F3 h = (rough > 0.04f) ? vx_sample_ggx_half(n, alpha, rng) : n;
            if (sin2_t > 1.0f || vx_rng_f32(rng) < F) {
                rd = f3_norm(f3_sub(rd, f3_mul(h, 2.0f * f3_dot(rd, h))));
                ro = f3_add(hit.p, f3_mul(n, 2e-4f));
            } else {
                float cos_t2 = sqrtf(fmaxf(0.0f, 1.0f - sin2_t));
                rd = f3_norm(f3_add(f3_mul(rd, eta), f3_mul(h, eta * cos_t - cos_t2)));
                ro = f3_sub(hit.p, f3_mul(n, 2e-4f));
                throughput = f3_mulv(throughput, albedo);
            }
            continue;
        }

        /* Direct lighting (Next-Event Estimation) with firefly clamp */
        F3 direct = vx_eval_direct_lights(sc, hit.p, n, v, albedo, mat.metallic, alpha, mat.clearcoat, mat.sheen, rng);
        float d_max = fmaxf(direct.x, fmaxf(direct.y, direct.z));
        if (d_max > 12.0f) direct = f3_mul(direct, 12.0f / d_max);
        radiance = f3_add(radiance, f3_mulv(throughput, direct));

        /* Indirect BSDF bounce sampling (Specular GGX vs Cosine Diffuse) */
        float ndotv = fmaxf(f3_dot(n, v), 1e-4f);
        float spec_prob = clampf(0.15f + 0.75f * mat.metallic + 0.25f * mat.clearcoat, 0.15f, 0.92f);
        if (vx_rng_f32(rng) < spec_prob) {
            F3 h = vx_sample_ggx_half(n, alpha, rng);
            F3 l = f3_norm(f3_sub(f3_mul(h, 2.0f * f3_dot(v, h)), v));
            float ndotl = f3_dot(n, l);
            if (ndotl <= 0.0f) break;
            float ndoth = fmaxf(f3_dot(n, h), 1e-4f);
            float vdoth = fmaxf(f3_dot(v, h), 1e-4f);
            F3 f0 = f3_lerp(f3(0.04f, 0.04f, 0.04f), albedo, mat.metallic);
            F3 F = vx_schlick3(vdoth, f0);
            float G = vx_g_smith(ndotv, ndotl, alpha);
            F3 weight = f3_mul(F, (G * vdoth) / fmaxf(ndotv * ndoth * spec_prob, 1e-4f));
            throughput = f3_mulv(throughput, weight);
            ro = f3_add(hit.p, f3_mul(n, 1.5e-4f));
            rd = l;
        } else {
            F3 l = vx_sample_cosine_hemi(n, rng);
            F3 kd = f3_mul(albedo, (1.0f - mat.metallic) / (1.0f - spec_prob));
            throughput = f3_mulv(throughput, kd);
            ro = f3_add(hit.p, f3_mul(n, 1.5e-4f));
            rd = l;
        }

        /* Russian Roulette after bounce 2 */
        if (bounce >= 2) {
            float p_surv = clampf(fmaxf(throughput.x, fmaxf(throughput.y, throughput.z)), 0.05f, 0.95f);
            if (vx_rng_f32(rng) > p_surv) break;
            throughput = f3_mul(throughput, 1.0f / p_surv);
        }
    }
    return radiance;
}

/* ============================================================================
 * MULTI-THREADED TILE DISPATCHER + A-TROUS DENOISER + AgX / ACES TONE MAPPER
 * ============================================================================ */
typedef struct {
    const VxPtScene *sc;
    F3 cam_eye, cam_u, cam_v, cam_w;
    float tan_half_fov, aspect, aperture, focus_dist;
    F3 *hdr, *albedo, *normal;
    float *depth;
    int next_row;
    pthread_mutex_t mtx;
} VxPtJob;

static void *vx_pt_worker(void *arg) {
    VxPtJob *job = (VxPtJob*)arg;
    const int W = job->sc->cfg.width, H = job->sc->cfg.height;
    const int spp = job->sc->cfg.spp;
    for (;;) {
        int y0;
        pthread_mutex_lock(&job->mtx);
        y0 = job->next_row;
        job->next_row += 8;
        pthread_mutex_unlock(&job->mtx);
        if (y0 >= H) break;
        int y1 = (y0 + 8 < H) ? (y0 + 8) : H;

        for (int y = y0; y < y1; ++y) {
            for (int x = 0; x < W; ++x) {
                int idx = y * W + x;
                VxRng rng;
                vx_rng_seed(&rng, (uint64_t)(idx + 1) * 0x9E3779B97F4A7C15ULL, (uint64_t)(y * 131 + x + 7));
                F3 col_acc = f3(0, 0, 0), alb_acc = f3(0, 0, 0), nrm_acc = f3(0, 0, 0);
                float dep_acc = 0.0f;

                int sx_n = (int)sqrtf((float)spp);
                if (sx_n < 1) sx_n = 1;
                for (int s = 0; s < spp; ++s) {
                    float jx, jy;
                    if (s < sx_n * sx_n) {
                        jx = ((s % sx_n) + vx_rng_f32(&rng)) / (float)sx_n;
                        jy = ((s / sx_n) + vx_rng_f32(&rng)) / (float)sx_n;
                    } else {
                        jx = vx_rng_f32(&rng);
                        jy = vx_rng_f32(&rng);
                    }
                    float ndc_x = (2.0f * ((x + jx) / (float)W) - 1.0f) * job->aspect * job->tan_half_fov;
                    float ndc_y = (1.0f - 2.0f * ((y + jy) / (float)H)) * job->tan_half_fov;
                    F3 rd = f3_norm(f3_add(job->cam_w, f3_add(f3_mul(job->cam_u, ndc_x), f3_mul(job->cam_v, ndc_y))));
                    F3 ro = job->cam_eye;

                    if (job->aperture > 1e-5f) {
                        F3 fp = f3_add(ro, f3_mul(rd, job->focus_dist));
                        float r = job->aperture * sqrtf(vx_rng_f32(&rng));
                        float th = 2.0f * (float)M_PI * vx_rng_f32(&rng);
                        ro = f3_add(ro, f3_add(f3_mul(job->cam_u, r*cosf(th)), f3_mul(job->cam_v, r*sinf(th))));
                        rd = f3_norm(f3_sub(fp, ro));
                    }

                    F3 fa = f3(1,1,1), fn = f3(0,0,1); float fd = 1e6f;
                    F3 c = vx_trace_ray(job->sc, ro, rd, &rng, &fa, &fn, &fd);
                    col_acc = f3_add(col_acc, c);
                    alb_acc = f3_add(alb_acc, fa);
                    nrm_acc = f3_add(nrm_acc, fn);
                    dep_acc += fd;
                }
                float inv = 1.0f / (float)spp;
                job->hdr[idx] = f3_mul(col_acc, inv);
                job->albedo[idx] = f3_mul(alb_acc, inv);
                job->normal[idx] = f3_norm(f3_mul(nrm_acc, inv));
                job->depth[idx] = dep_acc * inv;
            }
        }
    }
    return NULL;
}

static void vx_atrous_denoise(F3 *hdr, const F3 *alb, const F3 *nrm, const float *dep, int W, int H) {
    size_t N = (size_t)W * H;
    F3 *irr = (F3*)malloc(N * sizeof(F3));
    F3 *tmp = (F3*)malloc(N * sizeof(F3));
    for (size_t i = 0; i < N; ++i) {
        if (dep[i] > 1e5f) { irr[i] = hdr[i]; continue; }
        irr[i] = f3(hdr[i].x / fmaxf(alb[i].x, 0.04f),
                    hdr[i].y / fmaxf(alb[i].y, 0.04f),
                    hdr[i].z / fmaxf(alb[i].z, 0.04f));
    }
    const float kw[5] = {1.0f/16.0f, 4.0f/16.0f, 6.0f/16.0f, 4.0f/16.0f, 1.0f/16.0f};
    for (int pass = 0; pass < 3; ++pass) {
        int step = 1 << pass;
        for (int y = 0; y < H; ++y) {
            for (int x = 0; x < W; ++x) {
                int i = y * W + x;
                if (dep[i] > 1e5f) { tmp[i] = irr[i]; continue; }
                F3 c0 = irr[i], n0 = nrm[i];
                float d0 = dep[i];
                float lum0 = 0.2126f*c0.x + 0.7152f*c0.y + 0.0722f*c0.z;
                F3 sum = f3(0, 0, 0);
                float wsum = 0.0f;
                for (int ky = -2; ky <= 2; ++ky) {
                    int ny = y + ky * step;
                    if (ny < 0 || ny >= H) continue;
                    for (int kx = -2; kx <= 2; ++kx) {
                        int nx = x + kx * step;
                        if (nx < 0 || nx >= W) continue;
                        int j = ny * W + nx;
                        if (dep[j] > 1e5f) continue;
                        float wn = powf(fmaxf(0.0f, f3_dot(n0, nrm[j])), 28.0f);
                        float wd = expf(-fabsf(d0 - dep[j]) / fmaxf(0.06f * d0, 1e-3f));
                        float lum1 = 0.2126f*irr[j].x + 0.7152f*irr[j].y + 0.0722f*irr[j].z;
                        float wl = expf(-fabsf(lum0 - lum1) / (1.4f + 0.35f * lum0));
                        float w = kw[kx + 2] * kw[ky + 2] * wn * wd * wl;
                        sum = f3_add(sum, f3_mul(irr[j], w));
                        wsum += w;
                    }
                }
                tmp[i] = (wsum > 1e-6f) ? f3_mul(sum, 1.0f / wsum) : c0;
            }
        }
        memcpy(irr, tmp, N * sizeof(F3));
    }
    for (size_t i = 0; i < N; ++i) {
        if (dep[i] > 1e5f) hdr[i] = irr[i];
        else hdr[i] = f3(irr[i].x * fmaxf(alb[i].x, 0.04f),
                         irr[i].y * fmaxf(alb[i].y, 0.04f),
                         irr[i].z * fmaxf(alb[i].z, 0.04f));
    }
    free(tmp); free(irr);
}

/* Troy Sobotka AgX & Narkowicz ACES Tone Mappers -> Linear [0,1] -> sRGB */
static inline float lin_to_srgb_f(float c) {
    c = clampf(c, 0.0f, 1.0f);
    return (c <= 0.0031308f) ? (12.92f * c) : (1.055f * powf(c, 1.0f / 2.4f) - 0.055f);
}

static inline F3 vx_tonemap_aces(F3 x) {
    const float a = 2.51f, b = 0.03f, c = 2.43f, d = 0.59f, e = 0.14f;
    return f3(
        clampf((x.x*(a*x.x+b))/(x.x*(c*x.x+d)+e), 0.0f, 1.0f),
        clampf((x.y*(a*x.y+b))/(x.y*(c*x.y+d)+e), 0.0f, 1.0f),
        clampf((x.z*(a*x.z+b))/(x.z*(c*x.z+d)+e), 0.0f, 1.0f)
    );
}

static inline float vx_agx_curve(float x) {
    float x2 = x * x, x4 = x2 * x2;
    return 15.5f*x4*x2 - 40.14f*x4*x + 31.96f*x4 - 6.868f*x2*x + 0.4298f*x2 + 0.1191f*x - 0.00232f;
}

static inline F3 vx_tonemap_agx(F3 c) {
    /* AgX inset transform (chroma-preserving highlight compression) */
    F3 v = f3(
        0.84247906f*c.x + 0.0784336f*c.y + 0.07922375f*c.z,
        0.04232824f*c.x + 0.87846864f*c.y + 0.07916613f*c.z,
        0.04237565f*c.x + 0.0784336f*c.y + 0.87914297f*c.z
    );
    const float min_ev = -12.47393f, max_ev = 4.026069f;
    v.x = vx_agx_curve(clampf((log2f(fmaxf(v.x, 1e-6f)) - min_ev) / (max_ev - min_ev), 0.0f, 1.0f));
    v.y = vx_agx_curve(clampf((log2f(fmaxf(v.y, 1e-6f)) - min_ev) / (max_ev - min_ev), 0.0f, 1.0f));
    v.z = vx_agx_curve(clampf((log2f(fmaxf(v.z, 1e-6f)) - min_ev) / (max_ev - min_ev), 0.0f, 1.0f));
    /* AgX outset + punchy sRGB convert (returns sRGB-ready [0,1]) */
    F3 o = f3(
         1.1968790f*v.x - 0.09802088f*v.y - 0.09902975f*v.z,
        -0.05289685f*v.x + 1.1519031f*v.y - 0.09896118f*v.z,
        -0.05297163f*v.x - 0.09804345f*v.y + 1.1510736f*v.z
    );
    return f3(clampf(o.x, 0.0f, 1.0f), clampf(o.y, 0.0f, 1.0f), clampf(o.z, 0.0f, 1.0f));
}

static int vx_write_png_rgb(const char *path, const uint8_t *rgb, int W, int H) {
    size_t row_raw = 1 + (size_t)W * 3;
    size_t raw_tot = row_raw * (size_t)H;
    size_t n_blks = (raw_tot + 65534) / 65535;
    size_t idat_len = 2 + raw_tot + n_blks * 5 + 4;
    uint8_t *idat = (uint8_t*)malloc(idat_len);
    uint8_t *scan = (uint8_t*)malloc(raw_tot);
    if (!idat || !scan) { free(idat); free(scan); return -1; }

    for (int y = 0; y < H; ++y) {
        scan[y * row_raw] = 0;
        memcpy(&scan[y * row_raw + 1], &rgb[(size_t)y * W * 3], (size_t)W * 3);
    }
    uint32_t s1 = 1, s2 = 0;
    size_t pos_a = 0;
    while (pos_a < raw_tot) {
        size_t chunk_a = (raw_tot - pos_a > 5552) ? 5552 : (raw_tot - pos_a);
        for (size_t i = 0; i < chunk_a; ++i) { s1 += scan[pos_a + i]; s2 += s1; }
        s1 %= 65521u; s2 %= 65521u;
        pos_a += chunk_a;
    }
    size_t wp = 0, rem = raw_tot, rp = 0;
    idat[wp++] = 0x78; idat[wp++] = 0x01;
    while (rem > 0) {
        uint16_t bl = (rem > 65535) ? 65535 : (uint16_t)rem;
        uint16_t nbl = ~bl;
        idat[wp++] = (rem <= 65535) ? 0x01 : 0x00;
        idat[wp++] = (uint8_t)(bl & 0xFF); idat[wp++] = (uint8_t)(bl >> 8);
        idat[wp++] = (uint8_t)(nbl & 0xFF); idat[wp++] = (uint8_t)(nbl >> 8);
        memcpy(&idat[wp], &scan[rp], bl);
        wp += bl; rp += bl; rem -= bl;
    }
    uint32_t adler = (s2 << 16) | s1;
    idat[wp++] = (uint8_t)(adler >> 24); idat[wp++] = (uint8_t)(adler >> 16);
    idat[wp++] = (uint8_t)(adler >> 8);  idat[wp++] = (uint8_t)adler;

    FILE *f = fopen(path, "wb");
    if (!f) { free(scan); free(idat); return -1; }
    const uint8_t sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    fwrite(sig, 1, 8, f);
    uint8_t ihdr[13] = {
        (uint8_t)(W>>24), (uint8_t)(W>>16), (uint8_t)(W>>8), (uint8_t)W,
        (uint8_t)(H>>24), (uint8_t)(H>>16), (uint8_t)(H>>8), (uint8_t)H,
        8, 2, 0, 0, 0
    };
    png_write_chunk(f, "IHDR", ihdr, 13);
    png_write_chunk(f, "IDAT", idat, (uint32_t)wp);
    png_write_chunk(f, "IEND", NULL, 0);
    fclose(f);
    free(scan); free(idat);
    return 0;
}

static int vx_render_pathtraced_frame(const VxPart *parts, int n_parts,
                                      const VxLight *user_lights, int n_user_lights,
                                      const VxCamera *user_cam, const VxRenderCfg *cfg,
                                      uint8_t *out_rgb) {
    VxPtScene sc;
    memset(&sc, 0, sizeof(sc));
    sc.parts = parts;
    sc.n_parts = n_parts;
    sc.cfg = *cfg;

    size_t tot_f = 0;
    for (int p = 0; p < n_parts; ++p) if (!parts[p].is_helper) tot_f += parts[p].mesh.f_cnt;
    sc.tris = (VxTri*)malloc((tot_f + 1) * sizeof(VxTri));
    sc.scene_min = f3(1e30f, 1e30f, 1e30f);
    sc.scene_max = f3(-1e30f, -1e30f, -1e30f);

    uint32_t tw = 0;
    for (int p = 0; p < n_parts; ++p) {
        if (parts[p].is_helper) continue;
        const Mesh *m = &parts[p].mesh;
        for (size_t i = 0; i < m->f_cnt; ++i) {
            uint32_t i0 = m->tris[i*3], i1 = m->tris[i*3+1], i2 = m->tris[i*3+2];
            F3 p0 = f3((float)m->pos[i0].x, (float)m->pos[i0].y, (float)m->pos[i0].z);
            F3 p1 = f3((float)m->pos[i1].x, (float)m->pos[i1].y, (float)m->pos[i1].z);
            F3 p2 = f3((float)m->pos[i2].x, (float)m->pos[i2].y, (float)m->pos[i2].z);
            VxTri *tr = &sc.tris[tw++];
            tr->p0 = p0;
            tr->e1 = f3_sub(p1, p0);
            tr->e2 = f3_sub(p2, p0);
            tr->n0 = f3((float)m->nrm[i0].x, (float)m->nrm[i0].y, (float)m->nrm[i0].z);
            tr->n1 = f3((float)m->nrm[i1].x, (float)m->nrm[i1].y, (float)m->nrm[i1].z);
            tr->n2 = f3((float)m->nrm[i2].x, (float)m->nrm[i2].y, (float)m->nrm[i2].z);
            tr->bmin = f3_min(p0, f3_min(p1, p2));
            tr->bmax = f3_max(p0, f3_max(p1, p2));
            tr->c = f3_mul(f3_add(p0, f3_add(p1, p2)), 1.0f / 3.0f);
            tr->part_id = (uint32_t)p;
            sc.scene_min = f3_min(sc.scene_min, tr->bmin);
            sc.scene_max = f3_max(sc.scene_max, tr->bmax);
        }
    }
    sc.n_tris = tw;
    if (tw == 0) { sc.scene_min = f3(-1,-1,-1); sc.scene_max = f3(1,1,1); }
    sc.ground_z = sc.scene_min.z - 1e-4f;

    if (tw > 0) {
        uint32_t cap = tw * 2 + 4;
        sc.nodes = (VxBvhNode*)malloc(cap * sizeof(VxBvhNode));
        sc.nodes[0].bmin = sc.scene_min;
        sc.nodes[0].bmax = sc.scene_max;
        sc.nodes[0].left_or_first = 0;
        sc.nodes[0].count = tw;
        sc.n_nodes = 1;
        vx_bvh_subdivide(sc.nodes, &sc.n_nodes, cap, sc.tris, 0);
    }

    F3 ctr = f3_mul(f3_add(sc.scene_min, sc.scene_max), 0.5f);
    float diag = fmaxf(f3_len(f3_sub(sc.scene_max, sc.scene_min)), 0.5f);

    /* Auto-provision balanced 3-point softbox studio rig when user declared no explicit lights */
    VxLight auto_lights[3];
    if (n_user_lights > 0) {
        sc.lights = user_lights;
        sc.n_lights = n_user_lights;
    } else {
        float d = diag * 1.9f;
        float pwr = d * d * 22.0f;
        memset(auto_lights, 0, sizeof(auto_lights));
        auto_lights[0].type = VX_LIGHT_AREA;
        auto_lights[0].pos = v3(ctr.x - d*0.75, ctr.y - d*0.95, ctr.z + d*1.15);
        auto_lights[0].target = v3(ctr.x, ctr.y, ctr.z);
        auto_lights[0].color[0] = 1.0f; auto_lights[0].color[1] = 0.97f; auto_lights[0].color[2] = 0.93f;
        auto_lights[0].power = pwr; auto_lights[0].size = diag * 0.65f;

        auto_lights[1].type = VX_LIGHT_AREA;
        auto_lights[1].pos = v3(ctr.x + d*1.05, ctr.y - d*0.45, ctr.z + d*0.55);
        auto_lights[1].target = v3(ctr.x, ctr.y, ctr.z);
        auto_lights[1].color[0] = 0.68f; auto_lights[1].color[1] = 0.84f; auto_lights[1].color[2] = 1.0f;
        auto_lights[1].power = pwr * 0.42f; auto_lights[1].size = diag * 0.85f;

        auto_lights[2].type = VX_LIGHT_AREA;
        auto_lights[2].pos = v3(ctr.x + d*0.20, ctr.y + d*1.10, ctr.z + d*0.75);
        auto_lights[2].target = v3(ctr.x, ctr.y, ctr.z);
        auto_lights[2].color[0] = 0.40f; auto_lights[2].color[1] = 0.88f; auto_lights[2].color[2] = 0.98f;
        auto_lights[2].power = pwr * 0.35f; auto_lights[2].size = diag * 0.55f;
        sc.lights = auto_lights;
        sc.n_lights = 3;
    }

    F3 eye, target;
    float fov_deg = 34.0f, aperture = 0.0f, focus_dist = 1.0f;
    if (user_cam && user_cam->explicit_cam) {
        eye = f3((float)user_cam->eye.x, (float)user_cam->eye.y, (float)user_cam->eye.z);
        target = f3((float)user_cam->target.x, (float)user_cam->target.y, (float)user_cam->target.z);
        fov_deg = (float)user_cam->fov_deg;
        aperture = (float)user_cam->aperture;
        focus_dist = user_cam->focus_dist > 1e-4 ? (float)user_cam->focus_dist : f3_len(f3_sub(target, eye));
    } else {
        target = ctr;
        eye = f3(ctr.x + diag * 1.15f, ctr.y - diag * 1.38f, ctr.z + diag * 0.92f);
        focus_dist = f3_len(f3_sub(target, eye));
    }

    F3 cam_w = f3_norm(f3_sub(target, eye));
    F3 up = (fabsf(cam_w.z) > 0.995f) ? f3(0.0f, 1.0f, 0.0f) : f3(0.0f, 0.0f, 1.0f);
    F3 cam_u = f3_norm(f3_cross(cam_w, up));
    F3 cam_v = f3_cross(cam_u, cam_w);

    int W = cfg->width, H = cfg->height;
    size_t N = (size_t)W * H;
    F3 *hdr = (F3*)malloc(N * sizeof(F3));
    F3 *alb = (F3*)malloc(N * sizeof(F3));
    F3 *nrm = (F3*)malloc(N * sizeof(F3));
    float *dep = (float*)malloc(N * sizeof(float));

    VxPtJob job;
    job.sc = &sc;
    job.cam_eye = eye; job.cam_u = cam_u; job.cam_v = cam_v; job.cam_w = cam_w;
    job.tan_half_fov = tanf(fov_deg * ((float)M_PI / 360.0f));
    job.aspect = (float)W / (float)H;
    job.aperture = aperture;
    job.focus_dist = focus_dist;
    job.hdr = hdr; job.albedo = alb; job.normal = nrm; job.depth = dep;
    job.next_row = 0;
    pthread_mutex_init(&job.mtx, NULL);

    long ncpu = vx_cpu_count();
    int nth = (ncpu > 1) ? ((ncpu > 16) ? 16 : (int)ncpu) : 1;
    if (W * H * cfg->spp < 60000) nth = 1;
    pthread_t tids[16];
    for (int t = 0; t < nth - 1; ++t) pthread_create(&tids[t], NULL, vx_pt_worker, &job);
    vx_pt_worker(&job);
    for (int t = 0; t < nth - 1; ++t) pthread_join(tids[t], NULL);
    pthread_mutex_destroy(&job.mtx);

    if (cfg->denoise) vx_atrous_denoise(hdr, alb, nrm, dep, W, H);

    /* Optional soft bloom */
    if (cfg->bloom > 1e-4) {
        F3 *bl = (F3*)calloc(N, sizeof(F3));
        float bstr = (float)cfg->bloom;
        for (int y = 2; y < H - 2; ++y) {
            for (int x = 2; x < W - 2; ++x) {
                F3 c = hdr[y*W + x];
                float lum = 0.2126f*c.x + 0.7152f*c.y + 0.0722f*c.z;
                if (lum > 1.15f) {
                    F3 glow = f3_mul(c, (lum - 1.15f) / lum * 0.04f * bstr);
                    for (int dy = -2; dy <= 2; ++dy)
                        for (int dx = -2; dx <= 2; ++dx)
                            bl[(y+dy)*W + (x+dx)] = f3_add(bl[(y+dy)*W + (x+dx)], glow);
                }
            }
        }
        for (size_t i = 0; i < N; ++i) hdr[i] = f3_add(hdr[i], bl[i]);
        free(bl);
    }

    float exp_mul = (cfg->exposure > 1e-4) ? (float)cfg->exposure : 1.0f;
    float vig_str = (float)clampd(cfg->vignette, 0.0, 1.5);
    float ca_str  = (float)clampd(cfg->ca, 0.0, 0.05);
    for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
            size_t i = (size_t)y * W + x;
            float nx = ((x + 0.5f) / (float)W) * 2.0f - 1.0f;
            float ny = ((y + 0.5f) / (float)H) * 2.0f - 1.0f;
            F3 c = hdr[i];
            if (ca_str > 1e-5f) {
                int rx = (int)clampf(x + nx * ca_str * W, 0.0f, (float)(W - 1));
                int ry = (int)clampf(y + ny * ca_str * H, 0.0f, (float)(H - 1));
                int bx = (int)clampf(x - nx * ca_str * W, 0.0f, (float)(W - 1));
                int by = (int)clampf(y - ny * ca_str * H, 0.0f, (float)(H - 1));
                c.x = hdr[(size_t)ry * W + rx].x;
                c.z = hdr[(size_t)by * W + bx].z;
            }
            float vig = 1.0f;
            if (vig_str > 1e-5f) {
                float r2 = 0.5f * (nx * nx + ny * ny);
                float cs = fmaxf(0.15f, 1.0f - vig_str * 0.45f * r2);
                vig = cs * cs;
            }
            c = f3_mul(c, exp_mul * vig);
            F3 sr;
            if (cfg->tonemap == 0) {
                sr = vx_tonemap_agx(c);
            } else if (cfg->tonemap == 1) {
                F3 ac = vx_tonemap_aces(c);
                sr = f3(lin_to_srgb_f(ac.x), lin_to_srgb_f(ac.y), lin_to_srgb_f(ac.z));
            } else {
                sr = f3(lin_to_srgb_f(c.x), lin_to_srgb_f(c.y), lin_to_srgb_f(c.z));
            }
            out_rgb[i*3+0] = (uint8_t)clampf(sr.x * 255.0f + 0.5f, 0.0f, 255.0f);
            out_rgb[i*3+1] = (uint8_t)clampf(sr.y * 255.0f + 0.5f, 0.0f, 255.0f);
            out_rgb[i*3+2] = (uint8_t)clampf(sr.z * 255.0f + 0.5f, 0.0f, 255.0f);
        }
    }

    free(dep); free(nrm); free(alb); free(hdr);
    free(sc.nodes); free(sc.tris);
    return 0;
}

/* ============================================================================
 * PURE-C GIF89a LOOPING ANIMATION & YUV4MPEG2 (.Y4M) VIDEO STREAM ENCODERS
 * ============================================================================ */
typedef struct {
    FILE *fp;
    uint8_t block[255];
    int blen;
    uint32_t bit_buf;
    int bit_cnt;
} VxGifBitWriter;

static inline void vx_gif_put_bits(VxGifBitWriter *bw, uint32_t code, int nbits) {
    bw->bit_buf |= (code << bw->bit_cnt);
    bw->bit_cnt += nbits;
    while (bw->bit_cnt >= 8) {
        bw->block[bw->blen++] = (uint8_t)(bw->bit_buf & 0xFFu);
        bw->bit_buf >>= 8;
        bw->bit_cnt -= 8;
        if (bw->blen == 255) {
            fputc(255, bw->fp);
            fwrite(bw->block, 1, 255, bw->fp);
            bw->blen = 0;
        }
    }
}

static inline void vx_gif_flush_bits(VxGifBitWriter *bw) {
    if (bw->bit_cnt > 0) {
        bw->block[bw->blen++] = (uint8_t)(bw->bit_buf & 0xFFu);
        bw->bit_buf = 0; bw->bit_cnt = 0;
    }
    if (bw->blen > 0) {
        fputc(bw->blen, bw->fp);
        fwrite(bw->block, 1, (size_t)bw->blen, bw->fp);
        bw->blen = 0;
    }
    fputc(0, bw->fp); /* Block terminator */
}

static void vx_gif_build_palette(uint8_t pal[256][3]) {
    /* 0..215: 6x6x6 full-gamut sRGB cube */
    for (int i = 0; i < 216; ++i) {
        int r = (i / 36) % 6, g = (i / 6) % 6, b = i % 6;
        pal[i][0] = (uint8_t)(r * 51);
        pal[i][1] = (uint8_t)(g * 51);
        pal[i][2] = (uint8_t)(b * 51);
    }
    /* 216..239: 24-step smooth studio dark slate & neutral gradient ramp (eliminates dark background banding) */
    for (int k = 0; k < 24; ++k) {
        pal[216 + k][0] = (uint8_t)clampd(2.0 + k * 3.1, 0.0, 255.0);
        pal[216 + k][1] = (uint8_t)clampd(4.0 + k * 3.6, 0.0, 255.0);
        pal[216 + k][2] = (uint8_t)clampd(7.0 + k * 4.7, 0.0, 255.0);
    }
    /* 240..255: 16 precision metallic gold, copper, walnut & brushed steel midtones */
    static const uint8_t metals[16][3] = {
        {242,196, 78}, {214,162, 54}, {178,128, 38}, {136, 94, 26},
        {232,134, 88}, {192,102, 64}, {148, 74, 42}, {108, 56, 30},
        {218,224,232}, {184,192,204}, {150,158,170}, {118,126,138},
        { 92, 98,110}, { 72, 50, 32}, {112, 74, 44}, {250,226,142}
    };
    memcpy(&pal[240][0], metals, 48);
}

static FILE *vx_gif_open(const char *path, int W, int H) {
    FILE *f = fopen(path, "wb");
    if (!f) return NULL;
    fwrite("GIF89a", 1, 6, f);
    uint16_t w16 = (uint16_t)W, h16 = (uint16_t)H;
    fwrite(&w16, 2, 1, f); fwrite(&h16, 2, 1, f);
    uint8_t lsd[3] = {0xF7, 0, 0}; /* Global color table, 256 entries (2^(7+1)) */
    fwrite(lsd, 1, 3, f);
    uint8_t pal[256][3];
    vx_gif_build_palette(pal);
    fwrite(pal, 1, 768, f);
    /* Netscape 2.0 infinite loop extension */
    const uint8_t netscape[19] = {
        0x21, 0xFF, 0x0B, 'N','E','T','S','C','A','P','E','2','.','0',
        0x03, 0x01, 0x00, 0x00, 0x00
    };
    fwrite(netscape, 1, 19, f);
    return f;
}

static void vx_gif_write_frame(FILE *f, const uint8_t *rgb, int W, int H, int fps) {
    static const int bayer4[16] = {0,8,2,10, 12,4,14,6, 3,11,1,9, 15,7,13,5};
    static uint8_t *lut = NULL;
    if (!lut) {
        uint8_t pal[256][3];
        vx_gif_build_palette(pal);
        lut = (uint8_t*)malloc(32 * 32 * 32);
        for (int r = 0; r < 32; ++r) {
            int rv = (r * 255 + 15) / 31;
            for (int g = 0; g < 32; ++g) {
                int gv = (g * 255 + 15) / 31;
                for (int b = 0; b < 32; ++b) {
                    int bv = (b * 255 + 15) / 31;
                    int best = 0, best_d = 1 << 30;
                    for (int k = 0; k < 256; ++k) {
                        int dr = rv - pal[k][0], dg = gv - pal[k][1], db = bv - pal[k][2];
                        int dist = 3 * dr * dr + 4 * dg * dg + 2 * db * db;
                        if (dist < best_d) { best_d = dist; best = k; }
                    }
                    lut[(r << 10) | (g << 5) | b] = (uint8_t)best;
                }
            }
        }
    }

    uint16_t delay = (uint16_t)((100 + (fps > 0 ? fps / 2 : 12)) / (fps > 0 ? fps : 24));
    if (delay < 2) delay = 2;
    uint8_t gce[8] = {0x21, 0xF9, 0x04, 0x00, (uint8_t)(delay & 0xFF), (uint8_t)(delay >> 8), 0x00, 0x00};
    fwrite(gce, 1, 8, f);

    fputc(0x2C, f);
    uint16_t z = 0, w16 = (uint16_t)W, h16 = (uint16_t)H;
    fwrite(&z, 2, 1, f); fwrite(&z, 2, 1, f);
    fwrite(&w16, 2, 1, f); fwrite(&h16, 2, 1, f);
    fputc(0x00, f);

    /* Variable-width 9..12-bit GIF89a LZW dictionary encoder (4x-6x smaller GIF output) */
    fputc(0x08, f); /* LZW min code size = 8 */
    VxGifBitWriter bw = {f, {0}, 0, 0, 0};
    uint32_t *ht_key = (uint32_t*)malloc(8192 * sizeof(uint32_t));
    uint16_t *ht_val = (uint16_t*)malloc(8192 * sizeof(uint16_t));
    memset(ht_key, 0xFF, 8192 * sizeof(uint32_t));

    int code_bits = 9, next_code = 258;
    vx_gif_put_bits(&bw, 256, code_bits);

    int prefix = -1;
    for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
            int i = y * W + x;
            int r0 = rgb[i*3+0], g0 = rgb[i*3+1], b0 = rgb[i*3+2];
            int mx = r0 > g0 ? (r0 > b0 ? r0 : b0) : (g0 > b0 ? g0 : b0);
            int b4 = bayer4[((y & 3) << 2) | (x & 3)] - 8;
            int d = (mx < 84) ? (b4 / 3) : ((b4 * 5) / 4);
            int rq = (r0 + d); rq = rq < 0 ? 0 : (rq > 255 ? 255 : rq);
            int gq = (g0 + d); gq = gq < 0 ? 0 : (gq > 255 ? 255 : gq);
            int bq = (b0 + d); bq = bq < 0 ? 0 : (bq > 255 ? 255 : bq);
            int pix = lut[((rq >> 3) << 10) | ((gq >> 3) << 5) | (bq >> 3)];

            if (prefix < 0) { prefix = pix; continue; }
            uint32_t key = ((uint32_t)prefix << 8) | (uint32_t)pix;
            uint32_t slot = ((key * 2654435761u) >> 19) & 8191u;
            while (ht_key[slot] != UINT32_MAX && ht_key[slot] != key) slot = (slot + 1u) & 8191u;
            if (ht_key[slot] == key) {
                prefix = ht_val[slot];
            } else {
                vx_gif_put_bits(&bw, (uint32_t)prefix, code_bits);
                if (next_code < 4096) {
                    ht_key[slot] = key;
                    ht_val[slot] = (uint16_t)next_code;
                    if (next_code == (1 << code_bits) && code_bits < 12) code_bits++;
                    next_code++;
                } else {
                    vx_gif_put_bits(&bw, 256, code_bits);
                    memset(ht_key, 0xFF, 8192 * sizeof(uint32_t));
                    code_bits = 9;
                    next_code = 258;
                }
                prefix = pix;
            }
        }
    }
    if (prefix >= 0) vx_gif_put_bits(&bw, (uint32_t)prefix, code_bits);
    vx_gif_put_bits(&bw, 257, code_bits);
    vx_gif_flush_bits(&bw);
    free(ht_val); free(ht_key);
}

static inline void vx_gif_close(FILE *f) {
    if (!f) return;
    fputc(0x3B, f);
    fclose(f);
}

static FILE *vx_y4m_open(const char *path, int W, int H, int fps) {
    FILE *f = fopen(path, "wb");
    if (!f) return NULL;
    fprintf(f, "YUV4MPEG2 W%d H%d F%d:1 Ip A1:1 C420jpeg\n", W & ~1, H & ~1, fps > 0 ? fps : 24);
    return f;
}

static void vx_y4m_write_frame(FILE *f, const uint8_t *rgb, int W, int H) {
    int w2 = W & ~1, h2 = H & ~1;
    fprintf(f, "FRAME\n");
    uint8_t *Y = (uint8_t*)malloc((size_t)w2 * h2);
    uint8_t *U = (uint8_t*)malloc((size_t)(w2 / 2) * (h2 / 2));
    uint8_t *V = (uint8_t*)malloc((size_t)(w2 / 2) * (h2 / 2));
    for (int y = 0; y < h2; ++y) {
        for (int x = 0; x < w2; ++x) {
            const uint8_t *p = &rgb[(y * W + x) * 3];
            int yv = 16 + ((66 * p[0] + 129 * p[1] + 25 * p[2] + 128) >> 8);
            Y[y * w2 + x] = (uint8_t)(yv < 16 ? 16 : (yv > 235 ? 235 : yv));
        }
    }
    for (int y = 0; y < h2; y += 2) {
        for (int x = 0; x < w2; x += 2) {
            int r = 0, g = 0, b = 0;
            for (int dy = 0; dy < 2; ++dy)
                for (int dx = 0; dx < 2; ++dx) {
                    const uint8_t *p = &rgb[((y+dy)*W + (x+dx))*3];
                    r += p[0]; g += p[1]; b += p[2];
                }
            r >>= 2; g >>= 2; b >>= 2;
            int uv = 128 + ((-38 * r - 74 * g + 112 * b + 128) >> 8);
            int vv = 128 + ((112 * r - 94 * g - 18 * b + 128) >> 8);
            size_t ci = (size_t)(y / 2) * (w2 / 2) + (x / 2);
            U[ci] = (uint8_t)(uv < 16 ? 16 : (uv > 240 ? 240 : uv));
            V[ci] = (uint8_t)(vv < 16 ? 16 : (vv > 240 ? 240 : vv));
        }
    }
    fwrite(Y, 1, (size_t)w2 * h2, f);
    fwrite(U, 1, (size_t)(w2 / 2) * (h2 / 2), f);
    fwrite(V, 1, (size_t)(w2 / 2) * (h2 / 2), f);
    free(V); free(U); free(Y);
}

#endif /* VELTRIX_PT_H */
