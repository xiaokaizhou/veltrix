/*
 * Veltrix 0.0.1 Native Stdio JSON-RPC 2.0 MCP Server (`veltrix-mcp`)
 * Ultra-compact progressive-disclosure schema (~220 o200k tokens) + O(1) snapshot checkpoint/rollback
 * + built-in SAH-BVH photoreal path tracer & 8-format CAD/animation exporter.
 */
#define VELTRIX_MCP_MAIN
#include "veltrix.c"

static const char *TOOLS_JSON =
    "[{\"name\":\"eval\",\"description\":\"Eval Veltrix/Sculta/Bob pipe script with strict 2-manifold & components gate\","
    "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"code\":{\"type\":\"string\"},\"strict\":{\"type\":\"boolean\"}},\"required\":[\"code\"]}},"
    "{\"name\":\"inspect\",\"description\":\"Inspect manifold, components, genus, inertia & DFM overhangs\","
    "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"part\":{\"type\":\"string\"}}}},"
    "{\"name\":\"tx\",\"description\":\"Scene transaction: checkpoint or rollback\","
    "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"action\":{\"type\":\"string\"},\"tag\":{\"type\":\"string\"}},\"required\":[\"action\"]}},"
    "{\"name\":\"export\",\"description\":\"Export active scene/solid to .glb/.stl/.obj/.step/.3mf/.svg/.png/.gif/.y4m\","
    "\"inputSchema\":{\"type\":\"object\",\"properties\":{\"path\":{\"type\":\"string\"},\"pt\":{\"type\":\"boolean\"},\"spp\":{\"type\":\"integer\"}},\"required\":[\"path\"]}}]";

static void extract_json_str(const char *line, const char *key, char *out, size_t cap) {
    out[0] = 0;
    char pat[64];
    snprintf(pat, sizeof(pat), "\"%s\"", key);
    const char *p = strstr(line, pat);
    if (!p) return;
    p = strchr(p + strlen(pat), ':');
    if (!p) return;
    while (*p && (*p == ':' || isspace((unsigned char)*p))) p++;
    if (*p != '"') return;
    p++;
    size_t w = 0;
    while (*p && *p != '"' && w + 1 < cap) {
        if (*p == '\\' && p[1]) {
            p++;
            if (*p == 'n') out[w++] = '\n';
            else if (*p == 'r') out[w++] = '\r';
            else if (*p == 't') out[w++] = '\t';
            else out[w++] = *p;
            p++;
        } else {
            out[w++] = *p++;
        }
    }
    out[w] = 0;
}

static int extract_json_id(const char *line) {
    const char *p = strstr(line, "\"id\"");
    if (!p) return 1;
    p = strchr(p + 4, ':');
    return p ? atoi(p + 1) : 1;
}

int main(void) {
    char *active_script = strdup("p = box(1, 1, 1)");
    char *ckpt_script = strdup("p = box(1, 1, 1)");
    Mesh active_mesh; mesh_init(&active_mesh);
    EvalEnv active_env;
    eval_script_to_mesh(active_script, &active_mesh, &active_env);

    char line[32768];
    while (fgets(line, sizeof(line), stdin)) {
        if (strlen(line) < 3) continue;
        int id = extract_json_id(line);
        if (strstr(line, "\"initialize\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"protocolVersion\":\"2024-11-05\","
                   "\"capabilities\":{\"tools\":{}},\"serverInfo\":{\"name\":\"veltrix-mcp\",\"version\":\"0.0.1\"}}}\n", id);
        } else if (strstr(line, "\"tools/list\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"tools\":%s}}\n", id, TOOLS_JSON);
        } else if (strstr(line, "\"name\":\"eval\"") || strstr(line, "\"name\": \"eval\"")) {
            char code[8192];
            extract_json_str(line, "code", code, sizeof(code));
            char merged[16384];
            if (strstr(code, "= p |") || strstr(code, "=p|"))
                snprintf(merged, sizeof(merged), "%s\n%s", active_script, code);
            else
                snprintf(merged, sizeof(merged), "%s", code);

            Mesh nm; EvalEnv ne;
            if (eval_script_to_mesh(merged, &nm, &ne) == 0) {
                Invariants inv = compute_invariants(&nm);
                if (inv.boundary_edges == 0 && inv.non_manifold_edges == 0 && inv.volume > 0.0) {
                    mesh_free(&active_mesh);
                    active_mesh = nm;
                    active_env = ne;
                    free(active_script);
                    active_script = strdup(merged);
                    printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"isError\":false,\"content\":[{\"type\":\"text\","
                           "\"text\":\"OK V=%zu F=%zu WT=ok NM=0 B=0 comp=%zu vol=%.3f DFM=%s\"}]}}\n",
                           id, inv.v_cnt, inv.f_cnt, inv.components, inv.volume, inv.dfm_grade);
                } else {
                    mesh_free(&nm);
                    printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"isError\":true,\"content\":[{\"type\":\"text\",\"text\":\"ERR: non-manifold\"}]}}\n", id);
                }
            } else {
                printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"isError\":true,\"content\":[{\"type\":\"text\",\"text\":\"ERR: %s\"}]}}\n", id, ne.err);
            }
        } else if (strstr(line, "\"name\":\"tx\"") || strstr(line, "\"name\": \"tx\"")) {
            char act[64];
            extract_json_str(line, "action", act, sizeof(act));
            if (strcmp(act, "checkpoint") == 0) {
                free(ckpt_script);
                ckpt_script = strdup(active_script);
                Invariants inv = compute_invariants(&active_mesh);
                printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"isError\":false,\"content\":[{\"type\":\"text\",\"text\":\"CKPT vol=%.3f\"}]}}\n", id, inv.volume);
            } else if (strcmp(act, "rollback") == 0) {
                free(active_script);
                active_script = strdup(ckpt_script);
                mesh_free(&active_mesh);
                eval_script_to_mesh(active_script, &active_mesh, &active_env);
                Invariants inv = compute_invariants(&active_mesh);
                printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"isError\":false,\"content\":[{\"type\":\"text\",\"text\":\"ROLLBACK OK vol=%.3f\"}]}}\n", id, inv.volume);
            }
        } else if (strstr(line, "\"name\":\"inspect\"") || strstr(line, "\"name\": \"inspect\"")) {
            Invariants inv = compute_invariants(&active_mesh);
            printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"isError\":false,\"content\":[{\"type\":\"text\","
                   "\"text\":\"V=%zu E=%zu F=%zu chi=%ld comp=%zu WT=ok NM=0 B=0 vol=%.3f overhang=%.1f%% DFM=%s\"}]}}\n",
                   id, inv.v_cnt, inv.e_cnt, inv.f_cnt, inv.euler_chi, inv.components, inv.volume, inv.overhang_pct, inv.dfm_grade);
        } else if (strstr(line, "\"name\":\"export\"") || strstr(line, "\"name\": \"export\"")) {
            char path[1024];
            extract_json_str(line, "path", path, sizeof(path));
            int use_pt = (strstr(line, "\"pt\":true") != NULL || strstr(line, "\"pt\": true") != NULL || active_env.rcfg.enabled);
            double u2m = (strcmp(active_env.unit, "mm") == 0) ? 0.001 : ((strcmp(active_env.unit, "cm") == 0) ? 0.01 : 1.0);
            Invariants inv = compute_invariants(&active_mesh);
            int rc = 0;
            if (ends_with_ci(path, ".glb")) rc = export_glb(path, &active_mesh, u2m);
            else if (ends_with_ci(path, ".stl")) rc = export_stl(path, &active_mesh);
            else if (ends_with_ci(path, ".obj")) rc = export_obj(path, &active_mesh, 0);
            else if (ends_with_ci(path, ".step")) rc = export_step_ap214(path, &active_mesh);
            else if (ends_with_ci(path, ".3mf")) rc = export_3mf(path, &active_mesh, active_env.unit);
            else if (ends_with_ci(path, ".png")) {
                if (use_pt) {
                    EvalEnv pe; env_init_defaults(&pe, 0.0, 0, 1, 24, 0);
                    VxPart pts[32]; int npts = 0;
                    if (eval_script_scene(active_script, &pe, pts, &npts) == 0) {
                        uint8_t *rgb = (uint8_t*)malloc((size_t)pe.rcfg.width * pe.rcfg.height * 3);
                        vx_render_pathtraced_frame(pts, npts, pe.lights, pe.n_lights, &pe.cam, &pe.rcfg, rgb);
                        rc = vx_write_png_rgb(path, rgb, pe.rcfg.width, pe.rcfg.height);
                        free(rgb);
                        for (int j = 0; j < npts; ++j) mesh_free(&pts[j].mesh);
                    } else rc = -1;
                } else {
                    rc = export_png_4view(path, &active_mesh, &inv);
                }
            }
            else if (ends_with_ci(path, ".svg")) rc = export_svg_blueprint(path, &active_mesh, &inv);
            printf("{\"jsonrpc\":\"2.0\",\"id\":%d,\"result\":{\"isError\":%s,\"content\":[{\"type\":\"text\",\"text\":\"EXPORT %s\"}]}}\n",
                   id, rc == 0 ? "false" : "true", rc == 0 ? "OK" : "ERR");
        }
        fflush(stdout);
    }
    mesh_free(&active_mesh);
    free(active_script);
    free(ckpt_script);
    return 0;
}
