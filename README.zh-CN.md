<p align="center">
  <img src=".github/social-preview.png" alt="Veltrix v0.0.1" width="100%" />
</p>

<h1 align="center">Veltrix</h1>

<p align="center">
  轻量级混合双通道 3D 参数化建模引擎：自带形式化流形门禁、零依赖 C11 CLI / MCP Server 与单文件 WebGL 工作台。
</p>

<p align="center">
  <a href="README.md">English</a> · <strong>简体中文</strong>
</p>

<p align="center">
  <a href="#快速开始">快速开始</a> ·
  <a href="#releases-与-packages">Releases 与 Packages</a> ·
  <a href="#核心架构">核心架构</a> ·
  <a href="#基准实测">基准实测</a> ·
  <a href="studio/veltrix_studio.html">Web 工作台</a>
</p>

Veltrix（`v0.0.1`）结合 **Tier-1 精确解析 / 2.5D 多孔挤出** 与 **Tier-2 稀疏分块 Hermite SVD-QEF 对偶轮廓**，配套 **Rattle (`.rt`) + AnTT (`.antt`)** 形式化规约。

- **许可证**: `Apache-2.0`
- **极小体积**: 原生 CLI `100 KB`（Apple Silicon macOS）/ `134.5 KB`（Linux `x86_64` AVX2），峰值 RSS `4.62 MB`。
- **水密保证**: 26/26 同题评测通过 `boundary == 0`、`non_manifold == 0` 严格二流形门禁。
- **AI/Agent 友好**: 内置 `veltrix-mcp`（Schema `~210 tokens`）与 GBNF 约束解码语法。
- **零后端部署**: 直接用浏览器打开 `studio/veltrix_studio.html` 即可实时建模、检查并导出。

## 快速开始

### 1. 从源码编译（零依赖）

```bash
cd native
make
./veltrix version
```

### 2. 运行建模脚本并导出

```bash
./native/veltrix eval bench/tasks_26/track_b_csg_stress_8/plate100_batch.sculta \
  --strict --out plate100.glb --render plate100.png --draw plate100.svg
```

支持导出格式：`.glb`（`VEC4` RGBA `BLEND`）、`.stl`、`.obj`、`.3mf`、`.step`、四视图 `.png`、工程蓝图 `.svg`。

### 3. 打开浏览器交互式工作台

直接用现代浏览器打开 `studio/veltrix_studio.html`：
- 内置 26 道 Track A/B/C 评测预设与 5 个示例模型（默认 `Balanced 64³`，最高 `Ultra 96³`）。
- 实时编辑 `Veltrix-Pipe` 脚本，查看 `.rt` / `.antt` 转译、流形拓扑门禁与 Z 剖切面，一键导出 `.glb` / `.stl` / `.obj`。

### 4. 作为 MCP Server 接入 AI 客户端

在 Claude Desktop、Cursor 或其他 stdio MCP 宿主中添加配置：

```json
{
  "mcpServers": {
    "veltrix": {
      "command": "/path/to/veltrix/native/veltrix-mcp"
    }
  }
}
```

### 5. 运行三引擎自动评测套件

```bash
SCULTA_BIN=/path/to/sculta python3 bench/run_tri_engine_suite.py
```

## Releases 与 Packages

推送 `v*` 标签后，`.github/workflows/release.yml` 会自动构建多平台二进制并发布容器镜像：

- **GitHub Releases**: 预编译归档 `veltrix-<version>-linux-x86_64.tar.gz` 与 `veltrix-<version>-macos-arm64.tar.gz`（附 `SHA256SUMS.txt`）。
- **GitHub Packages (GHCR)**:

```bash
docker pull ghcr.io/xiaokaizhou/veltrix:0.0.1
docker run --rm -v "$PWD:/work" ghcr.io/xiaokaizhou/veltrix:0.0.1 \
  eval /work/part.sculta --strict --out /work/part.glb
```

## 核心架构

- **Tier-1 精确解析与 2.5D 通道**: 解析旋转体 `revolve` 与 Eberly 水平射线反射锥桥接 + 耳切法多孔/抽壳挤出，直出零冗余三角网（百孔板欧拉示性数 `χ = -198`）。
- **Tier-2 亚体素 Hermite SVD-QEF 通道**: `4×4×4` 稀疏块区间剪枝、4 步割线-二分求根、`10⁻⁴h` 四面体精确梯度、`3×3` Jacobi SVD 伪逆 QEF（尖锐棱边禁用牛顿拉偏）与 Sheet-B 中点去捏合。
- **工程原语与算子**: `box`、`rbox`、`sphere`、`cyl`、`cone`、`torus`、`hex`、`revolve`、`arc_tube`、`gyroid`、`sadd` / `scut`、`twist`、`radial`、`rot` 与嵌套 `for` 推导式。

## 基准实测

`x86_64` Linux 同机子进程端到端实测（相同脚本输入 + 严格流形校验 + 文件落盘）。原始报告：`bench/tri_engine_verified_report.json`。

| 指标 | Veltrix `0.0.1` | Sculta `v0.4.7` | Blender `5.3.0` |
| --- | --- | --- | --- |
| 26 题总通过率 | **26/26 (100%)** | 20/26 (76.9%) | ~79.1% (LLM Pass@3) |
| Track A（12 道标准题） | **41.07 ms** (`IoU 0.9875`) | 44.24 ms (`IoU 0.9984`) | ~15,600 ms |
| Track B（8 道 CSG 压测） | **100.37 ms** (**快 6.86×**) | 689.03 ms | — |
| Track C（6 道极限/超材料） | **6/6 PASS** | 0/6 PASS | — |
| 功能门禁（10 项） | **10/10 PASS** | 5/10 PASS | — |
| MCP Schema 开销 | **~210 tokens** | ~900 tokens | — |
| 二进制 / 峰值 RSS | **134.5 KB / 4.62 MB** | 4,012.9 KB / 8.33 MB | 953 MB / 223.0 MB |

<details>
<summary>展开 Track B 与 Track C 逐题耗时</summary>

| 用例 | Veltrix `0.0.1` | Sculta `v0.4.7` | 加速比 |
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

## 目录结构

```text
.
├── native/              # 零依赖 C11/AVX2 CLI (veltrix.c) 与 MCP Server (veltrix_mcp.c)
├── studio/              # 单文件 WebGL 交互式工作台 (veltrix_studio.html)
├── rattle_workspace/    # Anthropic Rattle (.rt) + AnTT (.antt) 形式化工作区与 GBNF 语法
├── bench/               # 26 题三引擎评测脚本、真值参考网格与验证报告
├── .github/             # Releases/Packages 自动发布工作流与 Issue 模板
├── Dockerfile           # 用于 GHCR 的极简 CLI/MCP 容器镜像
├── AGENTS.md            # AI 编程 Agent 协作规范与几何不变量契约
└── LICENSE              # Apache-2.0
```

## 形式化构建（可选，Linux `x86-64-v3`）

```bash
cd rattle_workspace
bazel build //crates/veltrix_cli:veltrix //crates/veltrix_mcp:veltrix_mcp
bazel test //...
```

## 参与贡献与许可

欢迎提交 Issue、基准复现与 Pull Request（请使用 `.github/ISSUE_TEMPLATE/` 下的模板）。本项目基于 [Apache License 2.0](LICENSE) 开源。
