<p align="center">
  <img src=".github/social-preview.png" alt="Veltrix v0.0.1" width="100%" />
</p>

<h1 align="center">Veltrix</h1>

<p align="center">
  214 KB 零依赖混合双通道 3D 参数化 CAD、精密机械传动、TPMS 超材料与多核 SAH-BVH 路径追踪引擎，专为 AI Agent 与硬件工程师打造。
</p>

<p align="center">
  <a href="README.md">English</a> · <strong>简体中文</strong>
</p>

<p align="center">
  <a href="#快速开始">快速开始</a> ·
  <a href="#写实路径追踪与参数化动画">写实光追与动画</a> ·
  <a href="#四引擎全方位对比-veltrix-vs-bob-vs-sculta-vs-blender">四引擎对比</a> ·
  <a href="#基准实测">基准实测</a> ·
  <a href="studio/veltrix_studio.html">Web 工作台</a>
</p>

Veltrix（`v0.0.1`）在单个 **`213.8 KB`** 零依赖 C11 二进制内融合了 **Tier-1 精确解析 / 2.5D 多孔与渐开线齿轮挤出（支持 Z 轴旋转与平移全解析保持）**、**精确螺旋螺纹与螺旋弹簧**、**Tier-2 多核纯稀疏亚体素 Hermite SVD-QEF 对偶轮廓**、**4 类解析 TPMS 超材料晶格**、**9 种工业 CAD / 增材制造 / 视频动画导出格式（含 9..12 位 LZW 字典压缩循环 GIF89a）**，以及 **多核 SAH-BVH 蒙特卡洛路径追踪 + `.hdr` HDRI 环境光 + 无 UV 三平面贴图 + Charlie 丝绒微表面 + 薄透镜景深 + À-Trous SVGF 降噪 + AgX/ACES 色调映射渲染器**，配套 **Rattle (`.rt`) + AnTT (`.antt`)** 形式化规约。

- **许可证**: `Apache-2.0`
- **极致轻量**: Apple Silicon macOS 原生二进制仅 **`213.8 KB`**（MCP Server `181.2 KB`；Linux `x86_64` AVX2 strip 后 `246.7 KB`）——体积比 `Bndrwe/bob`（`1.03 MB`）小 **4.8×**，比 `Sculta`（`4.06 MB`）小 **19.0×**，比 `Blender` 小 **2,900× 以上**。
- **独占精密机械与超材料原语**: 原生内置渐开线直齿轮 `gear(teeth, module, h, bore=..., pa=20)`、ISO 公制螺旋外螺纹/内螺纹 `thread(r, pitch, h, leads=1)`、螺旋弹簧 `spring(R, r, pitch, turns)`、4 类 TPMS 极小曲面晶格（`gyroid`/`schwarz_p`/`diamond`/`lidinoid`）以及 C¹ 平滑融合与 45° CNC 倒角布尔（`sadd`/`scut`/`sintersect`/`chamfer_add`/`chamfer_cut`）。
- **严格二流形与物理/DFM 审计**: `26/26` 建模评测题与 `25/25` 全功能及形式化证明门禁 100% 通过 `boundary_edges == 0`、`non_manifold_edges == 0`，实时输出连通壳体数 `components`、亏格 `genus`、精确体积、质心、`3×3` 转动惯量张量对角元 `inertia` 与 3D 打印 `dfm_grade` 评级及自修复提示。
- **AI/Agent 原生闭环**: 内置 `veltrix spec` 单屏语法规范、`veltrix eval --json` 结构化自愈反馈、零进程开销 `veltrix batch` 批量编译器（内核 `0.788 ms/件`、含磁盘写出 `1.908 ms/件`）、`skills/veltrix/SKILL.md` 及 `veltrix-mcp`（Schema 仅 `~225 tokens`，支持 O(1) `tx` 快照回滚）。
- **零后端在线 WebGL 工作台**: 浏览器直接打开 `studio/veltrix_studio.html`（或通过 GitHub Pages 在线访问），支持实时编辑 `.vlx` / `.sculta` / `.pipe` 脚本、Z 剖切面、DFM 悬垂热力图及一键导出 `.glb` / `.stl` / `.obj` / `.step` / `.png`。

<p align="center">
  <img src=".github/pt-showcase.png" alt="由 214 KB Veltrix 内置多核 SAH-BVH 路径追踪器原生直出（渐开线黄金齿轮 + 钛合金螺旋螺纹轴 + 折射光学玻璃 + Charlie 丝绒球 + 清漆胡桃木）" width="100%" />
</p>

## 快速开始

### 1. 从源码编译（零依赖，`< 1 秒`）

```bash
cd native
make
./veltrix version
./veltrix spec
```

### 2. 参数化建模与 STEP / 3MF / GLB / 工程蓝图 SVG 导出

```bash
./native/veltrix eval --json --strict bench/tasks_26/track_b_csg_stress_8/plate100_batch.sculta \
  --out plate100.glb --draw plate100.svg

./native/veltrix eval --strict bench/tasks_26/track_a_canonical_12/hex_nut.sculta \
  --out hex_nut.step

# 零子进程开销批量编译全套零件（含水密审计与 GLB 落盘 < 1.9 ms/件）
./native/veltrix batch --json --strict --out-dir /tmp/glbs bench/tasks_26/track_a_canonical_12/*.sculta
```

原生支持格式：`.glb`（单件或 `--scene` 多部件 PBR + `KHR_lights_punctual` 灯光 + `cameras` 相机）、`.stl`、`.obj`（`--yup`）、`.step`（ISO-10303-21 AP214 闭合壳 B-Rep）、`.3mf`（OPC/ZIP 打印包）、`.svg`（1200×900 四视图工程蓝图）、`.png`（极速四视图或写实光追）、`.gif`（GIF89a 循环动画）、`.y4m`（`YUV4MPEG2` 无损视频流）。

### 3. 写实路径追踪与参数化动画

内置多核 12-Bin SAH-BVH 路径追踪器，支持直接光源采样（NEE 软阴影）、Principled BSDF（金属、电介质光学玻璃折射 `glass`/`ior`、清漆层 `clearcoat`、Charlie 丝绒微表面 `sheen`、自发光 `emission`）、7 种无 UV 三维实体程序纹理（`wood`、`marble`、`voronoi`、`checker`、`brick`、`noise`、`carbon`）、无 UV 三平面照片贴图（`texture="img.ppm|.tga|.hdr"`）、Radiance `.hdr` 全景 HDRI 与 4 种内置影棚/户外天光（`"studio"`/`"sunset"`/`"alpine"`/`"night"`）、薄透镜景深（`aperture`、`focus`）、光学镜头特效（`exposure`、`vignette`、`ca`、`bloom`）、3 阶 À-Trous 法线/深度引导降噪以及 `AgX` / `ACES` 色调映射：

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
  <img src=".github/mech-drive-anim.gif" alt="由 Veltrix 内置多核 SAH-BVH 路径追踪动画器原生直出的 24 帧渐开线双齿轮啮合传动（16 齿黄金主动小齿轮 + 24 齿拉丝钢从动直齿轮）与 Frenet-Serret 螺旋弹簧同步伸缩循环 GIF 动画" width="100%" />
</p>

```bash
# 导出多部件 PBR 场景 GLB（自动剔除 _ 前缀辅助体）并渲染 AgX 降噪成片
./native/veltrix eval --strict --scene scene.vlx --out scene.glb --render shot.png

# 一键渲染上图渐开线双齿轮啮合传动与螺旋弹簧伸缩高清循环动画（24 帧 @ 24 fps，LZW 压缩 GIF89a）
./native/veltrix render rattle_workspace/examples/06_meshing_gears_spring_anim.vlx --out .github/mech-drive-anim.gif
```

### 4. AI Agent 技能与 MCP Server 接入

- **Claude Code / Cursor / Codex 技能**: 直接加载 `skills/veltrix/SKILL.md` 或运行 `./native/veltrix spec`。
- **Stdio MCP Server（`~225 tokens`）**:

```json
{
  "mcpServers": {
    "veltrix": {
      "command": "/path/to/veltrix/native/veltrix-mcp"
    }
  }
}
```

## 四引擎全方位对比（Veltrix vs Bob vs Sculta vs Blender）

| 能力 / 指标 | Veltrix `0.0.1` | Bndrwe/bob | Sculta `0.4.8` | Blender `4.0 / 5.3` |
| --- | --- | --- | --- | --- |
| 开源协议 | **Apache-2.0** | MIT | GPL-3.0 | GPL-3.0 |
| 原生运行平台 | **macOS Apple Silicon + Linux x86_64/ARM64 + 浏览器 WebGL** | 仅 Linux `x86_64` AVX2 | Linux / macOS | 桌面操作系统 |
| 二进制体积 | **213.8 KB**（MCP `181.2 KB`） | 1.03 MB（`1,029,632 B`） | 4.06 MB | 149 MB + 467 MB 依赖库 |
| 编译门槛 | **< 1 秒 `make`（零依赖 C11）** + 可选 Rattle/AnTT | Bazel + Rust + Rattle（数小时引导） | Rust / Cargo | C/C++ + Python |
| 全流程端到端几何均值 | **2.981 ms**（`batch` 模式 **1.908 ms**） | 2.89 ms（作者 4 核基准） | 5.81 ms | 637 ms |
| 纯建模步几何均值 | **0.952 ms**（`batch` 模式 **0.788 ms**，`IoU 0.9966`） | 1.07 ms | 2.51 ms | 29.0 ms |
| 冷启动 / 工作峰值内存 | Linux **0.43 ms**（macOS `1.69 ms`）/ **1.39–1.52 MB** | 0.97 ms / 1.98 MB | 1.52 ms / 5.86 MB | 425 ms / 220 MB |
| 重度 CSG 压测（8 题总计） | 端到端 **42.15 ms** / 内核 **29.12 ms** | 局部布尔 + BSP 回退 | 689.03 ms（慢 `16.3×`） | — |
| 相切/共面极限题（6 题） | **6/6 PASS**（O(E) Sheet-B 尖点解耦） | 边接触需手动重叠 | 0/6 PASS | 需手动修模 |
| 精密机械传动 CAD 原语 | **`gear` 渐开线齿轮、`thread` 内外螺纹、`spring` 弹簧** | 无（仅手工近似拼凑） | 无 | 需插件 |
| TPMS 极小曲面超材料 | **4 类**（`gyroid`/`schwarz_p`/`diamond`/`lidinoid`） | 不支持 | 不支持 | 几何节点 |
| C¹ 平滑融合与 45° 倒角布尔 | **`sadd`/`scut`/`sintersect` + `chamfer_add/cut`** | 仅硬布尔 + 边 bevel | 仅硬布尔 | 修改器 |
| 光追、HDRI、贴图与光学镜头 | **SAH-BVH + `.hdr` HDRI + 三平面照片贴图 + 7 种 3D 纹理 + 丝绒 Sheen + 薄透镜景深 + 暗角/色散 + SVGF + AgX/ACES** | BVH + HDRI + 盒映射贴图 + 6 种纹理 + Sheen + 景深 + 降噪 + AgX/ACES | 无 | Cycles |
| 参数化动画（`.gif`/`.y4m`） | **原生支持**（`t`、GIF89a、Y4M、PNG 序列） | 支持 | 不支持 | 支持 |
| 工业 STEP AP214 与 3MF | **原生支持**（`.step` 闭合壳 + `.3mf` OPC 包） | 不支持 | 不支持 | 需插件 |
| 四视图工程蓝图 `.svg` | **原生支持**（1200×900 含 DFM 标题栏） | 不支持 | 基础 SVG | Freestyle |
| 零后端 WebGL 工作台与 MCP | **内置**（`studio/veltrix_studio.html` + `veltrix-mcp` `tx` 回滚） | 无 GUI / 无 MCP Server | 无 GUI | 桌面端 GUI |
| 物理量测与打印 DFM 审计 | **水密、`components`、亏格、`3×3` 转动惯量、`dfm_grade`、`hint`** | 水密、`components`、亏格、体积 | 基础网格统计 | 需插件 |

## 基准实测

本地一键复现全套评测：`python3 bench/run_quad_engine_suite.py`（即时编译原生 C `posix_spawn` + `wait4`/`getrusage` 计时器，生成 `bench/quad_engine_verified_report.json`）。

- **Track A（12 道标准题对比 Blender 5.3 真值网格）**: **12/12 PASS**，平均三维体积交并比 **IoU = `0.9966`**（其中 **9/12** 题达到 **`IoU = 1.0000`**），`posix_spawn` 全流程端到端几何均值 **`2.981 ms`**（`veltrix batch` 批量模式 **`1.908 ms/件`**），内核建模+审计+GLB 几何均值 **`0.952 ms`**（`veltrix batch` 批量模式 **`0.788 ms/件`**）。
- **Track B（8 道重度 CSG 布尔压测）**: **8/8 PASS**，8 题 `posix_spawn` 端到端总耗时 **`42.15 ms`**（内核总计 **`29.12 ms`** vs Sculta `689.03 ms` —— **端到端快 16.3×**）：
  - `chain40_holes`：内核 **`0.82 ms`** / 端到端 **`2.40 ms`**（对比 Sculta `84.73 ms`，**快 35.3×**）
  - `seq30_holes`：内核 **`0.85 ms`** / 端到端 **`2.46 ms`**（对比 Sculta `67.18 ms`，**快 27.3×**）
  - `flange72_batch`：内核 **`1.63 ms`** / 端到端 **`3.15 ms`**（对比 Sculta `140.96 ms`，**快 44.7×**）
  - `plate100_batch`：内核 **`2.56 ms`** / 端到端 **`4.28 ms`**（对比 Sculta `188.68 ms`，**快 44.1×**）
- **Track C（6 道极限相切与超材料题）**: **6/6 PASS**（`issue802_tangent_1`、`issue802_tangent_2`、`issue799_coplanar_inset`、`issue782_nested_for`、`issue778_smooth_sadd`、`nextgen_gyroid_tpms` 52,576 面水密晶格仅 `25.52 ms`）。
- **Track E（25 项全谱能力与形式化证明门禁 `G01`–`G25`）**: **25/25 PASS**，完整覆盖 9 类导出格式、精密机械 `gear`/`thread`/`spring` 原语、AnTT `MechanicalProofs.antt` 欧拉示性数与半边平衡逐顶点一致性校验（`G25`）、`.hdr` HDRI + `.ppm` 三平面贴图 + Charlie 丝绒 + 薄透镜景深 + 镜头暗角/色散、`KHR_lights_punctual` 多部件场景 GLB、4 类 TPMS 晶格、零进程开销 `veltrix batch` 及 MCP 事务回滚。

## Releases 与 Packages

推送 `v*` 标签后，`.github/workflows/release.yml` 自动构建多平台二进制与 GHCR 镜像，`.github/workflows/pages.yml` 自动将 **Veltrix Studio** 部署到 GitHub Pages：

```bash
docker pull ghcr.io/xiaokaizhou/veltrix:0.0.1
docker run --rm -v "$PWD:/work" ghcr.io/xiaokaizhou/veltrix:0.0.1 \
  eval --json --strict /work/part.sculta --out /work/part.glb
```

## 目录结构

```text
.
├── native/              # 零依赖 C11 CLI (veltrix.c)、SAH-BVH 光追引擎 (veltrix_pt.h) 与 MCP Server
├── studio/              # 单文件 WebGL 交互式 CAD / 机械传动 / TPMS 工作台 (veltrix_studio.html)
├── skills/veltrix/      # Claude Code / Cursor / Codex / Gemini 即插即用 SKILL.md
├── rattle_workspace/    # Anthropic Rattle (.rt) + AnTT (.antt) 形式化工作区与 GBNF 语法
├── bench/               # 26 题 + 25 项能力与形式化证明门禁自动评测套件与 Blender 5.3 真值网格
├── .github/             # Releases、GHCR Packages、GitHub Pages 工作流与 Issue 模板
├── Dockerfile           # 极简 Alpine CLI/MCP 容器镜像
├── AGENTS.md            # AI 编程 Agent 架构指南与几何不变量契约
└── LICENSE              # Apache-2.0
```

## 开源许可

本项目基于 [Apache License 2.0](LICENSE) 开源。
