# resin-supports-skill

给树脂（光固化）3D 打印生成支撑。目标是比切片软件的自动支撑**接触点更少**、**更好拆**。

[English](README.md)

既可以当普通的命令行工具用，也可以当 [Claude Code](https://claude.com/claude-code) 的 skill 用（见下面「作为 skill 使用」）。

![左：本工具，右：ELEGOO SatelLite](docs/compare-front.png)

同一个模型、同一个摆放角度。**左边（绿色）是本工具，右边（蓝色）是 ELEGOO SatelLite 1.0 默认参数的自动支撑。**

| | SatelLite | 本工具 |
|---|---|---|
| 接触点 | 253 | 159 |
| 支撑体积（含平台上的垫片） | 11.0 cm³ | 6.9 cm³ |
| 落在侧面的接触点 | 21 | 0 |
| 下面受力检查里最吃力的尖头（越小越稳） | 11.1 | 2.9 |

<details><summary>背面，以及本工具结果的其它角度</summary>

![背面](docs/compare-back.png)

| 模型 | 加了支撑 | 背面 | 从下面看 |
|---|---|---|---|
| ![](docs/figure-model.png) | ![](docs/figure-front.png) | ![](docs/figure-back.png) | ![](docs/figure-below.png) |

</details>

示例模型是用程序拼出来的一个细长人形（`examples/make_figure.py`），高 14 cm，22 cm³，后仰 25°，集中了几种难撑的结构：
宽帽檐、平伸的手臂、下面敞开的披风、细腿、细长的杖。接触点的颜色表示所在的面有多平（红色最平）。

> **现状：实验性质。**默认参数**没有**经过打印验证。支撑越少，打印失败的风险越高。
>
> 目前只实际打过一件（2026-12，高 114 mm 的手办，后仰 30°）：整件打出来了，但剑弯了。剑是从剑尖往上打的一根细长斜件，
> 当时整把剑只有剑尖 1 个接触点。原因是受力检查用 0.5 mm 的体素，剑尖比一个体素还细，检查跟丢了这一件，等于没查。
> 已修（现在剑上有 5 个点）并加了测试 `blade`，修完之后还没有再打过。
> 用它生成的支撑，打印前请先在查看网页里看一遍，并在切片软件里做一次孤岛检测。

## 它做什么

输入：一个封闭的 STL，单位毫米，已经摆好打印角度，平台在 `z = 0`。
输出：支撑的 STL、统计数字，以及可选的 3D 查看数据。

1. **选接触点**：在 0.25 mm 的体素网格上逐层分析模型。
   - **孤岛**（悬空开始的区域）一定加点。
   - 单独一层最多比下一层多伸出 `cantilever`（1.0 mm）。
   - 斜面上，只累计每层伸出量里超过 `self_angle`（55°）斜面该有的那部分，累计到 `radius`（2.4 mm）
     就加一个点。平面上大约每 2.4 mm 一个点，越陡越稀，陡于 55° 的面不因悬垂加点。
   - 每一层都要有足够的接触点拉住它：按层面积每 `area_per_point`（11.1 mm²）一个点，不够就在那个高度补。
2. **建结构**：每个接触点一个细尖头（接触处直径 0.4 mm；撑孤岛起点的那个点是 0.6 mm，因为模型的一整块是从它上面长出来的）。
   - 尖头通过细枝（不平于 45°）接到立在平台上的**主干**，主干上细下粗；低处的点直接立一根细柱。
     斜枝是一头固定的梁，越长越容易弯：靠主干的一端按长度加粗（至少 长度/10，最粗 2 mm），靠尖头的一端仍是 1 mm；
     长到加粗也不够的（超过 20 mm），从主干下方再撑一根斜撑，和斜枝、主干组成三角形。
     15 mm 以上的主干之间有斜撑，周围没有别的主干可连的，从平台加两条斜腿；所有底脚用平的连杆连在一起。
   - 接不到平台的点会绕开模型去接。
   - 实在接不到，才立一根短支撑**落在模型上**，而且只落在藏得深的位置。
   - 缝隙太窄（支撑放进去也剪不出来）、在深孔里、或者只能落在看得见的面上的点，**不加并报告**；孤岛例外，一定撑。
     只是为离型力补的点则换到别处去放。
   - 挖空模型的封闭内腔里，支撑留在腔内，落在腔底。
   - 垫片和垫片之间的连杆厚 0.8 mm，贴平台的一面更窄，铲刀能插进去，整个底部可以一次铲下来。
   - 可选（`--set ribs=1`）：一大片朝下的面上点很密的地方，用薄墙代替一根根单独的尖头：墙厚 0.8 mm，顶边每 1.6 mm
     一个小齿顶到模型，每 8 mm 一条腿接到下面。墙沿一条线拉住模型，抗杠杆更好，拆的时候整片掰下来。
     适合放在看不见的面上（比如底座底面）；`generate(..., rib_mask=...)` 可以限定只在这些地方用。
3. **受力检查（杠杆）**：剥离力作用在最新的一层上。把每个挂在支撑上的部分当成刚体，力由已经撑着它的尖头分担，
   离力的作用点越远的尖头分得越多（杠杆）。最吃力的尖头超过上限（单位是"`area_per_point` 层面积的拉力"）时，
   就在这一部分朝下的表面上补点，补在最能减轻那个尖头负担的位置；小块上找不到离已有尖头 `radius` 远的位置时，允许近到 `load_spacing`（1.5 mm）。
   上限看这一部分挂在几个尖头上：不超过 `load_few`（6）个时是 `load_limit`（1.5），达到 `load_many`（20）个时是 `load_limit_many`（2.5），中间均匀过渡。
   尖头少的时候一个松脱，这一块就丢了；尖头多的时候旁边的能接住。
   依据只有一次实际打印（当时上限一律是 3.0）：一条披风飘带挂在 2~4 个尖头上、受力 2.0~2.5，没打出来；另外几条挂在 1~4 个尖头上、受力最高 1.4，打好了；
   底座和身体挂在几十个尖头上、受力最高 2.9，也打好了。ELEGOO SatelLite 的默认支撑在同一检查下，三个测试模型分别是 0.8 / 3.5 / 11.1。
   `--set load_fix=0` 只报告不补点。
4. **检查结果**：把模型和支撑合在一起，用另一段独立的代码（和第 1 步没有共用逻辑）按 0.1 mm 重新切一遍层，
   还会悬空打印的部分自动补支撑，报告里写出最后还剩几个孤岛（`check_islands.py` 可以对任意 STL 做同样的检查）。

## 另一个对比

一个 18 cm 的一体手办（64 cm³），同一个摆放角度，同样对比 SatelLite 默认参数的自动支撑：

| | SatelLite | 本工具 |
|---|---|---|
| 接触点 | 541 | 214 |
| 支撑体积 | 40.8 cm³ | 9.3 cm³ |
| 落在侧面或朝上的面的接触点 | 27 | 0 |

这些都只是几何上的对比。更少的接触点能不能撑住打印，没有验证过。

## 运行环境

需要带 `numpy` 和 `pyopenvdb` 的 Python 3。Blender 自带这两个库，所以最简单的办法是用 Blender 自带的 Python
（在 macOS 的 Blender 5.2 上测试过）：

```sh
# macOS
PY="/Applications/Blender.app/Contents/Resources/5.2/python/bin/python3.13"
# Windows: <Blender>\5.2\python\bin\python.exe      Linux: <blender>/5.2/python/bin/python3.13
```

不需要启动 Blender，也不使用 `bpy`。

可选的加速：几个最耗时的循环另有 Rust 版本（`native/` 目录）。装了 [Rust](https://rustup.rs) 后运行
`sh native/build.sh "$PY"`，会在 `supportgen.py` 旁边生成 `sgnative`，之后自动使用；结果和不用它时逐字节相同，
只是更快（7 个小示例加 `--orient`：3.7 → 2.5 分钟）。

## 用法

```sh
# 模型已经摆好角度、抬好高度
$PY supportgen.py model.stl -o supports.stl

# 把模型抬高 4 mm，同时输出给切片软件用的文件（模型 + 支撑合成一个封闭壳）和查看数据
$PY supportgen.py model.stl --lift 4 -o supports.stl --solid print.stl --view out/model

# 改参数
$PY supportgen.py model.stl --set self_angle=50 --set radius=2.5
```

`--solid` 把模型和支撑在 0.06 mm 的网格上重新生成成一个封闭壳，这是给切片软件的文件。
`--merged` 只是把模型和一根根支撑杆放进同一个文件，杆和杆、杆和模型互相穿插：ELEGOO SatelLite 导入时会提示修复
（一个手办上报了 104 处交叉），修复后的文件里支撑被检测成孤岛，所以不要用它切片。
导入切片软件后把 Z 设为 0、关掉自动抬升：文件已经带了抬高和底脚，再被抬高 3 mm 的话整个底脚会被报成一个孤岛。

### 从 glb 开始

出模工具（Tripo 等）导出的 glb 一般不能直接用：大小不对、不一定是封闭的实心、也没有摆好角度。`prepare_model.py` 一步处理完：

```sh
# 缩到 150 mm 高、转成实心、后仰 30°、抬高 4 mm
$PY prepare_model.py figure.glb figure.stl --height 150 --lean 30 --lift 4
```

它会打印模型站立时的"上方向"，传给 `supportgen.py` 的 `--up`，查看网页里就能标出接触点落在朝下的面还是侧面。

### 试一下示例

```sh
$PY examples/make_figure.py                        # 生成 examples/figure.stl（上面图里的人形，不需要下载）
$PY supportgen.py examples/figure.stl -o examples/figure-supports.stl --view examples/figure --up 0,0.4226,0.9063
python3 -m http.server 8000                        # 然后打开 http://127.0.0.1:8000/viewer.html?data=examples/figure
```

`examples/make_gnome.py` 是另一个例子：从 Poly Haven 下载一个真实的模型（花园地精，CC0）并转成可打印的实心 STL。

### 查看网页

`viewer.html?data=<前缀>` 显示模型、支撑和接触点（按所在面的坡度上色；紫色 = 没加支撑，青色 = 支撑落在模型上）
以及全部统计。浏览器不允许直接读本地文件，所以要起一个本地网页服务。

### 和 ELEGOO SatelLite 对比

在 SatelLite 里加好支撑，用「导出模型和支撑」导出一个 STL，然后：

```sh
$PY compare_satellite.py export.stl --view out/compare      # 查看网页里两边并排显示
```

### 其它脚本

| 文件 | 用途 |
|---|---|
| `prepare_model.py` | 把 glb / gltf / stl 缩放、转成实心、摆角度、抬高 |
| `orient_search.py` | 找打印角度：球面上 1500 个朝上方向，先用近似指标打分（要撑的面积、其中看得见的部分、支撑高度、孤岛、最大层面积），再在最好的几个附近按 4° / 2° / 1° 细调，最后对前 3 名跑完整算法；需要给出站立时的 `--up` 和正面 `--front` |
| `orient_sweep.py` | 对一组摆放角度（左右转 × 后仰）各跑一遍，列出接触点和体积 |
| `run_models.py` | 对一批 STL 各输出一行汇总 |
| `check_islands.py` | 独立检查任意「模型 + 支撑」STL：列出会悬空打印的部分 |
| `test_supportgen.py` | 18 个答案已知的测试模型，每次改动后都跑一遍 |
| `solids.py` | 用方块、圆柱、球拼出测试模型 |

## 作为 skill 使用

把仓库克隆到 skills 目录，之后对 Claude 说"给这个模型加支撑"之类的话，它就会按 `SKILL.md` 调用这里的脚本：

```sh
git clone https://github.com/mmooyyii/resin-supports-skill ~/.claude/skills/resin-supports
```

## 参数

都在 `supportgen.py` 开头的 `class Params` 里。最重要的几个：

| 名字 | 默认值 | 含义 |
|---|---|---|
| `self_angle` | 55° | 比这更陡的面（和水平面的夹角）不因悬垂加点 |
| `cantilever` | 1.0 mm | 单独一层最多比下一层多伸出多少 |
| `radius` | 2.4 mm | 一个接触点能管多远；也是平面上的点间距 |
| `area_per_point` | 11.1 mm² | 一个接触点能拉住多大的层面积 |
| `tip_d` | 0.4 mm | 接触点直径 |
| `island_tip_d` | 0.6 mm | 撑孤岛起点的接触点直径 |
| `load_limit` / `load_limit_many` | 1.5 / 2.5 | 最吃力的尖头允许承受的拉力（单位是 `area_per_point` 层面积的拉力）：挂在不超过 6 个 / 至少 20 个尖头上的部分 |
| `load_spacing` | 1.5 mm | 小块上为受力补的点最近可以离已有尖头多近 |
| `branch_slender` / `branch_d_max` | 10 / 2 mm | 斜枝靠主干的一端至少 长度/10 粗，最粗 2 mm |
| `brace_min_h` | 15 mm | 这么高以上的主干加斜撑（或斜腿） |
| `slender_reach` | 6 | 只靠自己的接触点挂着的一件，最多能伸出最近接触点多少倍自身厚度 |
| `trunk_d` / `trunk_top_d` | 3 / 2 mm | 主干底部 / 顶部直径 |
| `gap_min` | 4 mm | 比这更窄的缝隙里不加需要拆的支撑 |
| `land_exposure_max` | 0.25 | 落点要藏得多深，才允许支撑落在模型上 |

`self_angle` 和 `area_per_point` 取自 PrusaSlicer 的 SLA 默认值；所有数值都没有在具体的机器和树脂上测过，需要打试件来定。

## 测试

```sh
$PY test_supportgen.py
```

18 个用简单形状拼出来的模型：贴平台的方块不需要支撑；1 mm 的台阶不需要、6 mm 的需要；悬空的吊柱必须撑住；
封闭盒子里的支撑要落在盒底，不能从排液孔钻出去；等等。每个测试还统一检查：支撑不碰模型、没有接不上的点、
每个孤岛都有点、满足离型力的要求。

## 已知的不足

- 没有经过打印验证，参数只是参考了 PrusaSlicer 的默认值。
- 接触点还不会主动挪到不显眼的面上（只有落在模型上的支撑会挑隐蔽的位置）。
- "没加"的点是真实存在的无支撑悬空，需要自己看一遍。
- 没有自动选摆放角度（`orient_sweep.py` 只是把候选列出来）。
- 只支持二进制 STL，一个文件一个零件。
- 细枝从主干直接连到每个尖头，还没有合并成分叉的树。

## 致谢

逐层分析孤岛和悬垂、以及离型力规则的思路来自 [PrusaSlicer](https://github.com/prusa3d/PrusaSlicer) 的 SLA
支撑生成，没有使用它的代码。体素化使用 [OpenVDB](https://www.openvdb.org/)，查看网页使用 [three.js](https://threejs.org/)。

## 协议

[MIT](LICENSE)。示例里的花园地精模型来自 Poly Haven，协议是 CC0，不包含在本仓库里，由脚本下载。
