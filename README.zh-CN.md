# xtalkit

[English README](README.md) · [SHRY 专题手册](docs/user/shry-enumeration.zh-CN.md)

**一句话：把论文里的精修表变成 CIF，再把部分占据的 CIF 变成一批可以拿去算的有序结构。**

```text
精修表 ──build──▶ 无序 CIF ──enumerate / shry──▶ 有序结构 ──ewald──▶ 挑出低能构型 ──▶ DFT
```

顺带还有几个看 Wyckoff 位置的小工具。它不做精修、不做弛豫，也不替你决定氧化态和超胞大小；
遇到这类物理选择时，它会让你自己给，或者直接报错，不会悄悄猜一个。

## 命令一览

| 我想… | 命令 |
|---|---|
| 用精修数据建一个 CIF | `build` |
| 把无序结构变成有序结构（检查、计数、列举、抽样、找低能） | `order` |
| 用 enumlib 枚举（中小体系） | `enumerate` |
| 同上，但组合数很大，需要先计数再生成 | `shry` |
| 按静电能给一批有序结构排序 | `ewald` |
| 查一个空间群有哪些 Wyckoff 位置 | `info` |
| 在已有 CIF 上标出某些 Wyckoff 位置（只看不算） | `mark` |
| 不需要真实结构，只画出空间群的位置骨架 | `skeleton` |
| 检查内置的 230 个空间群数据是否完整 | `fetch` |

任何命令加 `--help` 都能看到完整参数，例如 `uv run xtalkit build --help`。
直接运行 `uv run xtalkit`（不带子命令）会进入交互式界面，适合记不住参数的时候。

## 安装

```bash
git clone https://github.com/hydrogen1222/xtalkit.git
cd xtalkit
uv sync
uv run xtalkit --version
```

这样就能用 `build`、`info`、`mark`、`skeleton`、`fetch`。
`order`、`enumerate`、`shry`、`ewald` 需要额外组件，见后文[可选组件](#可选组件)。

---

## 主线：从精修数据建模

下面以 Li₆PS₅Cl（argyrodite，F-43m，216 号）为例，这类结构里既有半占据的 Li，也有 Cl/S 混占位。

### 第 1 步：把精修表抄成 JSON

推荐写成 JSON 文件，而不是一长串命令行参数：好改、好复查，也能放进课题目录留档。
仓库里有一个可以直接复制的模板：[examples/argyrodite_template.json](examples/argyrodite_template.json)。

```json
{
  "sg": 216,
  "cell": {"a": 9.86, "b": 9.86, "c": 9.86, "alpha": 90, "beta": 90, "gamma": 90},
  "atoms": [
    {"element": "Li", "xyz": [0.182, 0.182, 0.022], "occ": 0.5},
    {"element": "P",  "xyz": [0.5,   0.5,   0.5]},
    {"element": "S",  "xyz": [0.62,  0.62,  0.62]},
    {"element": "Cl", "xyz": [0,     0,     0],    "occ": 0.5},
    {"element": "S",  "xyz": [0,     0,     0],    "occ": 0.5},
    {"element": "S",  "xyz": [0.75,  0.75,  0.75], "occ": 0.5},
    {"element": "Cl", "xyz": [0.75,  0.75,  0.75], "occ": 0.5}
  ]
}
```

> 上面的数值只是示意，用之前请换成你所引用论文的精修值。

精修表和 JSON 字段的对应关系：

| 精修表里的列 | JSON 里写成 | 说明 |
|---|---|---|
| 空间群 | `"sg"` | 只写编号。注意论文用的 setting（原点、轴的选取）要和标准 setting 一致 |
| a, b, c, α, β, γ | `"cell"` | 六个都要写，立方晶系也一样 |
| 原子 / 元素 | `"element"` | 写元素符号，例如 `Li`。不要写 `Li1`、`Li+` |
| x, y, z | `"xyz"` | 直接抄分数坐标即可，不需要换算成标准代表点，程序会自己识别属于哪个 Wyckoff 位置 |
| Occ / SOF | `"occ"` | 0–1 之间，省略时默认为 1 |
| Wyckoff | 不用写 | 程序会自动识别并打印出来，供你和论文核对 |
| Uiso / Biso | 不用写 | 不会写进 CIF |

**混占位**：同一个位置写两行、坐标相同，例如上面的 4a 位就是 `Cl 0.5` 加 `S 0.5`。
同一位置上所有原子的占据之和不能超过 1。

如果论文只给了 Wyckoff 标签和自由参数，也可以这样写：
`{"element": "S", "wyckoff": "16e", "free": [0.62]}`。两种写法可以在同一个文件里混用。

### 第 2 步：运行

```bash
uv run xtalkit build --spec examples/argyrodite_template.json -o LPSC
```

输出大致如下：

```text
[info] SG #216 (F-43m), cubic — detected Wyckoff sites:
        Li  at (0.1820,0.1820,0.0220) occ=0.5   -> 48h (mult 48)
        P   at (0.5000,0.5000,0.5000) occ=1.0   -> 4b (mult 4)
        S   at (0.6200,0.6200,0.6200) occ=1.0   -> 16e (mult 16)
        Cl  at (0.0000,0.0000,0.0000) occ=0.5   -> 4a (mult 4)
        ...
[OK] SG #216 (F-43m), crystal system: cubic, formula: Li6PS5Cl
     Saved to: LPSC.cif
```

### 第 3 步：检查（这一步别跳过）

1. **Wyckoff 是否和论文一致。** 如果识别出的位置和论文不同，或者显示 `?`，
   多半是坐标抄错了，或者论文用的是非标准 setting。
2. **化学式是否正确。** `formula` 是按"多重度 × 占据"算出来的。
   如果你预期 Li₆PS₅Cl，结果却出现小数或比例不对，就回头检查 occ。
   程序**不检查电中性**，这一点要靠你自己。
   化学式里元素的顺序与 JSON 中各行首次出现的顺序一致，想要 `Li6PS5Cl` 就把 Li 写在第一行。
3. 用 VESTA 打开 `LPSC.cif`，看一眼是否合理。

只想临时试一下的话，也可以不写 JSON，直接在命令行里给：

```bash
uv run xtalkit build --sg 216 --cell "9.86 9.86 9.86 90 90 90" \
  --atom-frac "P 0.5 0.5 0.5" \
  --atom-frac "Cl 0 0 0 0.5" --atom-frac "S 0 0 0 0.5" \
  -o test
# 格式：--atom-frac "元素 x y z [占据]"；另有 --atom "元素 Wyckoff [自由参数...] [占据]"，两者可以混用
```

### build 常见报错

| 报错里出现 | 原因和处理 |
|---|---|
| `total occupancy ... exceeds 1.0` | 同一位置占据之和大于 1。精修值四舍五入（如 0.385 + 0.616）就会触发，手动归一化即可 |
| `unit cell is inconsistent` | 晶胞和晶系不匹配，比如立方晶系却 a ≠ c，或者角度不是 90° |
| `Invalid Wyckoff label` | 只在使用 `wyckoff` 写法时出现，标签要写全，例如 `16e`，而不是 `e` |
| `Unknown element` | 元素符号写成了 `Li1`、`li`、`Li+` 等形式 |
| 识别出的位置显示 `?` | 坐标对不上任何 Wyckoff 位置。检查是否抄错，或者空间群 / setting 是否用错 |

---

## 接下来：把无序结构变成有序结构

`build` 得到的是平均结构（带分数占据），DFT 不能直接算。需要选一个超胞，把分数占据"实例化"成整数个原子。

**先用 `order`**（只需要 pymatgen，不用编译任何东西）。拿到一个无序 CIF，第一步永远是：

```bash
uv run xtalkit order check LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1
```

它会告诉你：哪些位点无序、你的晶胞等于几个原胞、多大的超胞能凑成整数个原子、电荷是否平衡、哪些部分占据位置靠得太近。然后按需要选一条：

```bash
# 1) 数一数有多少种不等价排法（不生成文件，瞬间出结果）
uv run xtalkit order count LPSC.cif

# 2) 数量小：全部写出来
uv run xtalkit order list Bi2O3.cif --volume 4 -o Bi2O3_all

# 3) 数量大：随机抽 20 个，且不允许两个 Li 近于 2.2 Å
uv run xtalkit order sample LPSC.cif -n 20 --min-distance Li-Li:2.2 -o LPSC_random

# 4) 数量大：直接搜静电能低的 10 个
uv run xtalkit order lowest LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 --keep 10 -o LPSC_low
```

- 超胞有两种写法：`--supercell 2 1 1` 是**你的 CIF 晶胞**的倍数；`--volume 4` 是**原胞**的个数（`count`、`list` 会遍历这个大小的所有超胞形状，也支持 `--volume 1-4`）。
- 默认输出 POSCAR，`--format cif` 换成 CIF；每次都附带 `summary.csv`（简并度、能量）和 `manifest.json`（参数记录）。
- `--coordination B-O:2.4:3` 表示"每个 B 周围 2.4 Å 内恰好 3 个 O"，也可以写范围 `1-3`；`P-S+O:2.4:4` 表示 S 和 O 合起来算。它只在现有位点上挑选排法，**不会把原子挪到真实键长**，结构仍需弛豫。
- 占据数凑不成整数时默认拒绝；`--allow-rounding` 会改变成分，之后要自己确认电中性。
- `lowest` 是模拟退火，不保证找到全局最低。运行结束会报告几次独立搜索达到了同一个最低能量；只有 1 次时会警告，这时用 `order converge` 做[收敛测试](#低能搜索收敛了没有)。

算法和验证依据见 [无序引擎说明](docs/dev/disorder-engine.md)。

### 手动工作流：enumlib / SHRY / 随机抽样

三个程序吃同一个无序 CIF、同一个 `--supercell`，输出格式也相同：`native`（自带）、`enumlib`、`shry`。
下面的 `LPSC.cif` 指 Li 和 S/Cl 都无序的文件，`LPSC_SCl.cif` 指只有 S/Cl 无序的文件。

**第 0 步，先数数量**，再决定走哪条路：

```bash
uv run xtalkit order count LPSC.cif --supercell 2 1 1
```

**情况 A：数量小（几千以内），全部枚举**

```bash
# 三个程序互相对照，结构集合必须完全一致
uv run xtalkit order crosscheck LPSC_SCl.cif --supercell 2 1 1
# 用指定的程序枚举；--pick 5 表示从完整列表里随机挑 5 个
uv run xtalkit order list LPSC_SCl.cif --supercell 2 1 1 --engine shry \
  --pick 5 --charges Li:1 P:5 S:-2 Cl:-1 -o out
```

**情况 B：总数太大，但只是 Li 的缘故** —— 骨架（P/B/S/O/Cl）枚举，Li 随机放：

```bash
uv run xtalkit order hybrid LPSC.cif --engine enumlib --random Li -n 5 \
  --min-distance Li-Li:2.2 -o out
```

骨架本身也多到列不完时，加 `--frameworks 20`：只随机抽 20 个骨架。
`summary.csv` 里的 `weight` 列是做平均时的权重。

**情况 C：什么都列不完** —— 直接随机抽样：

```bash
uv run xtalkit order sample LPSC.cif --supercell 1 2 3 -n 20 \
  --min-distance Li-Li:2.2 -o out
```

**想自己手动跑 enum.x 或 shry**：

```bash
uv run xtalkit order export LPSC_SCl.cif --engine enumlib --supercell 2 1 1 -o job
cat job/run.sh      # 里面就是要敲的命令，可以改
sh job/run.sh
# 把结果读回来：查成分、去重、套规则、按静电能排序
uv run xtalkit order screen LPSC_SCl.cif job --supercell 2 1 1 \
  --charges Li:1 P:5 S:-2 Cl:-1 -o screened
```

`screen` 也接受单个 POSCAR/CIF 文件。弛豫过的结构原子已经离开理想位点，读不回来。

注意事项：

- **不要用 `shry --sample` 当随机抽样。** 它取的是打乱顺序的搜索树里最先出现的那一批，
  样本彼此高度相似（实测 LPSC 2×2×1 抽 40 个，一半以上的位置 40 个结构完全相同）。
  要抽样用 `order sample`、`hybrid`，或 `list --pick`。
- **enumlib 在无序位点多时会跑不动**，即使不等价结构只有一千多个。超时后换 `--engine shry` 或 `native`。
- enumlib 和 SHRY 本身不认识 `--min-distance`、`--coordination`，这些规则是 xtalkit 在结果上过滤的。
- 有填充规则时，`hybrid` 的权重是近似的：没有计入不同骨架下合法 Li 排法数目的差别。

### 可选：用 GOAC 做交叉检查

[GOAC](https://iffgit.fz-juelich.de/k.koester/goac) 是别人写的点电荷能优化器（MIT 许可证）。xtalkit **不包含它的代码**，只调用你自己克隆、编译的那一份。用它的结果请引用：K. Köster, T. Binninger, P. Kaghazchi, *npj Comput. Mater.* **11**, 202 (2025), [doi:10.1038/s41524-025-01690-7](https://doi.org/10.1038/s41524-025-01690-7)。

编译一次（需要 `gfortran`；`XTALKIT` 换成你的 xtalkit 目录）：

```bash
XTALKIT=$HOME/xtalkit
git clone https://iffgit.fz-juelich.de/k.koester/goac.git ~/goac
cd ~/goac/GOAC
for m in GOAC ABCEwald; do
  FC=gfortran uv run --project $XTALKIT --extra enumerate --with meson --with ninja \
    python -m numpy.f2py -c $m.f90 -m $m --backend meson --dep openmp
done
```

运行（回到 xtalkit 目录）：

```bash
uv run xtalkit order goac LPSC_BO.cif --goac-dir ~/goac --supercell 1 2 3 --allow-rounding \
    --charges Li:1 P:5 B:3 S:-2 O:-2 Cl:-1 \
    --min-distance Li-Li:2.2 --coordination P-S+O:2.4:3-4 --coordination B-S+O:2.4:3-4 \
    -n 8 -o goac_run
```

`goac_run/summary.csv` 按能量排序，`obeys_rules` 一列说明是否满足距离和配位规则。

注意：

- **GOAC 不认识距离和配位规则**，xtalkit 只能事后检查。无序很复杂时（比如上面这个胞），它的低能结构可能全部不合格，这时用 `order lowest`。
- 默认的 `random-sa` 每条链走 1000 万步，几百个原子的胞要跑很久。想改步数用 `--goac-options 文件`（格式见 GOAC 文档）。
- 直接运行原版 GOAC 时，新版 pymatgen 会给超胞里的位点改名（`Li1_1`、`Li1_2`…），部分占据会被悄悄舍成 0 个原子。`order goac` 启动时恢复了原来的名字，读回结果时还会核对组分和能量。

原有的两条路线仍然保留。**用 `enumerate`**（需要 enumlib）：

```bash
# 先用最小范围试水
uv run xtalkit enumerate LPSC.cif \
  --min-cell-size 1 --max-cell-size 1 \
  --timeout 10 --max-structures 20 --output-dir LPSC_enum
```

- `--min/max-cell-size` 是相对**原胞**的体积倍数，不是沿三个轴分别放大的倍数。
- 如果在当前超胞下占据数凑不成整数，程序会在运行前直接拒绝，并给出最接近的可行占据。
  不要用 `--skip-preflight` 强行绕过：输入有误时 enumlib 可能耗尽内存。

**组合数很大时也可以用 `shry`**，按 `prepare → count → enum → verify` 分步进行，每一步都先看结果再继续：

```bash
uv run xtalkit shry prepare LPSC.cif --out ready.cif \
  --parent-spacegroup 216 --target-formula Li6PS5Cl --scaling-matrix 1 1 1
uv run xtalkit shry count ready.cif --scaling-matrix 1 1 1 --out count.json
# 看 count.json 里的 count_only_result，确认数量能接受后：
uv run xtalkit shry enum ready.cif --scaling-matrix 1 1 1 --expect-count <数量> \
  --target-formula Li6PS5Cl --write-cif --write-poscar --out SHRY_run
uv run xtalkit shry verify SHRY_run --target-formula Li6PS5Cl
```

完整说明（包括可选的 postprocess）见 [SHRY 专题手册](docs/user/shry-enumeration.zh-CN.md)。

> **argyrodite 特别注意**：48h 的 Li 位成对出现，同一对的两个位置相距不到 1 Å，
> 物理上不可能同时有 Li。枚举工具并不知道这一点，会生成很多这种"两个位置都被占"的构型。
> 枚举之后最好按最短 Li–Li 距离过滤一遍，再进入下一步。

### 大量抽样：一条命令完成抽样、打分、挑选

给 `order sample` 加上 `--charges`，抽样的同时计算静电能，只写出能量最低的 `--keep` 个结构，不用再单独跑 `ewald`。

```bash
uv run xtalkit order sample LPSC.cif --supercell 1 2 3 -n 100000 --seed 1 \
    --charges Li:1 P:5 S:-2 Cl:-1 --keep 100 -o sampled
```

输出目录里有：能量最低的 100 个结构、`summary.csv`、全部样本的能量 `energies.csv`，以及收敛表 `convergence.csv`（前 N 个样本中的最低能量，屏幕上也会打印）。

找静电能更低的结构用模拟退火，通常远比随机抽样有效：

```bash
uv run xtalkit order lowest LPSC.cif --supercell 1 2 3 \
    --charges Li:1 P:5 S:-2 Cl:-1 --restarts 32 --jobs 0 -o lowest
```

- `--jobs` 是进程数（`0` 表示全部核心），不影响结果。
- `lowest` 保留的几个结构可能能量完全相同。要拿能量**互不相同**的前 10 个，用 `order top` 重放对应的那几次搜索（不必重跑全部）：
  `uv run xtalkit order top LPSC.cif --from lowest -n 10 --jobs 0 -o top10`
- 热点循环用 numba 编译，第一次运行会多花几秒。
- 程序结束前会用 pymatgen 重算前几个结构的能量作核对（`--verify`）。
- 价态相同的元素（如都按 -2 的 O 和 S）在静电模型里无法区分，它们之间的排布需要用 DFT 或势函数来定。

### 低能搜索收敛了没有

`lowest` 的默认步数对大超胞往往不够。`order converge` 自动逐级加大步数、每级换几个种子重复，能量稳定后停止：

```bash
uv run xtalkit order converge LPSC.cif --supercell 1 2 3 --min-distance Li-Li:2.2 \
    --charges Li:1 P:5 S:-2 Cl:-1 --jobs 0 -o LPSC_converged
```

同时满足下面两条才判为收敛，阈值默认 1 meV/atom，用 `--tolerance` 修改：

1. **种子**：最大步数下，不同种子的最低能量之差不超过阈值；
2. **步数**：最后两次加大步数，最低能量的变化都在阈值内。只看一次不够，搜索可能碰巧停滞。

输出目录里有能量互不相同的低能结构（`--keep`，默认 10 个）、收敛表 `convergence.csv` 和收敛图 `convergence.png`。
默认每级 3 个种子（`--seeds`）、每个种子 32 条独立的退火链（`--restarts`），步数每次乘 3（`--factor`），上限是起始步数的 100 倍（`--max-steps`）。到上限还没收敛会明确警告，结构照常写出。

已经跑过几次 `order lowest`，直接比较，不用重跑：

```bash
uv run xtalkit order compare LPSC_lowest_*
```

CIF、超胞、电荷或规则不同的结果不能比较，程序会拒绝。

收敛只说明搜索结果可重复，**不证明它是全局最低**，也不代表 DFT 能量最低。

## 最后：用 Ewald 能挑出低能构型

```bash
uv run xtalkit ewald LPSC_enum/ \
  --charges Li:1 P:5 S:-2 Cl:-1 \
  --top-n 20 --group --group-dir ewald_results
```

- 结果按静电能排序，完整排名写进 CSV；`--group` 会把前 N 个**复制**到 `selected/`（只有加 `--move` 才会移动原文件）。
- 只有成分相同、原子数相同的结构才能放在一起排；必须电中性。
- Ewald 能只是初筛手段，不能当作 DFT 能量。

---

## 其他小工具

```bash
uv run xtalkit info --sg 216                                  # 列出 Wyckoff 位置
uv run xtalkit mark input.cif --sg 216 --wyckoff 4a,48h -o m  # 在 CIF 上标出位置
uv run xtalkit skeleton --sg 216 --wyckoff all \
  --cell "9.86 9.86 9.86 90 90 90" -o skel                    # 画位置骨架
uv run xtalkit fetch                                          # 自检内置数据库
```

`mark` 和 `skeleton` 的输出带有 `visualization_only` 标记，**只用于观察**，不能拿去做计算。
`mark` 会核对 `--sg` 和 CIF 里声明的空间群是否一致；不一致时请先查清 setting，不要为了让命令通过而改编号。

## 可选组件

### enumlib（`enumerate` 需要）和 pymatgen（`ewald` 需要）

```bash
sudo apt install gfortran make git      # 编译依赖
uv sync --extra enumerate
bash scripts/build_enumlib.sh           # 安装到 ~/.local/share/xtalkit/bin/，无需改 PATH
```

自测：

```bash
uv run xtalkit enumerate tests/fixtures/disordered_binary.cif \
  --max-cell-size 2 --output-dir enum_smoke     # 应得到 3 个有序 CIF
```

构建脚本默认固定到已审计的 enumlib 提交（`67217859c1cf…`），默认单进程编译。
确有需要时，可以用 `ENUMLIB_REF=<提交>` 换源码版本，用 `XTALKIT_BUILD_JOBS=<N>` 增加编译并发。

### SHRY（`shry` 需要）

SHRY 1.1.8 依赖旧版 pymatgen，**必须单独安装**，不要用 `uv pip install shry` 装进本项目：

```bash
uv python install 3.11
uv tool install --python 3.11 'shry==1.1.8'
shry --help
# 若集群上找不到 shry：export XTALKIT_SHRY_CMD="$(command -v shry)"
```

### tblite（可选）

xtalkit 只负责生成 tblite 作业目录，不自带可执行文件。推荐装在独立的 conda-forge 前缀里
（[安装说明](https://tblite.readthedocs.io/en/stable/installation.html)）：

```bash
MAMBA_ROOT_PREFIX="$HOME/.local/share/micromamba" \
  micromamba create --yes --prefix "$HOME/.local/share/xtalkit/tblite-0.7.0" \
  --channel conda-forge --strict-channel-priority 'tblite=0.7.0'
ln -sfn "$HOME/.local/share/xtalkit/tblite-0.7.0/bin/tblite" "$HOME/.local/bin/tblite"
```

提交作业前要按实际体系确认总电荷和自旋，不要默认 `--charge 0 --spin 0` 总是对的。

## 输出文件

| 命令 | 输出 |
|---|---|
| `build` | 物理 CIF（带对称操作、占据和化学式），可选 XYZ |
| `enumerate` | 默认写到 `<输入名>_enum/`，每个文件是一种有序构型 |
| `shry enum` | `clean_cif/` 是去掉空位后的结构；`manifest.json` 记录本次运行；`raw_shry/` 是原始结果 |
| `ewald` | 排名 CSV；加 `--group` 时另有 `selected/` 和 `rest/` |
| `mark`、`skeleton` | 只用于可视化的 CIF/XYZ |

同名文件会被覆盖，重要任务请显式指定 `-o` 或输出目录。`shry enum` 的输出目录必须是新目录或空目录。

## 常见问题

- **`VIRTUAL_ENV=... does not match`**：当前 shell 激活了别的虚拟环境，先运行 `deactivate`，再用 `uv run`。
- **找不到 `enum.x`**：重新运行 `bash scripts/build_enumlib.sh`。
- **`non-integer stoichiometry`**：在当前超胞大小下，占据数凑不成整数个原子。加大 `--max-cell-size`，或者回头核对占据。
- **空间群对不上**：核对 CIF 里的 H-M 符号、编号、setting 和对称操作是否自洽。程序不会替你猜。
- **SHRY 数量巨大**：回到 `shry count`，检查是否误用了 F/I 心的常规胞、缩放矩阵是否设对。
- **Ewald 报不电中性**：检查氧化态和化学式。程序不会替你补背景电荷。

## 开发

```bash
uv sync --extra enumerate
uv run pytest
uvx ruff check xtalkit tests
```
