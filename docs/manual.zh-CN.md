# xtalkit 入门手册

[English](manual.md) · [返回首页](../README.zh-CN.md)

这本手册面向第一次使用 xtalkit 的人。你只需要会用命令行，知道什么是晶胞和空间群。
按顺序读完前五章，就能从一张论文里的精修表得到一批可以提交计算的有序结构；后面的章节用到时再查。

1. [xtalkit 解决什么问题](#1-xtalkit-解决什么问题)
2. [安装](#2-安装)
3. [从精修表建立 CIF](#3-从精修表建立-cif)
4. [先把无序结构看清楚](#4-先把无序结构看清楚)
5. [生成有序结构](#5-生成有序结构)
6. [用静电能寻找低能结构](#6-用静电能寻找低能结构)
7. [使用 enumlib 和 SHRY](#7-使用-enumlib-和-shry)
8. [给现有的结构文件排序](#8-给现有的结构文件排序ewald)
9. [查看 Wyckoff 位置与交互界面](#9-查看-wyckoff-位置与交互界面)
10. [常见问题](#10-常见问题)

---

## 1. xtalkit 解决什么问题

很多晶体的精修结果里带有**部分占据**。例如 Li₆PS₅Cl 的某个 Li 位置占据数是 0.5，
意思是在整块晶体上平均来看，这些位置有一半放了 Li；还有的位置上 S 和 Cl 各占 0.5，称为**混占位**。
这种平均结构不能直接做 DFT 或分子动力学，因为计算要求每个位置上要么有一个确定的原子，要么空着。

xtalkit 做两件事：把精修表写成 CIF；再把带部分占据的 CIF 变成一个或多个**有序结构**。

```text
精修表 ──build──▶ 无序 CIF ──order──▶ 有序结构 ──▶ DFT / 势函数弛豫
```

它不做结构精修，也不做弛豫。氧化态、超胞大小、哪些原子不能靠得太近，这些是物理判断，需要你给出。

后面会反复用到几个词：

| 词 | 含义 |
|---|---|
| 超胞 | 把晶胞沿若干方向重复。占据数 0.5 要落到整数个原子上，往往需要足够大的胞 |
| 构型 | 超胞里“哪个位置放哪种原子”的一种具体方案 |
| 不等价构型 | 能用空间群操作或平移互相变换的构型算作同一个，只保留一个代表 |
| 简并度 | 一个代表背后有多少个等价构型。做统计平均时用作权重 |
| 静电能（Ewald 能） | 把每个原子当作一个带形式电荷的点电荷算出的周期性库仑能，只用于粗筛 |

## 2. 安装

需要 Git、[uv](https://docs.astral.sh/uv/) 和 Python 3.10 以上（uv 可以代为安装 Python）。

```bash
git clone https://github.com/hydrogen1222/xtalkit.git
cd xtalkit
uv sync --extra enumerate
uv run xtalkit --version
```

`--extra enumerate` 会装上 pymatgen、spglib 和 numba，第 4 到第 8 章都需要它。
如果你只想用 `build` 和查看 Wyckoff 位置，`uv sync` 就够了。

所有命令都在仓库目录里以 `uv run xtalkit ...` 的形式运行。为了简短，下文写成 `xtalkit ...`，
你可以先执行 `source .venv/bin/activate`，之后就能直接这样敲。任何命令后面加 `--help` 都会列出全部参数。

`enumlib` 和 `SHRY` 是两个可选的外部枚举程序，第 7 章再装。前六章不需要它们。

更新到最新版本：

```bash
git pull
uv sync --extra enumerate
```

如果 `git pull` 提示 `uv.lock` 有本地改动，先执行 `git restore uv.lock`。

## 3. 从精修表建立 CIF

以立方的 Li₆PS₅Cl（空间群 216，F-43m）为例。如果你已经有 CIF，可以直接跳到第 4 章。

### 3.1 把表格写成 JSON

仓库里有现成的模板 [examples/argyrodite_template.json](../examples/argyrodite_template.json)，复制一份改数值即可：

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

模板里的数值只用于演示，实际使用时换成你引用的论文数据。

| 精修表中的内容 | JSON 字段 | 说明 |
|---|---|---|
| 空间群 | `sg` | 只写编号。论文的 setting（原点和轴向）需要与标准 setting 一致 |
| a、b、c、α、β、γ | `cell` | 六个都要写，立方晶系也一样 |
| 元素 | `element` | 元素符号本身，如 `Li`，不能写 `Li1` 或 `Li+` |
| x、y、z | `xyz` | 照抄分数坐标，程序会自己判断属于哪个 Wyckoff 位置 |
| Occ 或 SOF | `occ` | 0 到 1，省略时为 1 |

混占位写成两行坐标相同的条目，例如上面原点处的 Cl 和 S。同一位置的占据之和不能超过 1。
Uiso 等位移参数不需要填写。

如果论文只给了 Wyckoff 符号和自由参数，可以写成 `{"element": "S", "wyckoff": "16e", "free": [0.62]}`，
两种写法可以在同一个文件里混用。

### 3.2 运行并核对

```bash
xtalkit build --spec examples/argyrodite_template.json -o LPSC
```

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

这一步值得花两分钟核对：

- **Wyckoff 符号和论文一致吗？** 不一致或显示 `?`，通常是坐标抄错，或者论文用了非标准 setting。
- **化学式对吗？** 它由“多重度 × 占据”算出。出现奇怪的小数时回去检查占据数。程序在这里不检查电中性。
- 用 VESTA 打开 `LPSC.cif` 看一眼。

### 3.3 不写 JSON 的方式

临时试算时可以直接在命令行给出，格式是 `"元素 x y z [占据]"` 或 `"元素 Wyckoff [自由参数] [占据]"`：

```bash
xtalkit build --sg 225 --cell "5.64 5.64 5.64 90 90 90" \
  --atom "Na 4a" --atom "Cl 4b" -o NaCl
```

`--atom` 用 Wyckoff 符号，`--atom-frac` 用分数坐标。`--format cif,xyz` 可以同时输出 XYZ。
`--spec` 不能和这几个命令行参数同时使用。不写 `-o` 时文件名为 `SG225_built.cif` 这样的形式。

## 4. 先把无序结构看清楚

拿到任何一个无序 CIF，第一步都是 `order check`：

```bash
xtalkit order check LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1
```

```text
space group 216; your cell = 4 primitive cell(s)

sites (per primitive cell):
  Li1               12 positions  disordered Li 0.5, Va 0.5
  P1                 1 positions  ordered    P 1
  S1                 4 positions  ordered    S 1
  Cl1/S2             1 positions  disordered Cl 0.5, S 0.5
  S3/Cl2             1 positions  disordered Cl 0.5, S 0.5

composition of your cell: Li24 P4 S20 Cl4
charge of your cell: +0.0000 e

cell sizes (number of primitive cells) with whole atoms: 2, 4, 6, 8, 10, 12, 14, 16 ...

partially occupied positions that are very close (usually not both occupied; see --min-distance):
  Li1 - Li1: 1.90 Å
```

读法如下：

- `sites` 列出每个晶体学位置。`disordered` 的位置才需要做选择，`Va` 表示空位。
- `your cell = 4 primitive cell(s)`：这个 CIF 是面心常规胞，体积等于 4 个原胞。
- `cell sizes`：哪些超胞大小能让每种原子都是整数个。
- 最后一段提醒有些部分占据位置靠得很近。两个相距 1.90 Å 的位置通常不会同时放 Li，
  但程序不知道这一点，需要你用距离规则告诉它。

### 4.1 选超胞

`order` 的各个子命令用同样两种方式指定超胞：

- `--supercell 2 1 1`：**你的 CIF 晶胞**沿三个方向的倍数（也可以给 9 个整数组成矩阵）。默认 `1 1 1`。
- `--volume 4`：由几个**原胞**组成。`count` 和 `list` 会遍历这个大小的所有胞形状（也支持 `--volume 1-4`），
  其他命令取其中最紧凑的一个。

占据数凑不成整数时程序会拒绝。加 `--allow-rounding` 可以取整，但成分会改变，需要自己确认电中性。

### 4.2 填充规则

两条规则可以加在任何生成结构的 `order` 命令上，并且可以重复使用：

- `--min-distance Li-Li:2.2`：两个 Li 的距离不能小于 2.2 Å。
- `--coordination B-O:2.4:3`：每个 B 周围 2.4 Å 内恰好 3 个 O。可以写范围 `1-3`；
  `P-S+O:2.4:3-4` 表示把 S 和 O 合起来数。

规则只是在现有的晶体学位置上挑选方案，不会把原子挪到合理的键长，结构仍然需要弛豫。

### 4.3 有多少种排法

```bash
xtalkit order count LPSC.cif
```

```text
supercell [[1, 0, 0], [0, 1, 0], [0, 0, 1]]: 12,092,857,186,280 inequivalent (1,160,913,732,591,600 before symmetry)
```

这个数用群论直接算出，不需要生成任何结构。仅一个常规胞就有约 $1.2\times10^{13}$ 种不等价构型，
全部算一遍是不可能的。这个数字决定了下一步怎么走。

## 5. 生成有序结构

| 情况 | 用什么 |
|---|---|
| 不等价构型在几千个以内 | `order list`，全部写出 |
| 总数很大，但主要是 Li 造成的 | `order hybrid`，枚举骨架、随机放 Li |
| 需要一批无偏的随机样本 | `order sample` |
| 只想要能量低的几个 | `order lowest`（见第 6 章） |

下面用到第二个例子：面心立方的 Bi₂O₃，O 位占据 0.75，组合很少，适合看清每一步。

```bash
xtalkit build --spec examples/bi2o3_template.json -o Bi2O3
```

### 5.1 全部列出：`list`

```bash
xtalkit order count Bi2O3.cif --volume 4
xtalkit order list  Bi2O3.cif --volume 4 -o Bi2O3_all
```

```text
[OK] 26 structure(s) in Bi2O3_all/ (table: summary.csv)
```

`count` 按胞形状分别计数，合计 36；`list` 写出 26 个，因为它去掉了实际上只是更小晶胞重复的结构。

`--pick 5` 从完整列表里随机挑 5 个。为防止误操作，超过 10000 个时拒绝写出，可用 `--limit` 调整。

### 5.2 随机抽样：`sample`

```bash
xtalkit order sample LPSC.cif --supercell 1 2 3 -n 20 --seed 1 \
  --min-distance Li-Li:2.2 -o LPSC_random
```

这会在 312 个原子的超胞里取 20 个互不等价且满足距离规则的随机构型。相同的 `--seed` 给出相同的结果。

### 5.3 枚举骨架，Li 随机：`hybrid`

很多快离子导体的难点在于：骨架（阴离子混占位等）的组合不多，可移动离子的组合却极多。
`hybrid` 把前者全部列出，再在每个骨架里随机放若干种 Li 排布：

```bash
xtalkit order hybrid LPSC.cif --random Li -n 5 --min-distance Li-Li:2.2 -o LPSC_hybrid
```

这个胞里 S/Cl 骨架只有 2 种不等价排法，每种配 5 个 Li 排布，得到 10 个结构。
`summary.csv` 的 `weight` 列是做平均时的权重。骨架本身也列不完时，加 `--frameworks 20` 只随机抽 20 个骨架。
使用距离或配位规则时，权重是近似值：它没有计入不同骨架下合法 Li 排法数目的差别。

### 5.4 输出目录里有什么

每个生成结构的命令都要求一个新的或空的输出目录（`-o`），里面是：

- 结构文件，默认 POSCAR 格式（`.vasp`），`--format cif` 换成 CIF；
- `summary.csv`：每个结构对应的超胞、简并度，有电荷时还有静电能；
- `manifest.json`：这次运行的输入和参数，便于日后复现。

## 6. 用静电能寻找低能结构

给出形式电荷后，程序可以计算每个构型的 Ewald 静电能

$$
E=\frac{1}{2}\,\sum_{\mathbf{n}}{}^{\prime}\sum_{i,j}\frac{q_i\,q_j}{4\pi\varepsilon_0\,\lvert\mathbf{r}_{ij}+\mathbf{n}\rvert}
$$

其中 $\mathbf{n}$ 遍历所有周期平移矢量，撇号表示 $\mathbf{n}=0$ 时不计 $i=j$（实际用 Ewald 方法收敛这个周期性求和）。它计算很快，适合从大量构型里挑出候选，
但它**不是 DFT 能量**：没有考虑极化、共价成键和弛豫。价态相同的元素，例如都是 −2 的 O 和 S，
在这个模型里完全无法区分。候选结构最后仍要用 DFT 或可靠的势函数弛豫和比较。

`list` 和 `hybrid` 加上 `--charges` 会把能量写进 `summary.csv`。`sample` 加上 `--charges` 后，
会给全部样本打分，只保留能量最低的 `--keep` 个（默认 100），同时输出全部能量 `energies.csv`。

### 6.1 模拟退火：`lowest`

组合数很大时，随机抽样很难碰到低能结构。`lowest` 用模拟退火搜索：

```bash
xtalkit order lowest LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 --jobs 0 -o LPSC_low
```

```text
lowest energy reached by 23 of 32 restarts
最低静电能: -897.897 eV
[OK] 10 structure(s) in LPSC_low/ (table: summary.csv)
```

它的做法是这样的。一条**链**从一个成分正确的随机构型出发，每一步交换两个位置上的原子（或原子与空位），
能量下降就接受，能量上升则以概率

$$
p=\exp(-\Delta E/T)
$$

接受，其中“温度” $T$ 从 2.0 eV 逐步降到 0.02 eV。前期容易跳出局部极小，后期逐渐停在低能处。
默认独立运行 32 条链（`--restarts`），每条链的步数为 $\max(20000,\ 1000\times N_\text{无序位置})$（`--steps`）。
`--jobs 0` 使用全部 CPU 核心，不影响结果。

上面“32 条链里有 23 条到达了同一个最低能量”是一个可信度指标。如果只有 1 条到达，说明搜索还很不充分。

`lowest` 保留下来的几个结构可能能量完全相同（对称性不等价但静电能简并）。
如果想要能量**互不相同**的前几名，用 `top` 重放对应的链，不需要重新搜索全部：

```bash
xtalkit order top LPSC.cif --from LPSC_low -n 5 --jobs 0 -o LPSC_top
```

这里的 CIF 必须和 `lowest` 用的是同一个，并建议在同一版本、同一台机器上运行。

### 6.2 收敛测试：`converge`

模拟退火没有办法证明找到了全局最低。能检查的是：换随机种子、加长搜索后，结果是否还在变化。
`converge` 自动完成这件事：

```bash
xtalkit order converge LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 --jobs 0 -o LPSC_converged
```

```text
          步数    种子    最低静电能 (eV)  高出 (meV/atom)  到达该最低值的链
         56000       0         -897.897             0.00  23/32
         56000       1         -897.897             0.00  26/32
         56000       2         -897.897             0.00  22/32
        168000       0         -897.897             0.00  31/32
        ...
        504000       2         -897.897             0.00  32/32

收敛判断（阈值 1 meV/atom）:
  [通过] 最大步数下，不同种子的最低能量之差: 0.00 meV/atom
  [通过] 最后两次加大步数，最低能量的变化: 0.00 meV/atom
[OK] 已收敛：结果可重复。这不证明它是全局最低。
```

两条标准必须同时满足：

1. 在最大步数下，不同种子找到的最低能量之差不超过阈值；
2. 最大的三档步数之间，最低能量的变化不超过阈值。只比较两档不够，搜索可能碰巧停滞一次。

阈值用 `--tolerance` 修改，单位 meV/atom。每档步数默认乘 3（`--factor`），
种子数为 3（`--seeds`），步数上限为起始值的 100 倍（`--max-steps`）。
输出目录里除了低能结构，还有 `convergence.csv` 和一张收敛图 `convergence.png`。

上面的例子是一个常规胞，很容易收敛。超胞越大越难：同样的体系用 `--supercell 1 2 3`，
到 300 万步仍可能判为未收敛。这时程序会明确警告，结构照常写出，你可以提高 `--max-steps` 继续。

### 6.3 比较已经跑过的结果：`compare`

如果之前已经用不同种子或步数跑过几次 `lowest`，可以直接比较：

```bash
xtalkit order compare LPSC_low_seed0 LPSC_low_seed1 LPSC_low_long
```

它只接受 `lowest` 的输出目录，并且要求 CIF、超胞、电荷和规则完全相同。

### 6.4 可选：用 GOAC 交叉检查

[GOAC](https://iffgit.fz-juelich.de/k.koester/goac) 是另一个独立开发的点电荷能量优化器（MIT 许可证）。
xtalkit 不包含它的代码，只调用你自己克隆并编译的版本。使用它的结果请引用
K. Köster, T. Binninger, P. Kaghazchi, *npj Comput. Mater.* **11**, 202 (2025),
[doi:10.1038/s41524-025-01690-7](https://doi.org/10.1038/s41524-025-01690-7)。

编译一次即可（需要 gfortran，`XTALKIT` 改成你的 xtalkit 目录）：

```bash
XTALKIT=$HOME/xtalkit
git clone https://iffgit.fz-juelich.de/k.koester/goac.git ~/goac
cd ~/goac/GOAC
for m in GOAC ABCEwald; do
  FC=gfortran uv run --project $XTALKIT --extra enumerate --with meson --with ninja \
    python -m numpy.f2py -c $m.f90 -m $m --backend meson --dep openmp
done
```

然后回到 xtalkit 目录运行：

```bash
xtalkit order goac LPSC.cif --goac-dir ~/goac --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 -n 8 -o LPSC_goac
```

GOAC 不认识距离和配位规则，xtalkit 只能在事后检查，`summary.csv` 的 `obeys_rules` 列给出结果。
规则复杂时它的低能结构可能全部不合格。`--supercell` 在这里只支持对角形式。
默认求解器每条链走 1000 万步，大体系耗时很长，可用 `--goac-options` 传入 GOAC 的选项文件修改。

## 7. 使用 enumlib 和 SHRY

`order` 自带的枚举器（`native`）对多数情况已经够用。[enumlib](https://github.com/msg-byu/enumlib) 和
[SHRY](https://github.com/shry-project/SHRY) 是两个被广泛使用的独立程序，适合在发表结果前做交叉验证，
或者沿用课题组已有的流程。

### 7.1 安装

enumlib 需要从源码编译：

```bash
sudo apt install gfortran make git
bash scripts/build_enumlib.sh        # 安装到 ~/.local/share/xtalkit/bin/
```

xtalkit 会自动在该目录寻找，也可以用环境变量 `XTALKIT_ENUMLIB_BIN` 指定别处。
脚本默认使用固定的 enumlib 版本，`ENUMLIB_REF` 和 `XTALKIT_BUILD_JOBS` 可以改版本和编译并发数。

SHRY 依赖旧版 pymatgen，**必须装在独立环境里**，不要装进本项目：

```bash
uv tool install --python 3.11 'shry==1.1.8'
shry --help
```

如果 xtalkit 找不到它，设置 `export XTALKIT_SHRY_CMD="$(command -v shry)"`。

### 7.2 作为 `order` 的引擎使用

这是最简单的用法，输入、规则和输出格式都与前面一致，只是换一个 `--engine`：

```bash
xtalkit order list Bi2O3.cif --supercell 1 1 1 --engine enumlib -o Bi_enumlib
xtalkit order list Bi2O3.cif --supercell 1 1 1 --engine shry    -o Bi_shry
```

`crosscheck` 让三个程序做同一个问题，并逐一比较得到的结构集合：

```bash
xtalkit order crosscheck Bi2O3.cif --supercell 1 1 1
```

```text
Burnside count: 3
[OK] enumlib: 3 structure(s), 3 distinct, matches the Burnside count
[OK] shry: 3 structure(s), 3 distinct, matches the Burnside count
[OK] identical sets from native, enumlib, shry
```

距离和配位规则是 xtalkit 在结果上做的过滤，enumlib 和 SHRY 本身并不知道。
无序位置很多时 enumlib 可能长时间跑不完（`--timeout` 默认 600 秒），换 `native` 或 `shry`。

### 7.3 自己动手运行外部程序

如果你想查看或修改传给 enumlib、SHRY 的输入文件：

```bash
xtalkit order export Bi2O3.cif --engine enumlib --supercell 1 1 1 -o job
export PATH="$HOME/.local/share/xtalkit/bin:$PATH"   # 让脚本找到 enum.x
cat job/run.sh
(cd job && sh run.sh)
xtalkit order screen Bi2O3.cif job --supercell 1 1 1 --charges Bi:3 O:-2 -o screened
```

`screen` 把结果读回来，核对成分、去重、应用规则并按能量排序。它也接受单个的 POSCAR 或 CIF 文件，
但只能识别原子仍在理想位置上的结构，弛豫后的结构读不回来。

### 7.4 `enumerate`：直接调用 enumlib

`enumerate` 是一条更早的独立命令，按原胞倍数范围一次枚举多个大小：

```bash
xtalkit enumerate Bi2O3.cif --max-cell-size 4 --output-dir Bi_enum
```

这会得到 28 个结构（2 倍胞 2 个，4 倍胞 26 个）。几点需要注意：

- `--min-cell-size`、`--max-cell-size` 是**原胞**体积的倍数，默认 1 到 2。
- `--max-structures` 只限制写出的数量，不会缩短搜索时间；限时用 `--timeout`，单位是**分钟**。
- 占据数在所选大小下凑不成整数时，程序会在运行前拒绝。不要用 `--skip-preflight` 绕过，
  这种输入可能让 enumlib 耗尽内存。

### 7.5 `shry`：分步、可审计的 SHRY 流程

当一次枚举的结果要用于发表，需要留下完整记录时，使用 `xtalkit shry`。它分四步，每一步都可以停下来检查：
`prepare`（整理输入）、`count`（只计数）、`enum`（生成）、`verify`（复核），另有可选的 `postprocess`。

它处理的就是 CIF 里给出的那个晶胞（可用 `--scaling-matrix` 放大），不会自动转成原胞。
下面用 Bi₂O₃ 走一遍：

```bash
xtalkit shry prepare Bi2O3.cif --out ready.cif \
  --parent-spacegroup 225 --target-formula Bi4O6

xtalkit shry count ready.cif --out count.json
```

```text
[OK] SHRY count-only: 3
```

`--target-formula` 是实际枚举晶胞去掉空位后的**完整化学式**，不会自动约分：
这个胞里是 4 个 Bi 和 6 个 O，所以写 `Bi4O6`。`--parent-spacegroup` 是你预期的母相空间群，
检测结果与之不符时程序会停下来。如果精修的小数需要取成理想分数，用
`--set-occupancy "Li1:11/16 M1:Ge1/2P1/2"` 明确写出来（冒号前是 CIF 里的原子标签）。

确认数量可以接受后，把它原样填给 `--expect-count`：

```bash
xtalkit shry enum ready.cif --expect-count 3 --target-formula Bi4O6 \
  --write-cif --write-poscar --out SHRY_run

xtalkit shry verify SHRY_run --target-formula Bi4O6
```

```text
[OK] SHRY enumerated 3 structure(s); wrote 3 clean CIF(s) and 3 POSCAR(s).
[OK] SHRY verify passed for 3 structure(s).
```

`SHRY_run/` 里的内容：

| 位置 | 内容 |
|---|---|
| `clean_cif/`、`poscar/` | 去掉空位后的有序结构 |
| `raw_shry/` | SHRY 的原始输出 |
| `input/` | 输入副本、执行的命令和 SHRY 环境版本 |
| `checks/` | 计数和验证报告 |
| `manifest.json` | 本次运行的总记录 |

实际生成数与 `--expect-count` 不一致时程序会报错并保留现场，换一个新目录重试即可。
`verify` 还可以加 `--symprec-list 1e-4 1e-3 1e-2`，检查结论是否依赖对称容差。
`--write-degeneracy` 只在缩放矩阵行列式为 1、且 CIF 声明的空间群与检测结果一致时可用。

可选的后处理：

```bash
# 按某两种元素的最短距离列表
xtalkit shry postprocess SHRY_run --shortest-distance --pair O O
# 按静电能排序
xtalkit shry postprocess SHRY_run --ewald --ewald-charges Bi:3 O:-2
# 生成 tblite 作业目录和 Slurm 数组脚本
xtalkit shry postprocess SHRY_run --write-tblite --write-slurm
```

tblite 需要另外安装（例如用 conda-forge 装 `tblite=0.7.0`）。提交前检查生成脚本里的总电荷 `--charge`
和未成对电子数 `--uhf`，默认值只代表中性单重态。

不要用 `shry --sample` 当随机抽样：它取的是搜索树里最先出现的一批结构，彼此非常相似。
需要随机样本时用 `order sample`。

## 8. 给现有的结构文件排序：`ewald`

手里已经有一批有序结构（任何来源）时，可以单独按静电能排序：

```bash
xtalkit enumerate Bi2O3.cif --min-cell-size 4 --max-cell-size 4 --output-dir Bi_size4
xtalkit ewald Bi_size4 --charges Bi:3 O:-2 --top-n 3 --group --group-dir ewald_results
```

```text
Ranked 26 structure(s) by Ewald energy (lowest first):
  Rank  File                             Formula        N     Ewald E (eV)
  ----- -------------------------------- -------------- ----- ----------------
  1     Bi2O3_024.cif                    Bi2O3          10    -289.039850
  2     Bi2O3_008.cif                    Bi2O3          10    -288.222076
  3     Bi2O3_018.cif                    Bi2O3          10    -287.111174

Wrote ranking CSV: ewald_results/ranking.csv
Grouped into: ewald_results/selected and ewald_results/rest
```

- 只有原子数相同的结构才能按总能量比较。成分相同、大小不同时用 `--per-atom`。
- 氧化态用 `--charges` 明确给出；`--guess` 让 pymatgen 猜，需要自己复核。结构必须电中性。
- `--group` 把前 `--top-n` 个**复制**到 `selected/`，其余放到 `rest/`；加 `--move` 才会移动原文件。
- 目录是一层子目录、每个子目录里放结构时，加 `--layout nested`。

## 9. 查看 Wyckoff 位置与交互界面

```bash
# 列出 216 号空间群的全部 Wyckoff 位置
xtalkit info --sg 216

# 在现有 CIF 上用虚原子标出 4a 和 48h，便于在 VESTA 里辨认
xtalkit mark LPSC.cif --sg 216 --wyckoff 4a,48h -o marked

# 只画出空间群的位置骨架，不需要真实结构
xtalkit skeleton --sg 216 --wyckoff all --cell "9.86 9.86 9.86 90 90 90" -o skeleton

# 检查内置的 230 个空间群数据是否完整
xtalkit fetch
```

`mark` 和 `skeleton` 生成的文件带有 `visualization_only` 标记，**只用于观察**，不能拿去计算。
`mark` 默认叠加虚原子，`--mode replace` 改为替换原有原子，`--map "4a:Xe,16e:Kr"` 指定用什么元素表示。

不带子命令运行 `xtalkit` 会进入菜单式的交互界面，可以完成空间群查询、标记、建模、骨架、
`enumerate` 和 `ewald`。`order` 和 `shry` 只能在命令行里用。

## 10. 常见问题

**安装与环境**

| 现象 | 处理 |
|---|---|
| `VIRTUAL_ENV=... does not match` | 当前激活着别的虚拟环境，先 `deactivate` |
| 找不到 `enum.x` | 运行 `bash scripts/build_enumlib.sh`；手动执行 `run.sh` 时还要把它的目录加进 `PATH` |
| 找不到 `shry` | 按 7.1 节安装，或设置 `XTALKIT_SHRY_CMD` |

**建立 CIF**

| 现象 | 处理 |
|---|---|
| `total occupancy ... exceeds 1.0` | 同一位置占据之和大于 1。常见于四舍五入后的精修值（如 0.385 + 0.616），手动归一化 |
| `unit cell is inconsistent` | 晶胞参数与晶系不符，例如立方晶系写了 a ≠ c |
| `Invalid Wyckoff label` | 标签要写完整，如 `16e` |
| `Unknown element` | 只写元素符号，不带编号和价态 |
| Wyckoff 显示 `?` | 坐标对不上任何位置，检查抄写、空间群编号和 setting |

**生成结构**

| 现象 | 处理 |
|---|---|
| `occupancies do not give whole atoms` | 换一个超胞大小，`order check` 会列出可行的大小 |
| `more than --limit` | 组合太多，改用 `sample`、`hybrid` 或 `lowest` |
| 结构里两个 Li 靠得极近 | 加 `--min-distance Li-Li:2.2` 之类的规则 |
| Ewald 报电荷不平衡 | 核对氧化态和化学式，程序不会自动补背景电荷 |

**结果怎么用。** 静电能低的结构只是候选。论文里建议写明超胞、成分、填充规则、构型来源
（全部枚举、随机抽样或退火搜索）和收敛情况，保留 `manifest.json`，并用 DFT 或势函数弛豫后再比较能量。

---

代码的算法说明和验证依据见 [无序引擎说明](dev/disorder-engine.md)。运行测试：

```bash
uv sync --extra enumerate
uv run pytest
```
