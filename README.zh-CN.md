# xtalkit

[English README](README.md) · **[入门手册](docs/manual.zh-CN.md)**

把论文里的精修表变成 CIF，再把带部分占据的 CIF 变成可以拿去计算的有序结构。

```text
精修表 ──build──▶ 无序 CIF ──order──▶ 有序结构 ──▶ DFT / 势函数弛豫
```

## 安装

需要 Git、[uv](https://docs.astral.sh/uv/) 和 Python 3.10 以上。

```bash
git clone https://github.com/hydrogen1222/xtalkit.git
cd xtalkit
uv sync --extra enumerate
uv run xtalkit --version
```

## 五分钟上手

```bash
# 从精修数据建立 CIF
uv run xtalkit build --spec examples/argyrodite_template.json -o LPSC
# 看清楚哪里无序、超胞该多大
uv run xtalkit order check LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1
# 数一数有多少种排法
uv run xtalkit order count LPSC.cif
# 搜索静电能低的有序结构
uv run xtalkit order lowest LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 --jobs 0 -o LPSC_low
```

每一步的含义、输出怎么看、其他用法，都在[入门手册](docs/manual.zh-CN.md)里。

## 命令一览

| 命令 | 用途 | 手册章节 |
|---|---|---|
| `build` | 用精修数据建立 CIF | 第 3 章 |
| `order` | 把无序结构变成有序结构：检查、计数、列举、抽样、找低能、收敛测试 | 第 4–6 章 |
| `enumerate` | 直接调用 enumlib 枚举 | 第 7 章 |
| `shry` | 分步、可审计的 SHRY 枚举 | 第 7 章 |
| `ewald` | 给一批有序结构按静电能排序 | 第 8 章 |
| `info` | 查询空间群的 Wyckoff 位置 | 第 9 章 |
| `mark` | 在 CIF 上标出 Wyckoff 位置（仅用于观察） | 第 9 章 |
| `skeleton` | 画出空间群的位置骨架（仅用于观察） | 第 9 章 |
| `fetch` | 检查内置空间群数据 | 第 9 章 |

任何命令加 `--help` 查看全部参数；不带子命令运行 `uv run xtalkit` 进入交互界面。

## 开发

```bash
uv sync --extra enumerate
uv run pytest
uvx ruff check xtalkit tests
```

算法与验证依据见[无序引擎说明](docs/dev/disorder-engine.md)。
