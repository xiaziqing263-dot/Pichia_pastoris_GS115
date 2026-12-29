# GS115 代谢模型分析工具 — 使用说明

基于 COBRApy 对 *Pichia pastoris* GS115 基因组规模代谢模型（GEM）做 FBA 分析。
原项目依赖 MATLAB + COBRA Toolbox + RAVEN，但模型文件（SBML）可直接用 Python 读取，
**无需 MATLAB**。

> 配套文档：`STRAIN_ENGINEERING.md` — GH11 木聚糖酶分泌表达菌株改造方案（限速代谢物分析结论、候选靶点与诊断验证路径）。
> 外源蛋白分泌通路分析用 `heterologous_protein.py`（见 §4.9）。

---

## 1. 环境准备

```bash
pip install cobra      # COBRApy 0.32.1, 自动带 libsbml / optlang / swiglpk
python3 --version      # 需要 Python 3.8+
```

验证：

```bash
cd "/workspace/Pichia_pastoris_GS115"
python3 analyze_model.py fba
```

---

## 2. 模型文件

| 文件 | 内容 |
|---|---|
| `ModelFiles_xml/iLC915.xml` | 基础模型：1485 反应 / 1364 代谢物 / 915 基因 |
| `ModelFiles_xml/ihGlycopastoris.xml` | 增加 N-糖基化途径：1595 反应 / 1443 代谢物 / 915 基因 |
| `ModelFiles_txt/*.txt` | RAVEN 文本格式（本工具不使用） |
| `ComplementaryScripts/*.m` | 建模辅助 MATLAB 脚本，**需要 MATLAB，当前环境不可直接运行** |

日常代谢分析（FBA、敲除、通量）只用 XML 模型即可，不需要那两个 `.m` 脚本。

---

## 3. 培养基设置机制（重要）

模型中碳源由独立的 `Uptake of X` 反应控制，**默认条件是葡萄糖限量**：

| 反应 | 边界 | 说明 |
|---|---|---|
| `r1145` Uptake of alpha-D-Glucose | `[0, 1]` | **默认碳源**，上限 1 mmol/gDW/h |
| `r1158` uptake of methanol | `[0, 0]` | 默认关闭，需手动开启 |
| `r1148` uptake of glycerol | `[0, 0]` | 默认关闭 |
| `r1164` Uptake of Orthophosphate | `[0, 1000]` | 磷酸盐，默认已开放 |
| `r1159` Uptake of NH3 | `[0, 1000]` | 氮源，默认已开放 |
| `r1160` uptake of O2 | `[0, 1000]` | 氧气，默认全开（无限量） |

**所以不设置碳源时，跑出来的是"葡萄糖限量"条件下的结果（μ ≈ 0.080 h⁻¹），
和甲醇/甘油实验完全不对应。**

甲醇代谢通路已验证完整：AOX（`r91`，GPR: `PAS_chr4_0821 or PAS_chr4_0152`）、
XuMP 同化（`r320` DAS）、FDH 异化（`r149`）、catalase 清 H₂O₂（`r99`）。

---

## 4. 子命令

所有子命令共享以下通用参数：

| 参数 | 说明 |
|---|---|
| `--model` | 模型文件名，默认 `iLC915.xml` |
| `--carbon-source` | 唯一碳源：`glucose` / `methanol` / `glycerol` / `acetate` / `mannitol` / `sorbitol` |
| `--uptake` | 碳源最大摄取速率，mmol/gDW/h |
| `--medium` | `minimal`（默认）或 `complex`（含酵母粉/蛋白胨） |
| `--aa-uptake` | 复合培养基中每种氨基酸的摄取上限，默认 0.05 mmol/gDW/h |

### 4.1 `fba` — 基础通量平衡分析

```bash
python3 analyze_model.py fba
python3 analyze_model.py fba --carbon-source methanol --uptake 3
python3 analyze_model.py fba --model ihGlycopastoris --carbon-source methanol --uptake 3
```

输出：求解状态、目标反应、最优生长速率、主要交换通量（前 15）。

### 4.2 `exchange` — 交换反应通量

```bash
python3 analyze_model.py exchange --carbon-source methanol --uptake 3 --top 30
```

输出：所有交换反应的代谢物名称与通量，正值表示分泌、负值表示摄取。

### 4.3 `reaction` — 按关键词查反应通量

```bash
python3 analyze_model.py reaction glucose --carbon-source methanol --uptake 3
python3 analyze_model.py reaction methanol --carbon-source methanol --uptake 3
python3 analyze_model.py reaction synthase
```

匹配反应 ID 和名称，按通量绝对值排序输出。

### 4.4 `knockout` — 单基因敲除必需性分析

```bash
python3 analyze_model.py knockout --limit 100
python3 analyze_model.py knockout --carbon-source methanol --uptake 3 --medium complex
python3 analyze_model.py knockout --cutoff 0.3 --show 30
```

| 参数 | 说明 |
|---|---|
| `--limit` | 只分析前 N 个基因（全部 915 个约需数分钟） |
| `--cutoff` | 生长抑制判定比例，默认 0.5（敲除后生长下降超 50% 记为显著） |
| `--show` | 显示多少条显著降低记录 |

分类：生长 < 1e-6 → **必需基因**；下降超过 cutoff 但未致死 → **显著抑制**。

### 4.5 `two-stage` — 两阶段培养模拟

对应实验流程：第 1 天甘油长菌体 → 第 2 天起甲醇诱导。

```bash
python3 analyze_model.py two-stage --medium complex --aa-uptake 0.05 \
        --gly-uptake 3.5 --uptake 3.0 --glycerol-conc 12.6 \
        --biomass-start 0.1 --hours 24
```

| 参数 | 说明 |
|---|---|
| `--gly-uptake` | 阶段1 甘油摄取速率，默认 3.5（≈ μ 0.16 h⁻¹） |
| `--glycerol-conc` | 初始甘油浓度 g/L，默认 12.6（= 10 mL/L） |
| `--biomass-start` | 阶段1 初始细胞密度 gDW/L，默认 0.1 |
| `--hours` | 阶段1 时长 h，默认 24 |
| `--uptake` | 阶段2 甲醇摄取速率，默认 3.0 |

输出内容：
1. 两阶段各自的生长速率与关键通量（AOX / DAS / FDH / catalase / O₂ / CO₂）
2. **甘油耗尽分析**——判断能否在第 1 阶段内耗尽（残留甘油会阻遏 AOX1，导致诱导失败）
3. 两阶段通量对比（诱导期耗氧变化、同化/异化比）

### 4.6 `timeline` — 4 天培养时间线模拟

对应实验流程：**第 1 天甘油长菌体 → 第 2/3 天各补加一次甲醇 → 第 4 天收获测酶活/蛋白量**。

```bash
python3 analyze_model.py timeline --medium complex --aa-uptake 0.05 \
        --gly-uptake 3.5 --uptake 3.0 --meoh-dose 14.4 --n-doses 2 --otr 20
```

| 参数 | 说明 |
|---|---|
| `--gly-uptake` | 阶段1 甘油摄取，默认 3.5 |
| `--glycerol-conc` | 初始甘油 g/L，默认 12.6 |
| `--biomass-start` | 初始细胞密度 gDW/L，默认 0.1 |
| `--meoh-dose` | 每次补加甲醇后的浓度 g/L，默认 14.4（80 μL 的 20% 甲醇加入 880 μL） |
| `--n-doses` | 甲醇补加次数，默认 2（第 2、3 天） |
| `--otr` | 氧传递速率 mmol O₂/L/h，默认 20（微孔板 10~30，摇瓶 30~60） |

输出内容：
1. 每天的生物量变化，以及**限制因素判定**（碳源 or 供氧）
2. 甘油是否在第 1 天耗尽（残留会阻遏 AOX1）
3. **切甲醇后供氧瓶颈提醒**——诱导期耗氧比甘油期高约 54%，
   同样供氧下可维持的生物量会下降
4. 诱导期代谢状态（AOX / DAS / catalase / 同化异化比）
5. 蛋白合成的资源成本（氨基酸、ATP，及折合 mg 蛋白/gDW）

**实测输出示例**（complex, aa=0.05, OTR=20）：

```
供氧上限 : 阶段1 6.87 / 阶段2 4.45 gDW/L
第1天 甘油 : 0.10 -> 6.87 gDW/L (碳源上限 8.92, 供氧上限 6.87), 限制因素=供氧
             甘油约 19.9 h 耗尽 ✅ 第2天可切甲醇
第2天 甲醇 : 6.87 → 超出诱导期供氧上限 4.45 ⚠️
             切甲醇后耗氧 2.91 → 4.50 mmol/gDW/h，需提高转速或降低装液量
第3天 甲醇 : 4.45 gDW/L → 已达供氧上限, 不再增长
第4天 收获 : 预期细胞密度 4.45 gDW/L (供氧限制, 非碳源限制)
```

蛋白合成资源成本：每 gDW 细胞蛋白需 **3.34 mmol 氨基酸**（约 43 mg 蛋白/gDW）
+ 约 **13.3 mmol ATP**（按 4 ATP/肽键估算）。

> ⚠️ 关于"第 4 天能测到多少蛋白"：模型只能给出**原料成本下限**。
> 外源蛋白实际产量还受 mRNA 稳定性、翻译效率、折叠、分泌能力、蛋白降解影响，
> GEM 完全无法刻画。模型的通用蛋白代谢物 `m1302`/`r1166` 通路是断的（通量恒为 0），
> 也不适合做产量预测。

### 4.7 `sensitivity` — 敏感性分析

由于复合培养基的刻画是近似的（`--aa-uptake` 本质是拟合参数），
需要通过扫描确认结论是否随参数翻转。

```bash
# 只做通量扫描
python3 analyze_model.py sensitivity --carbon-source methanol --uptake 3 \
        --values 0,0.02,0.05,0.1,0.2

# 同时做基因必需性敏感性（较慢）
python3 analyze_model.py sensitivity --carbon-source methanol --uptake 3 \
        --values 0,0.05,0.1 --genes 915
```

| 参数 | 说明 |
|---|---|
| `--values` | 扫描的 aa-uptake 值，逗号分隔 |
| `--genes` | 同时做必需性敏感性，分析前 N 个基因（0 = 只做通量） |

### 4.8 `shadow` — 限速代谢物（影子价格）分析

读最优解处的代谢物影子价格：**正值 = 该代谢物在最优解处是瓶颈（增加供给可提升目标函数）**，
**负值 = 该代谢物有余（减少供给 / 增加消耗反而有利）**。

不指定条件时默认对比三个条件（甲醇+复合 aa=0.05 / 甲醇+最小 / 甘油+复合 aa=0.05），
并输出"正影子价格在三种条件下都排进前 N"的一致信号表；指定 `--carbon-source` 等参数时只跑单条件。

```bash
python3 analyze_model.py shadow                      # 三条件对比
python3 analyze_model.py shadow --top 8              # 每组只显示前 8
python3 analyze_model.py shadow --carbon-source methanol --uptake 3 --medium complex
python3 analyze_model.py shadow --no-compare         # 只按 --carbon-source/--medium 跑单条件
```

| 参数 | 说明 |
|---|---|
| `--top` | 正/负两组各显示前 N 个（默认 15） |
| `--min-abs` | 影子价格绝对值阈值（默认 1e-6），过滤数值噪声 |
| `--no-compare` | 不做三条件对比（等价于单条件模式） |

**实际输出（三条件一致信号，`--top 15`）**

```
=== 三条件一致的缺乏信号 (正影子价格, 均排进各自前 15): 11 个 ===
  代谢物      名称                        区室              甲醇+复合           甲醇+最小           甘油+复合
  m1375    (9Z)-hexadecenoyl-CoA     C_c         1.86(#1 )       1.24(#1 )       1.32(#1 )
  m1374    (9Z)-hexadecenoic acid    C_c         1.50(#2 )       1.05(#2 )       1.06(#2 )
  m849     UDP-N-acetyl-D-glucosami  C_r         0.49(#3 )       0.48(#3 )       0.51(#3 )
  m1031    Pantetheine 4'-phosphate  C_c         0.40(#6 )       0.32(#5 )       0.31(#8 )
  m815     G00144                    C_c         0.37(#11)       0.31(#6 )       0.36(#4 )
  m632     Acyl-carrier protein      C_c         0.41(#4 )       0.22(#8 )       0.31(#6 )
  m591     Acyl-carrier protein      C_m         0.41(#5 )       0.22(#10)       0.31(#7 )
  m593     Acetyl-[acyl-carrier pro  C_m         0.38(#8 )       0.20(#12)       0.28(#11)
  m633     Acetyl-[acyl-carrier pro  C_c         0.38(#7 )       0.20(#13)       0.28(#10)
  m634     Malonyl-[acyl-carrier pr  C_c         0.37(#9 )       0.19(#14)       0.28(#12)
  m592     Malonyl-[acyl-carrier pr  C_m         0.37(#10)       0.19(#15)       0.28(#13)
```

**怎么读（三条必读）**

1. **数值会浮动**：影子价格是 LP 对偶变量，最优解简并时同一条件多次求解会有 ±20% 级浮动
   （如甲醇+复合下 C16:1-CoA 在 1.45–1.97、ACP 在 0.26–0.44 之间），**只信排序与符号**，不要引用定值。
2. **`m849` UDP-GlcNAc [ER] 是模型缺口**：模型只有胞质池 m447 与 ER 池 m849、二者之间无转运反应，
   ER 池仅出现在消耗反应 `r459` 中，影子价格为正属化学计量缺陷，输出里已标 `[!模型缺口]`，不作靶点依据。
3. **只给线索，不给幅度**：基础 GEM 不受酶容量约束，过表达不改变最优解；要预测幅度需 ecGEM。

完整解读与对应靶点见 `STRAIN_ENGINEERING.md` 第 2.4 / 4 节。

---

### 4.9 `heterologous_protein.py` — 外源蛋白分泌通路分析

独立脚本（不在 `analyze_model.py` 里）。**做外源蛋白必须用 `ihGlycopastoris.xml`**，
`iLC915.xml` 没有任何外源蛋白反应（脚本会拒绝并提示）。

**子命令 1：`builtin` — 内置 6 个模型蛋白的 3 种分泌出口**

```bash
python3 heterologous_protein.py builtin --carbon-source methanol --uptake 3
python3 heterologous_protein.py builtin --carbon-source glycerol --uptake 3.5 --medium complex
```

真实输出（甲醇 q=3，最小培养基，节选）：

```
蛋白          出口             v_max(mmol/gDW/h)   mg/gDW/h    g/g 碳源
Alb-Redhill 未糖基化                     0.00068       47.1     0.490
Alb-Redhill (GlcNAc)2Man9             0.00066       46.1     0.480
Alb-Redhill 复合型糖链                    0.00066       45.9     0.478
            [610 aa, 69.55 kDa]
INF         未糖基化                     0.00213       47.6     0.496
...
```

内置 6 个蛋白（Alb-Redhill / INF / hIL4 / chy / epo / PGHS）各 3 条出口：
`未糖基化`、`(GlcNAc)2Man9`（高甘露糖型）、`复合型糖链`（人源化 (GlcNAc)4Man3Gal2Sial2）。
甲醇 q=3 下全部可通（v = 0.0006–0.0027 mmol/gDW/h），**通路本身没有断点**。

**子命令 2：`add` — 按序列添加自定义蛋白（如 GH11 木聚糖酶）**

```bash
python3 heterologous_protein.py add --name XynA --fasta xynA.fasta \
        --carbon-source methanol --uptake 3
python3 heterologous_protein.py add --name XynA --sequence MKVSAV... --glyco-sites 2
```

自动新增 4~5 个反应（ID 前缀 `HET_<NAME>_`，幂等可重跑）：

| 反应 | 化学计量 | 说明 |
|---|---|---|
| `HET_*_syn` | 氨基酸(按序列计数) + 4n ATP → 蛋白_c + 4n ADP + Pi | 照内置 `r2001`；4 ATP/残基 |
| `HET_*_er_transport` | 蛋白_c ⇌ 蛋白_er | 胞质 → ER |
| `HET_*_glycosylation` | 蛋白_er + k×m978 → 蛋白_er_gly + k×m859 | 可选，`--glyco-sites k` |
| `HET_*_secretion` | 蛋白_er(或 _er_gly) → 蛋白_e | 胞外 |
| `HET_*_exchange` | 蛋白_e → (边界) | 目标函数 |

真实输出（109 aa 占位序列）：

```
=== 自定义外源蛋白: XynA (methanol q=3.0 mmol/gDW/h, minimal 培养基) ===
  序列: 109 aa | 多肽链分子量: 9.76 kDa | 合成 ATP 成本: 436 ATP/分子 (4.0 ATP/残基)
  最大分泌通量: 0.00564 mmol/gDW/h = 55.1 mg/gDW/h, 对methanol得率 0.573 g/g
  通路各步通量: syn=0.00564 | transport=0.00564 | secretion=0.00564 | exchange=0.00564
  通路判定: 已跑通 (合成→ER转位→分泌→出口 全部携带通量)
```

**怎么读（必读）**

1. **单位换算**：`mg/gDW/h = v × 多肽链分子量`（分子量由合成反应的氨基酸组成从名字里的分子式算出，未扣糖链）；
   `g/g 碳源 = mg/gDW/h ÷ (q × 碳源分子量)`。糖链、信号肽、折叠/ERAD 成本模型没有，属下限。
2. **得率是理论上限**：模型 NGAME=0、GAM 仅 20.7 → 甲醇 q=3 下所有蛋白得率都落在 0.46–0.50 g/g，
   这是网络化学计量上限，**不是发酵预测值**；要谈改造幅度需先校准 NGAME/GAM，或走 ecGEM。
3. **合成反应必须释放 ADP**：照 `r2001` 写成 `ATP → ADP + Pi`。只写耗 ATP 不写 ADP 会让腺苷酸池失衡，
   通量被压到约 1/50（实测 0.0010 vs 0.0056 mmol/gDW/h），脚本已按正确写法实现。
4. **判"跑通"**：`exchange` 目标 optimal 且 >0，且新增反应每步通量都 >0（脚本会打印判定）。
5. **`r1166 Drain of Protein` 与它们无关**：通用蛋白汇上游 `r1097` 边界为 (0,0)，永远为 0；
   要启用得把 `r1097` 放开（放开后 max r1166 = 0.13），但它不是重组蛋白出口，别混用。
6. **`--glyco-sites` 是简化**：直接 ER 糖基化后分泌（不通高尔基体修剪）；N-糖基化位点数请自己按 `N-X-S/T` 数。
   ER 的 UDP-GlcNAc 转运缺口（m849）仍存在，做糖型改造分析时留意。

---

## 5. 本实验（甲醇 + 酵母粉/蛋白胨）推荐配置

**实验体系**：酵母粉 10 g/L、蛋白胨 20 g/L、甘油 10 mL/L（阶段1）；
甲醇储备液 20% (v/v)，每 800 μL 菌液补加 80 μL（终浓度 1.82% ≈ 14.4 g/L）。

```bash
# 阶段1：甘油长菌体
python3 analyze_model.py fba --carbon-source glycerol --uptake 3.5 --medium complex

# 阶段2：甲醇诱导
python3 analyze_model.py fba --carbon-source methanol --uptake 3.0 --medium complex

# 两阶段整体模拟（推荐）
python3 analyze_model.py two-stage --medium complex --aa-uptake 0.05 \
        --gly-uptake 3.5 --uptake 3.0

# 甲醇条件下的必需基因
python3 analyze_model.py knockout --carbon-source methanol --uptake 3 \
        --medium complex --aa-uptake 0.05
```

### 实测参考数据

**碳源摄取 → 生长速率**

| 碳源 | q (mmol/gDW/h) | μ (h⁻¹) |
|---|---|---|
| 葡萄糖 | 1 | 0.0803 |
| 甲醇 | 1 / 3 / 6 | 0.0115 / 0.0344 / 0.0687 |
| 甘油 | 1 / 3 / 5 / 8 | 0.0448 / 0.1344 / 0.2240 / 0.3584 |

**复合培养基氨基酸补充强度 → 生长（甲醇 q=3）**

| aa-uptake | μ (h⁻¹) | 倍增 | CO₂/甲醇比 | 判读 |
|---|---|---|---|---|
| 0（最小培养基） | 0.0344 | 20.2 h | 0.37 | 偏保守 |
| 0.02 | 0.0560 | 12.4 h | 0.54 | 合理 |
| **0.05** | **0.0790** | **8.8 h** | 0.72 | **推荐** |
| **0.10** | **0.1172** | **5.9 h** | 1.02 | **推荐** |
| 0.20 | 0.1935 | 3.6 h | 1.62 | 偏高 |
| 0.50 | 0.4216 | 1.6 h | 3.52 | 失真 |

**两阶段模拟结果（complex, aa=0.05）**

| 指标 | 阶段1（甘油） | 阶段2（甲醇） |
|---|---|---|
| 生长速率 | 0.2257 h⁻¹ | 0.0790 h⁻¹ |
| O₂ 摄取 | -2.910 | -4.496（+54%） |
| CO₂ 分泌 | 3.218 | 2.149（-33%） |
| AOX | 0 | 3.000 |
| DAS 同化 | 0 | 2.526 |
| FDH 异化 | 0.002 | 0.507 |
| catalase | 0 | 1.332 |

甘油耗尽：12.6 g/L（136.8 mmol/L）→ 按 μ=0.2257 约 **19.9 h 耗尽**，
生物量上限 8.92 gDW/L（未计供氧限制）。

**必需基因数**

| 培养基 | 必需基因 |
|---|---|
| 最小培养基（甲醇） | 120 个 |
| 复合培养基（甲醇） | 76 个 |

有 **44 个基因**（占 37%）在最小培养基下必需、复合培养基下非必需——
培养基设置错误会直接误判这些靶点。

---

## 6. 关键参数取值依据

| 参数 | 建议值 | 依据 |
|---|---|---|
| 葡萄糖 `--uptake` | 1.0 | 模型默认上限 |
| 甲醇 `--uptake` | 1~6 | 对应 μ 0.012~0.069；按实测 q 或 μ 反解 |
| 甘油 `--uptake` | 3~5 | 对应 μ 0.134~0.224，接近毕赤酵母甘油培养典型值 |
| `--aa-uptake` | 0.05~0.1 | 对应 μ 0.079~0.117，落在甲醇培养实验区间 |

**参数合理性自查（重要）**：看 `CO₂ / 甲醇摄取量` 比值。
正常应 < 1.0；> 1.5 说明碳已主要来自被烧掉的氨基酸，结果失真。

---

## 7. 模型局限（解读结果前必读）

1. **无调控层**。FBA 是纯化学计量模型，刻画不了：
   - 碳源阻遏（甘油/葡萄糖存在时 AOX1 启动子被抑制）
   - 甲醇诱导的转录调控
   - 所以双碳源时模型会简单线性叠加，认为甘油和甲醇可同时充分利用

2. **无供氧限制**。O₂ 摄取默认全开 `[0, 1000]`，而实际微量培养中溶氧往往是瓶颈，
   模型给出的高密度（如 8.92 gDW/L）在微孔板里达不到。

3. **复合培养基是近似**。`--aa-uptake` 在物理上对应约 0.002~0.003 mmol/gDW/h
   （按 10 g/L 酵母粉 + 20 g/L 蛋白胨估算），但用这个真值模型跑不出实验生长速率。
   说明该参数本质是**补偿模型缺陷的拟合参数**，不是真实供应速率的映射。

4. **氨基酸转运方向陷阱**。模型中 21 个氨基酸的 `uptake or drain` 反应
   （`r1126`~`r1178`）边界为 `[-1000, 0]`，而反应式定义的正向（`C_b` 系数为负）
   才是摄取方向，因此**默认状态下氨基酸只能分泌不能摄取**。
   若不加限制地放开（`upper_bound=1000`），模型会把氨基酸和乙醇当无限碳源烧掉，
   生长速率虚高到 **19.9~21.9 h⁻¹**（不可能的值）。必须限量。

5. **不刻画 pH 与无机离子**。
   - K₂HPO₄/KH₂PO₄ 的缓冲作用无法体现，只是通过 `r1164` 磷酸根摄取体现磷源
   - 模型中**没有任何钾代谢物**，K⁺ 不在范围内

6. **蛋白胨的多肽组成无法体现**，模型只认游离氨基酸。
   酵母粉中的未知促生长因子、核苷酸、微量元素也无对应摄取反应。

7. **NGAME 实际未生效（r1188 可选）**。`r1188 Maintenance` 边界为 (0, 1000)，最大化生长时通量为 0，
   所以 μ 与 q 严格正比（无截距）。若强制 `r1188 ≥ 2.26`：甲醇 q=3 的 μ 从 0.0344 降到 0.0197（−43%），
   甘油 q=1 −32%，葡萄糖 q=1 −19%，甘油 q=3.5 −7.5%。低生长速率下 μ 被系统性高估。
   另外 `r1187` 的 GAM 仅 20.7 mmol ATP/gDW，远低于 iMT1026 的 72.1（葡萄糖），能量参数整体偏乐观。

8. **得率与实测有系统偏差**（对照 Tomàs-Gamisans et al., 2018 恒化器、单一碳源）：
   甲醇预测 0.358 g/g vs 实测 0.40（−10%）；甘油预测 0.486 vs 实测 0.67（0.62–0.71，−27%）。
   趋势可用，绝对数字要注明。

9. **影子价格不唯一（LP 简并）**：同一条件多次求解，C16:1-CoA 1.45–1.97、ACP 0.26–0.44；
   只信排序与符号，不用定值。`shadow` 输出末尾已有提示。

10. **结构缺陷**：SBML 里 1364 个代谢物**都没有 formula**（分子式写在 name 里），不能做质量/电荷平衡校验；
    tRNA 氨酰化反应 56 个全部阻断（biomass 直接用游离氨基酸）；生物量组分伪反应 r1090–r1099 阻断；
   `m849` UDP-GlcNAc [ER] 缺胞质→ER 转运；`ihGlycopastoris` 的 `r1166 Drain of Protein` 最大通量为 0。

---

## 8. 常见问题

**Q：为什么不加参数时生长速率是 0.0803？**
A：那是模型默认的"葡萄糖限量 1 mmol/gDW/h"条件，与甲醇/甘油实验无关。

**Q：甲醇条件下能生长吗？**
A：能。通路完整（AOX、XuMP、FDH、catalase 齐全），FBA 状态 optimal。

**Q：为什么必需基因数从 120 降到 76？**
A：复合培养基提供了现成的氨基酸和生长因子，相关合成基因不再必需。
这也是为什么**做靶点分析必须用匹配实验的培养基设置**。

**Q：`--medium complex` 后生长速率暴涨到 20 h⁻¹ 是什么问题？**
A：参数设置错误的典型症状。检查是否把氨基酸摄取上限放得过大（应为 0.02~0.1）。

**Q：`ihGlycopastoris` 和 `iLC915` 用哪个？**
A：做糖蛋白表达/N-糖基化相关分析用 `ihGlycopastoris`（多 110 个反应），
其他情况用 `iLC915`。

**Q：`shadow` 每次跑数值都不一样？**
A：正常。影子价格是 LP 对偶变量，最优解简并时不唯一（±20% 级浮动）。看排序与三条件一致性，不看数值。

**Q：为什么无参数 `fba` 曾经得到 0.0448 而不是 0.0803？**
A：是 argparse 的 `set_defaults` 串扰 bug：为 `two-stage`/`timeline` 设的 `carbon_source="glycerol"` 会泄漏给
所有子命令（`parents=[media]` 共享 action 对象）。现已移除该默认值，无参数即"葡萄糖 1.0 → 0.0803"。
写新子命令时不要用 `set_defaults` 给单个子命令设 `media` 里的参数默认值。
