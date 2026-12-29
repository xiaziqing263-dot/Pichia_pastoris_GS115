#!/usr/bin/env python3
"""
Pichia pastoris GS115 基因组代谢模型分析脚本
=============================================
基于 COBRApy 对 iLC915 / ihGlycopastoris 模型进行常见代谢分析。

用法示例:
    python3 analyze_model.py fba                          # 基础 FBA (模型默认: 葡萄糖)
    python3 analyze_model.py fba --model ihGlycopastoris  # 指定模型
    python3 analyze_model.py exchange                     # 列出交换反应通量
    python3 analyze_model.py reaction glucose             # 按关键词查反应通量
    python3 analyze_model.py knockout                     # 单基因敲除 -> 必需基因
    python3 analyze_model.py knockout --limit 50          # 只测前 50 个基因

碳源设置 (重要: 模型默认碳源是葡萄糖 1 mmol/gDW/h, 实验用甲醇时必须切换):
    python3 analyze_model.py fba --carbon-source methanol --uptake 3
    python3 analyze_model.py knockout --carbon-source methanol --uptake 3
    可选碳源: glucose, methanol, glycerol, acetate, mannitol, sorbitol

复合培养基 (酵母粉 + 蛋白胨, 即 BMMY/BMGY 类培养基):
    python3 analyze_model.py fba --carbon-source methanol --uptake 3 --medium complex
    python3 analyze_model.py fba --carbon-source methanol --uptake 3 \
            --medium complex --aa-uptake 0.05
    说明: --aa-uptake 是每种氨基酸的摄取上限, 取 0.02-0.1 对应实验 μ≈0.05-0.12 h-1;
    取大会导致模型把氨基酸当碳源烧掉, 生长速率虚高。
    注: 磷酸盐(K2HPO4/KH2PO4)的磷酸根已默认开放, 钾离子和 pH 缓冲不在模型范围内。
"""

import argparse
import logging
import os
import sys
import warnings

warnings.filterwarnings("ignore")
# 关闭 COBRApy / libsbml 对 RAVEN 非标准格式元素的冗余警告
logging.disable(logging.CRITICAL)

import cobra

MODELS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ModelFiles_xml")
DEFAULT_MODEL = "iLC915.xml"
GROWTH_THRESHOLD = 1e-6  # 生长速率低于该值视为"必需基因"

# 各碳源的摄取反应 (RAVEN 模型的 'Uptake of X' 反应)
# 注意: 实验中用甲醇培养时, 必须把碳源从默认的葡萄糖切换为甲醇
CARBON_SOURCES = {
    "glucose": "r1145",   # Uptake of alpha-D-Glucose
    "methanol": "r1158",  # uptake of methanol
    "glycerol": "r1148",  # uptake of glycerol
    "acetate": "r1124",   # Uptake of Acetate
    "mannitol": "r1156",  # Uptake of Mannitol
    "sorbitol": "r1170",  # Uptake of D-Sorbitol
}
DEFAULT_UPTAKE = {"glucose": 1.0, "methanol": 3.0}  # mmol/gDW/h

# 酵母粉/蛋白胨提供的生长因子 (模型中默认关闭, 需手动开放)
GROWTH_FACTORS = {
    "biotin": "r1132",       # Uptake of Biotin
    "thiamin": "r1172",      # Uptake of Thiamin
    "myo-inositol": "r1152", # Uptake of myo-inositol
}

# shadow 子命令默认对比的三个条件: (标签, 碳源, 摄取 mmol/gDW/h, 培养基)
# 限速代谢物的排序/符号在三种条件下都一致, 才作为稳健线索 (见 STRAIN_ENGINEERING.md)。
SHADOW_COMPARE = [
    ("甲醇+复合", "methanol", 3.0, "complex"),
    ("甲醇+最小", "methanol", 3.0, "minimal"),
    ("甘油+复合", "glycerol", 3.5, "complex"),
]

# 已知的模型缺口: 影子价格为正但属于化学计量缺陷, 不能作为靶点依据。
# m849 = UDP-GlcNAc [ER] 池, 模型里只有消耗反应 r459, 缺胞质(m447)→ER 的转运反应。
SHADOW_MODEL_GAPS = {
    "m849": "UDP-GlcNAc [ER] 只有消耗反应 r459, 缺胞质池 m447 -> ER 池的转运反应; 影子价格为正属模型缺陷",
}


def load_model(name: str) -> cobra.Model:
    """加载模型。name 可以是文件名或绝对路径。"""
    path = name if os.path.isabs(name) else os.path.join(MODELS_DIR, name)
    if not os.path.exists(path):
        sys.exit(f"[错误] 模型文件不存在: {path}")
    print(f"正在加载模型: {path}")
    model = cobra.io.read_sbml_model(path)
    print(f"  -> {model.id}: {len(model.reactions)} 反应, "
          f"{len(model.metabolites)} 代谢物, {len(model.genes)} 基因")
    return model


def apply_carbon_source(model: cobra.Model, carbon_source: str, uptake: float,
                        quiet: bool = False) -> None:
    """设置唯一碳源及其最大摄取速率 (mmol/gDW/h)。

    关闭其它所有碳源摄取, 只保留目标碳源, 模拟以该碳源为唯一碳源的培养基。
    """
    cs = carbon_source.lower()
    if cs not in CARBON_SOURCES:
        sys.exit(f"[错误] 不支持的碳源: {carbon_source}\n"
                 f"可选: {', '.join(CARBON_SOURCES)}")
    for name, rid in CARBON_SOURCES.items():
        rxn = model.reactions.get_by_id(rid)
        rxn.lower_bound = 0
        rxn.upper_bound = 0
    target = model.reactions.get_by_id(CARBON_SOURCES[cs])
    target.lower_bound = 0
    target.upper_bound = uptake
    if not quiet:
        print(f"培养基已设置: 唯一碳源 = {cs}, 最大摄取 = {uptake} mmol/gDW/h "
              f"(反应 {target.id})")


def apply_complex_medium(model: cobra.Model, aa_uptake: float = 0.05,
                         quiet: bool = False) -> None:
    """模拟酵母粉 + 蛋白胨复合培养基。

    酵母粉(1%)和蛋白胨(2%)主要提供 20 种氨基酸和生长因子(生物素、硫胺素、肌醇)。
    磷酸盐(K2HPO4/KH2PO4)提供的磷酸根已由 r1164 默认开放, 无需设置;
    钾离子不在模型范围内; pH 缓冲不被化学计量模型刻画。

    注意事项:
      1. 模型里氨基酸转运反应('uptake or drain')默认只允许分泌方向
         (bounds=[-1000,0], 正向为 boundary->extracellular), 必须放开正方向才能摄取;
      2. 必须限制摄取速率, 否则模型会把氨基酸当无限碳源/能源烧掉,
         生长速率会虚高到 20 h-1 这种不可能的值;
      3. 建议 aa_uptake 取 0.02~0.1 mmol/gDW/h, 对应实验 μ ≈ 0.05~0.12 h-1。
    """
    for rid in GROWTH_FACTORS.values():
        rxn = model.reactions.get_by_id(rid)
        rxn.lower_bound = min(rxn.lower_bound, 0)
        rxn.upper_bound = 1000
    n_aa = 0
    for rxn in model.reactions:
        if "uptake or drain" not in (rxn.name or ""):
            continue
        comp = {met.compartment: coef for met, coef in rxn.metabolites.items()}
        # 只处理氨基酸类 (反应物在 C_b, 产物在 C_e), 跳过乙醇等方向相反的反应
        if comp.get("C_b", 0) < 0 and comp.get("C_e", 0) > 0:
            rxn.upper_bound = aa_uptake   # 允许摄取 (boundary -> extracellular)
            rxn.lower_bound = -1000       # 保留分泌
            n_aa += 1
    if not quiet:
        print(f"复合培养基已设置: 开放 {len(GROWTH_FACTORS)} 个生长因子 "
              f"(生物素/硫胺素/肌醇), {n_aa} 个氨基酸摄取上限 {aa_uptake} mmol/gDW/h")


def prepare(model: cobra.Model, args) -> cobra.Model:
    """加载后按命令行参数设置培养基条件。"""
    if getattr(args, "carbon_source", None):
        uptake = args.uptake
        if uptake is None:
            uptake = DEFAULT_UPTAKE.get(args.carbon_source.lower(), 1.0)
        apply_carbon_source(model, args.carbon_source, uptake)
    if getattr(args, "medium", "minimal") == "complex":
        apply_complex_medium(model, args.aa_uptake)
    return model


def get_biomass_reaction(model: cobra.Model):
    """返回模型的目标(生物量)反应。"""
    for rxn in model.reactions:
        if rxn.objective_coefficient != 0:
            return rxn
    return None


def run_fba(model: cobra.Model, verbose: bool = True) -> float:
    """运行 FBA，返回最优生长速率。"""
    solution = model.optimize()
    if solution.status != "optimal":
        sys.exit(f"[错误] FBA 求解失败: {solution.status}")
    if verbose:
        biomass = get_biomass_reaction(model)
        print(f"\n=== FBA 结果 ===")
        print(f"求解器状态 : {solution.status}")
        if biomass is not None:
            print(f"目标反应   : {biomass.id}  ({biomass.name})")
        else:
            print(f"目标表达式 : {model.objective.expression}")
        print(f"最优生长速率: {solution.objective_value:.6f} (1/h)")
        print(f"\n主要交换通量 (绝对值前 15):")
        exchange = [r for r in model.reactions if r.boundary]
        for rxn in sorted(exchange, key=lambda r: abs(r.flux), reverse=True)[:15]:
            if abs(rxn.flux) > 1e-9:
                print(f"  {rxn.id:20s} flux = {rxn.flux: .4f}")
    return solution.objective_value


def cmd_fba(args):
    model = load_model(args.model)
    prepare(model, args)
    run_fba(model)


def cmd_exchange(args):
    model = load_model(args.model)
    prepare(model, args)
    run_fba(model, verbose=False)
    print(f"\n=== 交换反应通量 (前 {args.top}) ===")
    exchange = sorted([r for r in model.reactions if r.boundary],
                      key=lambda r: abs(r.flux), reverse=True)
    for rxn in exchange[:args.top]:
        met = list(rxn.metabolites)[0]
        print(f"  {rxn.id:20s} {met.name[:40]:42s} flux = {rxn.flux: .5f}")


def cmd_reaction(args):
    model = load_model(args.model)
    prepare(model, args)
    run_fba(model, verbose=False)
    kw = args.keyword.lower()
    hits = [r for r in model.reactions
            if kw in r.id.lower() or kw in (r.name or "").lower()]
    if not hits:
        sys.exit(f"未找到包含 '{args.keyword}' 的反应。")
    print(f"\n=== 包含 '{args.keyword}' 的反应通量 ({len(hits)} 个) ===")
    for rxn in sorted(hits, key=lambda r: abs(r.flux), reverse=True):
        gpr = rxn.gene_reaction_rule or "-"
        print(f"  {rxn.id:15s} flux = {rxn.flux: .5f}  | {rxn.name}")


def cmd_knockout(args):
    model = load_model(args.model)
    prepare(model, args)
    wt_growth = run_fba(model, verbose=False)
    genes = list(model.genes)
    if args.limit:
        genes = genes[:args.limit]
    print(f"\n=== 单基因敲除必需性分析 ({len(genes)} 个基因) ===")
    print(f"野生型生长速率: {wt_growth:.6f} (1/h)")
    essential, reduced = [], []
    for i, gene in enumerate(genes, 1):
        with model:
            gene.knock_out()
            sol = model.optimize()
            if sol.status == "optimal":
                g = sol.objective_value
            else:
                g = 0.0
            if g < GROWTH_THRESHOLD:
                essential.append((gene.id, g))
            elif g < wt_growth * (1 - args.cutoff):
                reduced.append((gene.id, g))
        if i % 100 == 0:
            print(f"  进度: {i}/{len(genes)}")
    print(f"\n必需基因 (敲除后生长 < {GROWTH_THRESHOLD}): {len(essential)} 个")
    for gid, g in essential:
        print(f"  {gid:25s} growth = {g:.6f}")
    if reduced:
        print(f"\n显著降低生长 (> {args.cutoff * 100:.0f}% 抑制, 但未致死): {len(reduced)} 个")
        for gid, g in reduced[:args.show]:
            print(f"  {gid:25s} growth = {g:.6f}")


def cmd_timeline(args):
    """4 天培养时间线模拟: 第1天甘油 -> 第2/3天甲醇补加 -> 第4天收获。

    用于对应"甘油长菌体 -> 两次甲醇诱导 -> 测酶活/蛋白量"的实验流程。
    输出每天的生物量变化、碳源需求是否与补加量匹配、诱导期通量状态,
    以及蛋白合成所需的资源成本。
    """
    import math

    model = load_model(args.model)
    if args.uptake is None:
        args.uptake = DEFAULT_UPTAKE["methanol"]

    key = [("EX_m1291", "CO2"), ("EX_m1298", "O2"),
           ("r91", "AOX"), ("r320", "DAS同化"), ("r99", "catalase")]

    def stage(cs, uptake):
        with model:
            apply_carbon_source(model, cs, uptake, quiet=True)
            if args.medium == "complex":
                apply_complex_medium(model, args.aa_uptake, quiet=True)
            sol = model.optimize()
            mu = sol.objective_value if sol.status == "optimal" else 0.0
            fl = {rid: model.reactions.get_by_id(rid).flux for rid, _ in key}
            fl["_uptake"] = abs(model.reactions.get_by_id(CARBON_SOURCES[cs]).flux)
            return mu, fl

    mu1, f1 = stage("glycerol", args.gly_uptake)
    mu2, f2 = stage("methanol", args.uptake)

    def mmol_per_gdw(mu, q):
        return q / mu if mu > 1e-9 else 0.0

    gly_yield = mmol_per_gdw(mu1, f1["_uptake"])   # mmol 甘油 / gDW
    meoh_yield = mmol_per_gdw(mu2, f2["_uptake"])  # mmol 甲醇 / gDW
    gly_total = args.glycerol_conc / 92.09 * 1000  # mmol/L
    dose_mmol = args.meoh_dose / 32.04 * 1000      # 每次补加 mmol/L

    X = args.biomass_start
    q_o2_1 = abs(f1.get("EX_m1298", 0.0)) or 0.0
    q_o2_2 = abs(f2.get("EX_m1298", 0.0)) or 0.0
    x_o2_1 = args.otr / q_o2_1 if q_o2_1 > 1e-9 else float("inf")
    x_o2_2 = args.otr / q_o2_2 if q_o2_2 > 1e-9 else float("inf")

    print(f"\n=== 4 天培养时间线 ({'复合培养基' if args.medium == 'complex' else '最小培养基'}) ===")
    print(f"初始细胞密度: {X} gDW/L")
    print(f"供氧上限    : 阶段1 {x_o2_1:.2f} / 阶段2 {x_o2_2:.2f} gDW/L "
          f"(OTR={args.otr} mmol/L/h)")

    # 第1天: 甘油
    dX1 = gly_total / gly_yield if gly_yield > 0 else 0
    X1_carbon = X + dX1
    X1 = min(X1_carbon, x_o2_1)
    t_ex = math.log(X1_carbon / X) / mu1 if mu1 > 1e-9 else 0
    print(f"\n第1天 (0-24h) 甘油 {args.glycerol_conc} g/L")
    print(f"  生长速率 : {mu1:.4f} h-1 (倍增 {0.693/mu1:.1f} h)" if mu1 > 1e-9 else "  不生长")
    print(f"  生物量   : {X:.2f} -> {X1:.2f} gDW/L "
          f"(碳源上限 {X1_carbon:.2f}, 供氧上限 {x_o2_1:.2f})")
    lim = "供氧" if X1_carbon > x_o2_1 else "碳源"
    print(f"  限制因素 : {lim}")
    print(f"  甘油耗尽 : 约 {t_ex:.1f} h " + ("✅ 第2天可切甲醇" if t_ex <= 24 else "⚠️ 未耗尽"))
    X = X1

    # 第2、3天: 甲醇
    for day in range(2, 2 + args.n_doses):
        dX = dose_mmol / meoh_yield if meoh_yield > 0 else 0
        print(f"\n第{day}天 甲醇补加 {args.meoh_dose} g/L ({dose_mmol:.0f} mmol/L)")
        print(f"  生长速率 : {mu2:.4f} h-1 (倍增 {0.693/mu2:.1f} h)" if mu2 > 1e-9 else "  不生长")
        if X > x_o2_2 + 1e-6:
            print(f"  生物量   : {X:.2f} gDW/L → 超出诱导期供氧上限 {x_o2_2:.2f}")
            print(f"             ⚠️ 切甲醇后耗氧从 {q_o2_1:.2f} 升到 {q_o2_2:.2f} mmol/gDW/h,")
            print(f"                同样供氧下可维持的生物量下降, 需提高转速或降低装液量。")
            print(f"                有效生长密度约 {x_o2_2:.2f} gDW/L。")
            X = x_o2_2
        elif X >= x_o2_2 - 1e-6:
            print(f"  生物量   : {X:.2f} gDW/L → 已达供氧上限, 不再增长")
        else:
            X_new = min(X + dX, x_o2_2)
            print(f"  生物量   : {X:.2f} -> {X_new:.2f} gDW/L "
                  f"(碳源可支持 +{dX:.2f}, 供氧上限 {x_o2_2:.2f})")
            X = X_new

    # 收获日
    print(f"\n第{2 + args.n_doses}天 (收获) 测酶活/蛋白量")
    print(f"  预期细胞密度: {X:.2f} gDW/L (理论上限, 未计供氧和其他营养限制)")
    print(f"  甲醇累计供应: {args.meoh_dose * args.n_doses:.1f} g/L "
          f"= {dose_mmol * args.n_doses:.0f} mmol/L")

    print(f"\n=== 诱导期代谢状态 (甲醇 {args.uptake} mmol/gDW/h) ===")
    for rid, label in key:
        if abs(f2[rid]) > 1e-9:
            print(f"  {label:10s}: {f2[rid]:8.3f} mmol/gDW/h")

    # 蛋白合成资源成本
    bio = model.reactions.get_by_id("r1187")
    aa_mets = [met for met in bio.metabolites if any(
        k in met.name for k in ("L-Alanine", "L-Glutamate", "L-Aspartate", "L-Arginine",
                                "L-Asparagine", "L-Glutamine", "L-Ornithine", "L-Proline",
                                "L-Lysine", "Glycine", "L-Valine", "L-Leucine", "L-Isoleucine",
                                "L-Phenylalanine", "L-Tyrosine", "L-Serine", "L-Tryptophan",
                                "L-Threonine", "L-Cysteine", "L-Methionine", "L-Histidine"))]
    aa_need = sum(-bio.metabolites[met] for met in aa_mets)
    print(f"\n=== 蛋白合成资源成本 (每 gDW 细胞蛋白) ===")
    print(f"  氨基酸需求: {aa_need:.2f} mmol/gDW")
    print(f"  按平均分子量 130 g/mol 折合: {aa_need * 130 / 1000 * 100:.0f} mg 蛋白/gDW")
    print(f"  估算 ATP 成本 (4 ATP/肽键): {aa_need * 4:.1f} mmol/gDW")
    print(f"  模型中的 biomass 反应 ATP 总需求: "
          f"{-bio.metabolites.get(model.metabolites.get_by_id('m1'), 0):.1f} mmol/gDW")
    print(f"\n  注: 外源蛋白的实际产量还受 mRNA 稳定性、翻译效率、折叠、"
          f"分泌能力和蛋白降解影响, GEM 无法刻画, 以上仅为原料成本下限。")


def cmd_two_stage(args):
    """两阶段培养模拟: 阶段1 甘油长菌体 -> 阶段2 甲醇诱导。

    对应实验流程: 第1天甘油培养(YP + 1% 甘油), 第2天起补加甲醇诱导。
    重点输出:
      1. 两阶段的生长速率和关键通量对比;
      2. 甘油是否能在第1阶段内耗尽 (残留甘油会阻遏 AOX1 启动子,
         导致甲醇诱导失败, 这是实验常见问题);
      3. 诱导期的 AOX/XuMP/catalase 通量与耗氧变化。
    """
    import math

    model = load_model(args.model)
    if args.uptake is None:
        args.uptake = DEFAULT_UPTAKE["methanol"]
    key_rxns = [("EX_m1291", "CO2"), ("EX_m1298", "O2"),
                ("r91", "AOX"), ("r320", "DAS同化"),
                ("r149", "FDH异化"), ("r99", "catalase")]

    def stage(cs, uptake):
        with model:
            apply_carbon_source(model, cs, uptake, quiet=True)
            if args.medium == "complex":
                apply_complex_medium(model, args.aa_uptake, quiet=True)
            sol = model.optimize()
            mu = sol.objective_value if sol.status == "optimal" else 0.0
            fl = {rid: model.reactions.get_by_id(rid).flux for rid, _ in key_rxns}
            fl["_uptake"] = model.reactions.get_by_id(CARBON_SOURCES[cs]).flux
            return mu, fl

    mu1, f1 = stage("glycerol", args.gly_uptake)
    mu2, f2 = stage("methanol", args.uptake)

    print(f"\n=== 两阶段培养模拟 ===")
    print(f"培养基: {'复合(酵母粉+蛋白胨)' if args.medium == 'complex' else '最小'}")
    print(f"\n阶段1 (甘油, q={args.gly_uptake} mmol/gDW/h)")
    print(f"  生长速率 : {mu1:.4f} h-1  (倍增 {0.693 / mu1:.1f} h)" if mu1 > 1e-9
          else "  生长速率 : 0 (不生长)")
    print(f"  甘油摄取 : {-f1['_uptake']:.3f} mmol/gDW/h")
    for rid, label in key_rxns:
        if abs(f1[rid]) > 1e-9:
            print(f"  {label:10s}: {f1[rid]:8.3f}")

    print(f"\n阶段2 (甲醇, q={args.uptake} mmol/gDW/h)")
    print(f"  生长速率 : {mu2:.4f} h-1  (倍增 {0.693 / mu2:.1f} h)" if mu2 > 1e-9
          else "  生长速率 : 0 (不生长)")
    print(f"  甲醇摄取 : {-f2['_uptake']:.3f} mmol/gDW/h")
    for rid, label in key_rxns:
        if abs(f2[rid]) > 1e-9:
            print(f"  {label:10s}: {f2[rid]:8.3f}")

    # 甘油耗尽分析 (按碳源限制计算, 而非无限指数外推)
    X0 = args.biomass_start
    t1 = args.hours
    gly_total = args.glycerol_conc / 92.09 * 1000  # g/L -> mmol/L
    q_per_gdw = abs(f1["_uptake"]) / mu1 if mu1 > 1e-9 else 0.0  # mmol 甘油/gDW
    dX_max = gly_total / q_per_gdw if q_per_gdw > 1e-9 else 0.0  # 甘油允许的最大生物量增量
    X_limit = X0 + dX_max
    t_exhaust = math.log(X_limit / X0) / mu1 if mu1 > 1e-9 and X_limit > X0 else 0.0
    if t_exhaust <= t1:
        X1, gly_used = X_limit, gly_total
    else:
        X1 = X0 * math.exp(mu1 * t1)
        gly_used = q_per_gdw * (X1 - X0)

    print(f"\n=== 甘油耗尽分析 (阶段1 时长 {t1:.0f} h) ===")
    print(f"  初始甘油   : {args.glycerol_conc} g/L = {gly_total:.1f} mmol/L")
    print(f"  甘油需求   : {q_per_gdw:.2f} mmol 甘油 / gDW")
    print(f"  可支持生物量: {X0} -> 上限 {X_limit:.2f} gDW/L")
    print(f"  阶段1结束  : 细胞密度 {X1:.2f} gDW/L, 消耗甘油 {gly_used:.1f} mmol/L "
          f"({gly_used / gly_total * 100:.0f}%)")
    if t_exhaust <= t1:
        print(f"  -> 甘油约在 {t_exhaust:.1f} h 耗尽 ✅ 可按时在第2天切甲醇诱导")
    else:
        left = (gly_total - gly_used) / gly_total * 100
        print(f"  -> 阶段1结束时仍残留 {left:.0f}% 甘油 ⚠️")
        print(f"     残留甘油会阻遏 AOX1 启动子, 抑制甲醇诱导。")
        print(f"     建议: 延长阶段1、降低初始甘油或中途换液。")
    print(f"  注: 模型未考虑供氧限制, 实际微量培养的生物量会低于此估算。")

    print(f"\n=== 两阶段通量对比 (每 gDW 每小时) ===")
    print(f"  {'指标':<12s}{'阶段1(甘油)':>14s}{'阶段2(甲醇)':>14s}{'变化':>10s}")
    for rid, label in key_rxns:
        a, b = f1[rid], f2[rid]
        chg = f"{(b - a) / abs(a) * 100:+.0f}%" if abs(a) > 1e-9 else "新增"
        print(f"  {label:<12s}{a:>14.3f}{b:>14.3f}{chg:>10s}")


def cmd_sensitivity(args):
    """敏感性分析: 扫描氨基酸补充强度对生长、通量和基因必需性的影响。

    由于模型对复合培养基的刻画是近似的(--aa-uptake 是补偿参数),
    需要通过扫描确认结论是否随参数翻转, 结论稳健才可信。
    """
    model = load_model(args.model)
    values = [float(x) for x in args.values.split(",")]
    cs = (args.carbon_source or "methanol").lower()
    uptake = args.uptake if args.uptake is not None else DEFAULT_UPTAKE.get(cs, 1.0)

    key_rxns = [("EX_m1297", "MeOH摄取"), ("EX_m1291", "CO2"),
                ("EX_m1298", "O2摄取"), ("r91", "AOX"),
                ("r320", "DAS同化"), ("r149", "FDH异化"), ("r99", "catalase")]

    def setup(model_, v):
        apply_carbon_source(model_, cs, uptake, quiet=True)
        if v > 0:
            apply_complex_medium(model_, v, quiet=True)

    print(f"\n=== 敏感性分析 ===")
    print(f"碳源: {cs} (固定 {uptake} mmol/gDW/h)")
    print(f"扫描变量: 每种氨基酸的摄取上限\n")
    header = f"{'aa':>6s} {'生长(h-1)':>11s} {'倍增(h)':>9s}"
    for _, label in key_rxns:
        header += f" {label:>10s}"
    print(header)
    print("-" * len(header))

    genes = list(model.genes)[:args.genes] if args.genes else []
    ess_sets = {}

    for v in values:
        with model:
            setup(model, v)
            sol = model.optimize()
            g = sol.objective_value if sol.status == "optimal" else 0.0
            dt = f"{0.693 / g:.1f}" if g > 1e-9 else "inf"
            line = f"{v:>6.2f} {g:>11.6f} {dt:>9s}"
            for rid, _ in key_rxns:
                line += f" {model.reactions.get_by_id(rid).flux:>10.3f}"
            print(line)
            if genes:
                ess = set()
                for i, gene in enumerate(genes, 1):
                    with model:
                        gene.knock_out()
                        s = model.optimize()
                        val = s.objective_value if s.status == "optimal" else 0.0
                        if val < GROWTH_THRESHOLD:
                            ess.add(gene.id)
                    if i % 200 == 0:
                        print(f"[进度] aa={v:.2f}: {i}/{len(genes)} 基因, "
                              f"已判定必需 {len(ess)} 个", file=sys.stderr, flush=True)
                ess_sets[v] = ess

    if genes:
        print(f"\n=== 基因必需性敏感性 (前 {len(genes)} 个基因) ===")
        for v in values:
            print(f"  aa={v:<5.2f} 必需基因 {len(ess_sets[v]):>3d} 个")
        union = set().union(*ess_sets.values())
        common = set.intersection(*ess_sets.values())
        flips = union - common
        print(f"\n必需性随参数翻转的基因: {len(flips)} 个 "
              f"(始终必需 {len(common)} 个)")
        if flips:
            marks = " ".join(f"{'aa=%.2f' % v:>8s}" for v in values)
            print(f"  {'基因':<24s} {marks}")
            for gid in sorted(flips):
                cells = " ".join(f"{'必需' if gid in ess_sets[v] else '--':>8s}" for v in values)
                print(f"  {gid:<24s} {cells}")


def _shadow_snapshot(model, carbon_source, uptake, medium, aa_uptake, top, min_abs):
    """在指定条件下求解一次 FBA, 返回影子价格快照。

    返回 dict: mu / n_pos / n_neg / pos(前 top 个正) / neg(前 top 个负)
               / pos_all({代谢物ID: (排名, 数值)})。
    注意: 必须 optimize() 后才能读 shadow_price; 用 model.copy() 避免污染调用方状态。
    """
    m = model.copy()
    apply_carbon_source(m, carbon_source, uptake, quiet=True)
    if medium == "complex":
        apply_complex_medium(m, aa_uptake, quiet=True)
    sol = m.optimize()
    if sol.status != "optimal":
        return None
    items = [(met.shadow_price, met) for met in m.metabolites
             if abs(met.shadow_price) >= min_abs]
    pos = sorted([t for t in items if t[0] > 0], key=lambda t: -t[0])
    neg = sorted([t for t in items if t[0] < 0], key=lambda t: t[0])
    return {
        "mu": sol.objective_value,
        "n_pos": len(pos),
        "n_neg": len(neg),
        "pos": pos[:top],
        "neg": neg[:top],
        "pos_all": {met.id: (rank, val)
                    for rank, (val, met) in enumerate(pos[:top], 1)},
    }


def _print_shadow_block(snap, title, top):
    """打印单个条件的影子价格正/负两组。"""
    print(f"\n--- {title}: mu = {snap['mu']:.4f} h-1 | 非零影子价格 "
          f"{snap['n_pos']} 正 / {snap['n_neg']} 负 ---")
    print(f"  缺乏 (正: 增加该代谢物供给可提升目标函数), 前 {top}")
    for val, met in snap["pos"]:
        gap = "  [!模型缺口]" if met.id in SHADOW_MODEL_GAPS else ""
        print(f"    {val:8.3f}  {met.id:<8s} {met.name[:44]:<46s} [{met.compartment}]{gap}")
    print(f"  有余 (负: 减少供给/增加消耗反而有利), 前 {top}")
    for val, met in snap["neg"]:
        print(f"    {val:8.3f}  {met.id:<8s} {met.name[:44]:<46s} [{met.compartment}]")


def cmd_shadow(args):
    """限速代谢物(影子价格)分析。

    影子价格是目标函数对代谢物稳态平衡约束的对偶变量:
      正值 > 0 : 该代谢物在最优解处是"瓶颈", 增加其供给可提升目标函数(生长);
      负值 < 0 : 该代谢物"有余", 减少其供给或增加其消耗反而有利。

    使用要点:
      1. 必须先 model.optimize() 再读 metabolite.shadow_price, 否则抛 OptimizationError;
      2. 影子价格是线性规划对偶变量, 最优解简并时同一条件下其数值不唯一(会浮动),
         只有"符号 + 排序在多种条件下一致"才作为可信线索;
      3. 基础 GEM 不受酶容量约束, 过表达不改变化学计量最优解 —— 只给限速线索,
         不预测过表达幅度; 定量预测需酶约束模型 (ecGEM);
      4. UDP-GlcNAc [ER] 影子价格为正, 但模型缺胞质->ER 转运反应, 属模型缺陷, 不作靶点依据。

    默认对比三个条件 (甲醇+复合 / 甲醇+最小 / 甘油+复合); 显式指定 --carbon-source /
    --uptake / --medium complex 或 --no-compare 时只跑单一条件。
    """
    model = load_model(args.model)
    single = (args.carbon_source is not None or args.uptake is not None
              or args.medium == "complex" or args.no_compare)

    if single:
        cs = (args.carbon_source or "methanol").lower()
        uptake = args.uptake if args.uptake is not None else DEFAULT_UPTAKE.get(cs, 3.0)
        snap = _shadow_snapshot(model, cs, uptake, args.medium, args.aa_uptake,
                                args.top, args.min_abs)
        if snap is None:
            sys.exit(f"[错误] {cs} 条件下 FBA 求解失败, 无法读取影子价格")
        tag = f"复合(aa={args.aa_uptake:.2f})" if args.medium == "complex" else "最小"
        _print_shadow_block(snap, f"{cs} q={uptake:g} {tag}", args.top)
    else:
        snaps = []
        for label, cs, q, medium in SHADOW_COMPARE:
            snap = _shadow_snapshot(model, cs, q, medium, args.aa_uptake,
                                    args.top, args.min_abs)
            if snap is None:
                sys.exit(f"[错误] {label} 条件下 FBA 求解失败")
            snaps.append((f"{label} q={q:g}", snap))
            _print_shadow_block(snap, snaps[-1][0], args.top)

        # 三条件一致性: 三种条件下"缺乏(正)"列表都排进前 top 的代谢物
        common = sorted(set(snaps[0][1]["pos_all"]) & set(snaps[1][1]["pos_all"])
                        & set(snaps[2][1]["pos_all"]),
                        key=lambda k: snaps[1][1]["pos_all"][k][0])
        print(f"\n=== 三条件一致的缺乏信号 (正影子价格, 均排进各自前 {args.top}): "
              f"{len(common)} 个 ===")
        print(f"  {'代谢物':<8s} {'名称':<26s}{'区室':<5s}"
              + "".join(f"{lab.split()[0]:>16s}" for lab, _ in snaps))
        for mid in common:
            met = model.metabolites.get_by_id(mid)
            short = (met.name or "").split("_")[0]          # 去掉名称里的分子式后缀
            row = f"  {mid:<8s} {short[:24]:<26s}{met.compartment:<5s}"
            for _, s in snaps:
                rank, val = s["pos_all"][mid]
                row += f"{val:>8.2f}(#{rank:<2d})".rjust(16)
            print(row)

    print("\n注:")
    print("  1. 正 = 缺乏(增加供给可提升生长), 负 = 有余; 影子价格是对偶变量, 最优解简并时")
    print("     会浮动, 请以排序/符号在多种条件下的一致性为准, 不要把数值当定值引用。")
    print("  2. 基础 GEM 不受酶容量约束: 过表达不改变最优解, 本结果只是限速线索, 不预测过表达幅度。")
    for mid, note in SHADOW_MODEL_GAPS.items():
        print(f"  3. [模型缺口] {mid}: {note}")


def main():
    parser = argparse.ArgumentParser(
        description="Pichia pastoris GS115 代谢模型分析工具 (COBRApy)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    # 培养基/碳源通用参数 (所有子命令共享)
    media = argparse.ArgumentParser(add_help=False)
    media.add_argument("--model", default=DEFAULT_MODEL, help="模型文件名")
    media.add_argument("--carbon-source", default=None, choices=list(CARBON_SOURCES),
                       help="唯一碳源; 不指定则沿用模型默认条件(葡萄糖 1 mmol/gDW/h)")
    media.add_argument("--uptake", type=float, default=None,
                       help="碳源最大摄取速率 mmol/gDW/h (如甲醇建议 1-6)")
    media.add_argument("--medium", default="minimal", choices=["minimal", "complex"],
                       help="培养基类型: minimal=最小培养基(模型自带); "
                            "complex=含酵母粉/蛋白胨(开放氨基酸和维生素)")
    media.add_argument("--aa-uptake", type=float, default=0.05,
                       help="复合培养基中每个氨基酸的摄取上限 mmol/gDW/h (建议 0.02-0.1)")

    p_fba = sub.add_parser("fba", parents=[media],
                           help="运行基础 FBA，输出生长速率与交换通量")
    p_fba.set_defaults(func=cmd_fba)

    p_ex = sub.add_parser("exchange", parents=[media], help="列出交换反应通量")
    p_ex.add_argument("--top", type=int, default=30, help="显示前 N 个")
    p_ex.set_defaults(func=cmd_exchange)

    p_rx = sub.add_parser("reaction", parents=[media], help="按关键词搜索反应并显示通量")
    p_rx.add_argument("keyword", help="关键词 (反应 ID 或名称, 如 glucose/ glycolysis)")
    p_rx.set_defaults(func=cmd_reaction)

    p_ko = sub.add_parser("knockout", parents=[media], help="单基因敲除必需性分析")
    p_ts = sub.add_parser("two-stage", parents=[media],
                          help="两阶段培养模拟: 先甘油长菌体, 后甲醇诱导")
    p_ts.add_argument("--gly-uptake", type=float, default=3.5,
                      help="阶段1甘油摄取 mmol/gDW/h (3.5 对应 μ≈0.16 h-1)")
    p_ts.add_argument("--glycerol-conc", type=float, default=12.6,
                      help="初始甘油浓度 g/L (10 mL/L 甘油 ≈ 12.6 g/L)")
    p_ts.add_argument("--biomass-start", type=float, default=0.1,
                      help="阶段1初始细胞密度 gDW/L")
    p_ts.add_argument("--hours", type=float, default=24.0,
                      help="阶段1持续时长 h (第2天起切甲醇则填 24)")
    # 注意: 不能用 set_defaults(carbon_source=...) 给单个子命令设碳源默认值 ——
    # parents=[media] 共享同一个 action 对象, 会把这个默认值泄漏给所有子命令
    # (曾导致 `fba` 无参数时实际跑的是甘油 1.0 而不是葡萄糖 1.0)。
    # two-stage / timeline 内部已显式用 glycerol/methanol 切换, 无需此默认值。
    p_ts.set_defaults(func=cmd_two_stage)

    p_tl = sub.add_parser("timeline", parents=[media],
                          help="4天培养时间线: 甘油 -> 甲醇 -> 甲醇 -> 收获")
    p_tl.add_argument("--gly-uptake", type=float, default=3.5, help="阶段1甘油摄取 mmol/gDW/h")
    p_tl.add_argument("--glycerol-conc", type=float, default=12.6, help="初始甘油 g/L")
    p_tl.add_argument("--biomass-start", type=float, default=0.1, help="初始细胞密度 gDW/L")
    p_tl.add_argument("--meoh-dose", type=float, default=14.4,
                      help="每次补加甲醇后的浓度 g/L (80uL 20%%甲醇入880uL = 14.4)")
    p_tl.add_argument("--n-doses", type=int, default=2, help="甲醇补加次数 (第2/3天)")
    p_tl.add_argument("--otr", type=float, default=20.0,
                      help="氧传递速率 mmol O2/L/h (微孔板约 10-30, 摇瓶约 30-60)")
    p_tl.set_defaults(func=cmd_timeline)

    p_se = sub.add_parser("sensitivity", parents=[media],
                          help="敏感性分析: 扫描氨基酸补充强度的影响")
    p_se.add_argument("--values", default="0,0.02,0.05,0.1,0.2",
                      help="扫描的 aa-uptake 值, 逗号分隔")
    p_se.add_argument("--genes", type=int, default=0,
                      help="同时做基因必需性敏感性, 分析前 N 个基因 (0=只做通量)")
    p_se.set_defaults(func=cmd_sensitivity)

    p_sh = sub.add_parser("shadow", parents=[media],
                          help="限速代谢物(影子价格)分析: 默认对比三条件")
    p_sh.add_argument("--top", type=int, default=15, help="正/负两组各显示前 N 个")
    p_sh.add_argument("--min-abs", type=float, default=1e-6,
                      help="影子价格绝对值阈值, 过滤数值噪声")
    p_sh.add_argument("--no-compare", action="store_true",
                      help="不做三条件对比, 只按当前参数跑单一条件")
    p_sh.set_defaults(func=cmd_shadow)

    p_ko.add_argument("--limit", type=int, default=None, help="只分析前 N 个基因")
    p_ko.add_argument("--cutoff", type=float, default=0.5, help="生长抑制判定比例 (0-1)")
    p_ko.add_argument("--show", type=int, default=20, help="显示显著降低基因数")
    p_ko.set_defaults(func=cmd_knockout)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
