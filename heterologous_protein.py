#!/usr/bin/env python3
"""
毕赤酵母外源蛋白表达通路分析
==============================
基于 ihGlycopastoris.xml（内置 6 个模型蛋白的 合成->ER转位->糖基化->高尔基体修饰->分泌 全链）
或自定义氨基酸序列（GH11 木聚糖酶等），计算最大分泌通量与理论得率。

子命令:
  builtin  扫描模型内置 6 个外源蛋白的 3 种分泌出口
  add      按氨基酸序列添加自定义蛋白的 合成 / ER转位 / 糖基化(可选) / 分泌 / 出口 反应并求最大分泌

用法:
  python3 heterologous_protein.py builtin --carbon-source methanol --uptake 3
  python3 heterologous_protein.py builtin --carbon-source glycerol --uptake 3.5 --medium complex
  python3 heterologous_protein.py add --name XynA --fasta xynA.fasta \\
          --carbon-source methanol --uptake 3 --medium complex
  python3 heterologous_protein.py add --name XynA --sequence MKF... --glyco-sites 1

要点:
  * 必须用 ihGlycopastoris.xml; iLC915.xml 没有任何外源蛋白反应。
  * 单位: 通量 mmol/gDW/h; 蛋白量 mg/gDW/h; 得率 g 蛋白 / g 碳源 (以多肽链分子量计, 糖链未计入)。
  * 模型 NGAME=0、GAM 偏低, 得率是"理论上限", 不能直接当预测值发布; 见 STRAIN_ENGINEERING.md。
  * 内置 6 个蛋白的出口反应: 未糖基化 / (GlcNAc)2Man9 / 人源化复合型 (GlcNAc)4Man3Gal2Sial2。
"""

import argparse
import logging
import os
import re
import sys
import warnings

warnings.filterwarnings("ignore")
logging.disable(logging.CRITICAL)

import cobra
from cobra import Metabolite, Reaction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_model import (  # noqa: E402
    DEFAULT_UPTAKE,
    apply_carbon_source,
    apply_complex_medium,
    load_model,
)

DEFAULT_MODEL = "ihGlycopastoris.xml"

# 碳源分子量 (g/mol), 用于 得率 g蛋白/g碳源 换算
SUBSTRATE_MW = {"glucose": 180.16, "methanol": 32.04, "glycerol": 92.09,
                "acetate": 60.05, "mannitol": 182.17, "sorbitol": 182.17}

ATOMIC_MASS = {"C": 12.011, "H": 1.008, "N": 14.007, "O": 15.999, "S": 32.06, "P": 30.974}
WATER = 18.01528
ATP_PER_RESIDUE = 4.0  # 模型 6 个合成反应均为 4 ATP/残基 (4 个高能键)

# 20 种氨基酸: 单字母 -> 模型胞质代谢物 ID (名称里的 _CxHyNzOw 即分子式)
AA_MET = {
    "A": "m153", "R": "m158", "N": "m161", "D": "m156", "C": "m331",
    "E": "m154", "Q": "m163", "G": "m210", "H": "m490", "I": "m239",
    "L": "m227", "K": "m203", "M": "m343", "F": "m272", "P": "m185",
    "S": "m279", "T": "m305", "W": "m280", "Y": "m274", "V": "m222",
}

# 内置 6 个模型蛋白: (名称, 合成反应, [(出口标签, 交换反应), ...])
BUILTIN = [
    ("Alb-Redhill", "r2001", [("未糖基化", "r2156"), ("(GlcNAc)2Man9", "r2157"),
                               ("复合型糖链", "r2158")]),
    ("INF", "r2003", [("未糖基化", "r2159"), ("(GlcNAc)2Man9", "r2160"),
                      ("复合型糖链", "r2161")]),
    ("hIL4", "r2005", [("未糖基化", "r2162"), ("(GlcNAc)2Man9", "r2163"),
                       ("复合型糖链", "r2164")]),
    ("chy", "r2007", [("未糖基化", "r2165"), ("(GlcNAc)2Man9", "r2166"),
                      ("复合型糖链", "r2167")]),
    ("epo", "r2009", [("未糖基化", "r2168"), ("(GlcNAc)2Man9", "r2169"),
                      ("复合型糖链", "r2170")]),
    ("PGHS", "r2011", [("未糖基化", "r2171"), ("(GlcNAc)2Man9", "r2172"),
                       ("复合型糖链", "r2173")]),
]


def formula_mass(formula):
    """由分子式字符串 (如 C3H7NO2) 计算摩尔质量 (g/mol)。"""
    total = 0.0
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula or ""):
        if el not in ATOMIC_MASS:
            return None
        total += ATOMIC_MASS[el] * (int(n) if n else 1)
    return total


def aa_mass(model, met_id):
    """从代谢物名里解析氨基酸分子式并算分子量。"""
    name = model.metabolites.get_by_id(met_id).name or ""
    if "_" not in name:
        return None
    return formula_mass(name.rsplit("_", 1)[1])


def protein_mw_from_synthesis(model, rid):
    """由合成反应的氨基酸系数计算多肽链分子量 (扣除 (n-1) 个水解水)。"""
    rxn = model.reactions.get_by_id(rid)
    total_mass = 0.0
    n_res = 0.0
    for met, coef in rxn.metabolites.items():
        if coef >= 0 or met.id == "m1":
            continue
        m = aa_mass(model, met.id)
        if m is None:
            continue
        total_mass += (-coef) * m
        n_res += -coef
    if n_res < 1:
        return None, 0
    return total_mass - (n_res - 1) * WATER, int(round(n_res))


def setup_medium(model, args):
    """按参数设置唯一碳源 + 复合培养基。"""
    if args.carbon_source:
        uptake = args.uptake if args.uptake is not None else DEFAULT_UPTAKE.get(args.carbon_source, 1.0)
        apply_carbon_source(model, args.carbon_source, uptake, quiet=True)
        args._uptake = uptake
    else:
        args._uptake = None
    if args.medium == "complex":
        apply_complex_medium(model, args.aa_uptake, quiet=True)


def max_flux(model, rid):
    """以 rid 为目标函数的最大通量; 非 optimal 返回 None。"""
    with model:
        model.objective = rid
        sol = model.optimize()
        return sol.objective_value if sol.status == "optimal" else None


def yield_gg(v, mw, uptake, substrate):
    """v mmol/gDW/h, mw g/mol -> (mg/gDW/h, g/g 碳源)。"""
    if v is None or mw is None:
        return None, None
    mg = v * mw  # mmol * g/mol = mg
    gg = mg / (uptake * SUBSTRATE_MW[substrate]) if uptake else None
    return mg, gg


def fmt(v, nd=4):
    return "  -  " if v is None else f"{v:.{nd}f}"


# ---------------------------------------------------------------- builtin

def cmd_builtin(args):
    model = load_model(args.model)
    if args.model != DEFAULT_MODEL:
        for _, _, exits in BUILTIN:
            if exits[0][1] not in model.reactions:
                sys.exit(f"[错误] {args.model} 里找不到内置外源蛋白反应, 请使用 {DEFAULT_MODEL}")
    setup_medium(model, args)

    cond = f"{args.carbon_source or '默认培养基'} q={args._uptake} mmol/gDW/h, {args.medium} 培养基"
    print(f"\n=== 内置 6 个外源蛋白: 最大分泌通量 ({cond}) ===")
    if args.carbon_source in SUBSTRATE_MW:
        print(f"{'蛋白':<12s}{'出口':<12s}{'v_max(mmol/gDW/h)':>20s}{'mg/gDW/h':>11s}{'g/g 碳源':>10s}")
    else:
        print(f"{'蛋白':<12s}{'出口':<12s}{'v_max(mmol/gDW/h)':>20s}{'mg/gDW/h':>11s}")
    for name, syn, exits in BUILTIN:
        mw, nres = protein_mw_from_synthesis(model, syn)
        for label, ex in exits:
            if ex not in model.reactions:
                print(f"{name:<12s}{label:<12s}  (缺少反应 {ex})")
                continue
            v = max_flux(model, ex)
            mg, gg = yield_gg(v, mw, args._uptake, args.carbon_source)
            if args.carbon_source in SUBSTRATE_MW:
                print(f"{name:<12s}{label:<12s}{fmt(v, 5):>20s}{fmt(mg, 1):>11s}{fmt(gg, 3):>10s}")
            else:
                print(f"{name:<12s}{label:<12s}{fmt(v, 5):>20s}{fmt(mg, 1):>11s}")
        print(f"{'':<12s}{'[' + str(nres) + ' aa, ' + f'{mw/1000:.2f} kDa]':<20s}")
    print("\n说明:")
    print("  1) mg/gDW/h = v × 多肽链分子量 (由合成反应的氨基酸组成算出, 未扣糖链)。")
    print("  2) 得率按碳源质量换算; 模型 NGAME=0、GAM 偏低, 属理论上限, 不是发酵实测预测值。")
    print("  3) 内置链的糖基化前体 (m978) / 高尔基体修饰均可行; ER 的 UDP-GlcNAc 转运缺口仍在(见 USAGE §4.8)。")


# ---------------------------------------------------------------- add

def sanitize_metabolite(seq):
    """清洗并校验氨基酸序列。"""
    seq = re.sub(r"\s+", "", seq).upper().rstrip("*")
    bad = sorted(set(seq) - set(AA_MET))
    if bad:
        sys.exit(f"[错误] 序列含有不支持的字符: {''.join(bad)} (只支持 20 种标准氨基酸)")
    if len(seq) < 2:
        sys.exit("[错误] 序列太短")
    return seq


def read_fasta(path):
    if not os.path.exists(path):
        sys.exit(f"[错误] 找不到 FASTA 文件: {path}")
    lines = [l.strip() for l in open(path, encoding="utf-8") if l.strip() and not l.startswith(">")]
    if not lines:
        sys.exit(f"[错误] FASTA 里没有序列: {path}")
    return "".join(lines)


def cmd_add(args):
    seq = sanitize_metabolite(read_fasta(args.fasta) if args.fasta else args.sequence)
    if not seq:
        sys.exit("[错误] 请提供 --fasta 或 --sequence")

    model = load_model(args.model)
    if args.glyco_sites and not all(x in model.metabolites for x in ("m978", "m859")):
        sys.exit(f"[错误] {args.model} 缺少糖基化前体 m978/m859, 请改用 {DEFAULT_MODEL}")
    setup_medium(model, args)

    tag = re.sub(r"[^0-9A-Za-z]+", "_", args.name).strip("_").upper() or "HET"
    if tag[0].isdigit():
        tag = "P_" + tag
    prefix = f"HET_{tag}_"
    # 幂等: 先清掉同名的旧反应/代谢物
    old_rx = [r for r in model.reactions if r.id.startswith(prefix)]
    if old_rx:
        model.remove_reactions(old_rx, remove_orphans=True)
    old_mets = [m for m in model.metabolites if m.id.startswith(prefix)]
    if old_mets:
        model.remove_metabolites(old_mets)

    n = len(seq)
    counts = {}
    for ch in seq:
        counts[ch] = counts.get(ch, 0) + 1

    met_c = Metabolite(f"{prefix}c", name=f"{args.name} (cytosol)", compartment="C_c")
    met_er = Metabolite(f"{prefix}er", name=f"{args.name} (ER)", compartment="C_r")
    met_e = Metabolite(f"{prefix}e", name=f"{args.name} (extracellular)", compartment="C_e")
    new_mets = [met_c, met_er, met_e]

    rxn_syn = Reaction(f"{prefix}syn", name=f"{args.name} synthesis",
                       lower_bound=0, upper_bound=1000)
    syn_mets = {model.metabolites.get_by_id(AA_MET[ch]): -float(c) for ch, c in counts.items()}
    syn_mets[model.metabolites.get_by_id("m1")] = -ATP_PER_RESIDUE * n   # ATP
    # 照内置 r2001 的写法: 消耗 ATP 的同时释放 ADP (m3) 与 1 个 Pi (m7);
    # 漏掉 ADP 会导致腺苷酸池失衡、通量被压到 ~1/50, 已实测验证。
    syn_mets[model.metabolites.get_by_id("m3")] = ATP_PER_RESIDUE * n    # ADP
    syn_mets[model.metabolites.get_by_id("m7")] = 1.0                    # Pi
    syn_mets[met_c] = 1.0
    rxn_syn.add_metabolites(syn_mets)

    rxn_er = Reaction(f"{prefix}er_transport", name=f"{args.name} transport, ER",
                      lower_bound=-1000, upper_bound=1000)
    rxn_er.add_metabolites({met_c: -1.0, met_er: 1.0})

    reactions = [rxn_syn, rxn_er]
    if args.glyco_sites > 0:
        k = int(args.glyco_sites)
        met_erg = Metabolite(f"{prefix}er_gly", name=f"{args.name} (ER, glycosylated x{k})",
                             compartment="C_r")
        new_mets.append(met_erg)
        rxn_gly = Reaction(f"{prefix}glycosylation", name=f"{args.name} glycosylation (x{k})",
                           lower_bound=0, upper_bound=1000)
        rxn_gly.add_metabolites({met_er: -1.0, model.metabolites.get_by_id("m978"): -float(k),
                                 met_erg: 1.0, model.metabolites.get_by_id("m859"): float(k)})
        rxn_sec = Reaction(f"{prefix}secretion", name=f"{args.name} secretion",
                           lower_bound=0, upper_bound=1000)
        rxn_sec.add_metabolites({met_erg: -1.0, met_e: 1.0})
        reactions += [rxn_gly, rxn_sec]
        src = met_erg
    else:
        rxn_sec = Reaction(f"{prefix}secretion", name=f"{args.name} secretion",
                           lower_bound=0, upper_bound=1000)
        rxn_sec.add_metabolites({met_er: -1.0, met_e: 1.0})
        reactions.append(rxn_sec)
        src = met_er

    rxn_ex = Reaction(f"{prefix}exchange", name=f"{args.name} exchange",
                      lower_bound=0, upper_bound=1000)
    rxn_ex.add_metabolites({met_e: -1.0})
    reactions.append(rxn_ex)

    model.add_metabolites(new_mets)
    model.add_reactions(reactions)

    # 分子量 (多肽链)
    mw = sum(counts[ch] * aa_mass(model, AA_MET[ch]) for ch in counts) - (n - 1) * WATER

    with model:
        model.objective = rxn_ex.id
        sol = model.optimize()
    v = sol.objective_value if sol.status == "optimal" else None
    fluxes = {r.id: round(r.flux, 6) for r in reactions}

    # 生长速率 (同条件, 原目标函数)
    growth = None
    try:
        gs = model.optimize()
        growth = gs.objective_value if gs.status == "optimal" else None
    except Exception:
        pass

    mg, gg = yield_gg(v, mw, args._uptake, args.carbon_source)
    cond = f"{args.carbon_source or '默认培养基'} q={args._uptake} mmol/gDW/h, {args.medium} 培养基"

    print(f"\n=== 自定义外源蛋白: {args.name} ({cond}) ===")
    print(f"  序列: {n} aa | 多肽链分子量: {mw/1000:.2f} kDa | 合成 ATP 成本: {ATP_PER_RESIDUE*n:.0f} ATP/分子 "
          f"({ATP_PER_RESIDUE:.1f} ATP/残基)")
    print(f"  新增反应: {', '.join(r.id for r in reactions)}")
    if args.glyco_sites:
        print(f"  N-糖基化位点数: {args.glyco_sites} (消耗 m978 x{args.glyco_sites}, 直接按 ER 糖基化后分泌处理)")
    print(f"  最大分泌通量: {fmt(v, 5)} mmol/gDW/h = {fmt(mg, 1)} mg/gDW/h"
          + (f", 对{args.carbon_source}得率 {fmt(gg, 3)} g/g (以多肽链计)" if gg is not None else ""))
    print("  通路各步通量: " + " | ".join(f"{k.split('_')[-1]}={val:.3g}" for k, val in fluxes.items()))
    ok = v is not None and v > 1e-9 and all(val > 0 for val in fluxes.values())
    print("  通路判定: " + ("已跑通 (合成→ER转位" + ("→糖基化" if args.glyco_sites else "")
                            + "→分泌→出口 全部携带通量)" if ok else "未通! 有步骤通量为 0, 检查碳源/前体/边界"))
    if growth is not None:
        print(f"  同条件最大生长速率: {growth:.4f} h-1")
    print("  注: 分子量只计多肽链; 糖链、信号肽、折叠/ERAD 成本模型未计; NGAME=0 属理论上限。")


# ---------------------------------------------------------------- main

def build_parser():
    p = argparse.ArgumentParser(
        description="毕赤酵母外源蛋白表达通路分析 (ihGlycopastoris.xml)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__.split("用法:")[1].split("要点:")[0] if "用法:" in __doc__ else "")
    sub = p.add_subparsers(dest="cmd", required=True)

    def media(sp):
        sp.add_argument("--model", default=DEFAULT_MODEL, help=f"模型文件 (默认 {DEFAULT_MODEL})")
        sp.add_argument("--carbon-source", default="methanol",
                        choices=list(SUBSTRATE_MW), help="唯一碳源 (默认 methanol)")
        sp.add_argument("--uptake", type=float, default=None,
                        help="碳源最大摄取 mmol/gDW/h (默认 甲醇3.0)")
        sp.add_argument("--medium", choices=["minimal", "complex"], default="minimal")
        sp.add_argument("--aa-uptake", type=float, default=0.05, help="复合培养基每种氨基酸摄取上限")

    p_b = sub.add_parser("builtin", help="扫描内置 6 个外源蛋白的分泌通量")
    media(p_b)
    p_b.set_defaults(func=cmd_builtin)

    p_a = sub.add_parser("add", help="按序列添加自定义蛋白并求最大分泌")
    media(p_a)
    p_a.add_argument("--name", required=True, help="蛋白名 (用于反应/代谢物 ID 前缀 HET_<NAME>_)")
    g = p_a.add_mutually_exclusive_group(required=True)
    g.add_argument("--fasta", help="FASTA 文件 (取第一条序列)")
    g.add_argument("--sequence", help="氨基酸序列字符串")
    p_a.add_argument("--glyco-sites", type=int, default=0,
                     help="N-糖基化位点数 (0=不糖基化; 照 r2035 写法消耗 m978)")
    p_a.set_defaults(func=cmd_add)
    return p


def main():
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
