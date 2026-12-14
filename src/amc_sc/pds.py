"""M2-B: finite-field polynomial dynamical systems (PDS) of two regulatory modules.

Every result of this module is a LOGICAL CONSEQUENCE OF THE ASSUMED WIRING AND UPDATE RULES.
Nothing here is an empirical finding and no clinical label is attached to an attractor.

* Edges (regulator, target, sign) and their evidence: ``EDGES`` -> results/m2/pds_edge_evidence.csv.
* Fields: F2 (one bit per node) and F3 (0 = loss, 1 = wild type, 2 = gain).
* Logical forms (modelling assumptions): A = canalizing lattice form (MIN / MAX / NOT with
  NOT(x) = p - 1 - x), B = additive threshold form.
* Fixed points: Groebner basis of <f_i - x_i, x_i^p - x_i> over GF(p) (sympy), solved by
  back-substitution, and independently by exhaustive enumeration of the synchronous
  state-transition graph (attractors, limit cycles, basins).
* Mutants are clamps; minimal intervention sets are found by exhaustive search.
"""
from __future__ import annotations

import itertools
import json
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import sympy as sy

from . import RAW

DISCLAIMER = ("PDS results are logical consequences of the assumed wiring and update rules "
              "(modelling assumptions); they are not empirical findings, and attractors are named "
              "only by the state of their readout nodes.")
MAX_INTERVENTION_SIZE = 4
LATYPOVA_TEXT = RAW / "latypova_2021_fulltext_pmc.txt"

# ------------------------------------------------------------------ evidence table
# (module, source, target, sign, wirings, Latypova passage (verbatim, may be ""), primary paper keys,
#  evidence level of the primary source as read, statement in my own words, confidence)
EDGES = [
    ("myogenesis", "MYOD1", "LncMyoD", +1, "literature|blueprint",
     "MyoD directly activates the expression of a long non coding mRNA, called LncMYOD",
     "Gong2015", "abstract",
     "The lncRNA transcribed next to Myod is switched on directly by MyoD while myoblasts differentiate.", "high"),
    ("myogenesis", "LncMyoD", "IMP2", -1, "literature|blueprint",
     "LncMyoD downregulates IMP2-mediated mRNA translation",
     "Gong2015", "abstract",
     "LncMyoD binds IMP2 (IGF2BP2) and lowers the translation that IMP2 supports; modelled as loss of IMP2 "
     "activity when LncMyoD is present.", "high"),
    ("myogenesis", "IMP2", "PROLIF", +1, "literature",
     "IMP2-mediated mRNA translation of genes involved in cell proliferation, such as N-RAS and c-myc",
     "Gong2015", "abstract",
     "IMP2 supports translation of proliferation genes (N-Ras, c-Myc); PROLIF is a composite node for that "
     "proliferation programme.", "high"),
    ("myogenesis", "PROLIF", "DIFF", -1, "literature",
     "", "Gong2015", "abstract",
     "Knocking down LncMyoD blocks terminal differentiation mainly because cells fail to leave the cell cycle, "
     "so an active proliferation programme is taken to oppose differentiation (inferred from the knock-down "
     "phenotype).", "medium"),
    ("myogenesis", "IMP2", "IGF2", +1, "literature|blueprint",
     "LncMyoD downregulates IMP2-mediated mRNA translation of genes involved in cell proliferation, such as "
     "N-RAS and c-myc and IGF2",
     "Dai2011", "abstract",
     "IMP2, once phosphorylated by mTOR, binds the IGF2 leader-3 5'UTR and drives its cap-independent "
     "translation. The muscle paper's abstract (Gong 2015) names N-Ras and c-Myc, not IGF2, as the "
     "LncMyoD-sensitive IMP2 targets, so IGF2 control by LncMyoD rests on the Latypova text.", "medium"),
    ("myogenesis", "ICR1", "IGF2", +1, "literature|blueprint",
     "when hypomethylated at the ICR1 locus, are associated with Silver-Russell syndrome",
     "Gicquel2005", "abstract",
     "Loss of methylation at the 11p15 ICR1 goes with biallelic H19 expression and reduced IGF2 expression; "
     "normal ICR1 methylation is therefore modelled as permissive for IGF2.", "high"),
    ("myogenesis", "MYOD1", "IGF2", +1, "literature",
     "interplay between MYOD1 and IGF2",
     "Wilson2003", "abstract",
     "In fibroblasts converted by MyoD, IGF-II gene and protein expression are induced early in "
     "differentiation (the Latypova passage gives no sign; the sign comes from the primary paper).", "high"),
    ("myogenesis", "IGF2", "AKT1", +1, "literature|blueprint",
     "", "Wilson2003", "abstract",
     "Autocrine IGF-II activates the IGF-I receptor and downstream Akt; blocking IGF-II production reversibly "
     "blocks the downstream differentiation steps.", "high"),
    ("myogenesis", "AKT1", "DIFF", +1, "literature|blueprint",
     "", "WilsonRotwein2007", "abstract",
     "Loss of Akt1 (not Akt2) prevents MyoD-driven muscle differentiation.", "high"),
    ("myogenesis", "MYOD1", "DIFF", +1, "literature|blueprint",
     "homozygous probably pathogenic loss of function variant",
     "Watson2016|WilsonRotwein2007", "abstract|abstract",
     "MyoD drives the differentiation programme used as the experimental system in the Akt1 study; a "
     "homozygous MYOD1 nonsense variant was reported with lethal fetal akinesia.", "high"),
    ("myogenesis", "MYOD1", "MYMK", +1, "literature",
     "", "Millay2014", "full text",
     "MyoD and myogenin induce myomaker transcription through two conserved proximal E-boxes of its promoter.",
     "high"),
    ("myogenesis", "MYMK", "DIFF", +1, "literature|blueprint",
     "", "Millay2013", "abstract",
     "Myomaker is required for myoblast fusion; without it no multinucleated fibres form. DIFF therefore "
     "stands for differentiation including fusion.", "high"),
    ("chondro_ossification", "GDF5", "BMPR1B", +1, "literature|blueprint",
     "Through its high affinity for BMPR1B, GDF5 positively regulates chondrogenesis",
     "Nishitoh1996", "abstract",
     "GDF5 binds BMPR-IB preferentially among type I receptors and signals through it; the BMPR1B node is the "
     "ligand-activated receptor.", "high"),
    ("chondro_ossification", "NOG", "BMPR1B", -1, "literature|blueprint",
     "Through NOG mediated interaction, GDF5 paradoxically also negatively regulates chondrogenesis",
     "Seemann2009", "full text",
     "Noggin is a secreted ligand trap; GDF5 variants that resist noggin behave as gain of function, so noggin "
     "is modelled as blocking receptor activation by GDF5.", "high"),
    ("chondro_ossification", "BMPR1B", "SMAD", +1, "literature|blueprint",
     "leading to SMAD signal transduction",
     "Nishitoh1996", "abstract",
     "BMPR-IB transduces the GDF5 transcriptional signal; that the signal runs through SMAD proteins is stated "
     "in the Latypova text, not in the primary abstract.", "medium"),
    ("chondro_ossification", "SMAD", "NOG", +1, "literature",
     "", "Seemann2009|Gazzerro1998", "full text|abstract",
     "BMP stimulation raises noggin expression (transcriptional induction in osteoblast cultures; feedback "
     "inhibition through Nog up-regulation in chick micromass cultures). Shown for BMP signalling in general, "
     "not specifically for the GDF5-BMPR1B-SMAD route.", "medium"),
    ("chondro_ossification", "SMAD", "SOX9", +1, "literature|blueprint",
     "", "Yoon2005", "abstract",
     "Cartilage lacking both Bmpr1a and Bmpr1b fails to express Sox9 in precartilaginous condensations, so BMP "
     "receptor signalling is taken to switch on SOX9 (SMAD dependence is not isolated in that study).", "medium"),
    ("chondro_ossification", "SOX9", "CART", +1, "literature|blueprint",
     "", "Akiyama2002", "abstract",
     "Removing Sox9 from limb mesenchyme abolishes cartilage formation; CART is the cartilage formation/growth "
     "readout.", "high"),
    ("chondro_ossification", "FGFR3", "CART", -1, "literature|blueprint",
     "functioning to attenuate cartilage growth",
     "Deng1996", "abstract",
     "Fgfr3-null mice show enhanced, prolonged endochondral growth with expanded chondrocyte zones; FGFR3 "
     "signalling therefore limits cartilage growth.", "high"),
    ("chondro_ossification", "TNNI2", "HIF3A", +1, "literature|blueprint",
     "Hypoxia-inducible factor3a (Hif3a) was found to be increased",
     "Zhu2014", "full text",
     "Tnni2 protein binds the Hif3a promoter and the K175del gain-of-function protein transactivates Hif3a more "
     "strongly than wild type.", "high"),
    ("chondro_ossification", "HIF3A", "VEGF", -1, "literature|blueprint",
     "with decreased Vegf levels in bone in these mice",
     "Zhu2014", "full text",
     "Raised Hif3a in the mutant bone coincides with lower Vegf; the authors propose that hif3a counteracts "
     "hif1a-induced Vegf expression (an inference from the mutant, not a direct perturbation).", "medium"),
    ("chondro_ossification", "VEGF", "OSSIF", +1, "literature|blueprint",
     "resulting in decreased angiogenesis, delays in endochondral ossification",
     "Gerber1999|Zhu2014", "abstract|full text",
     "Blocking VEGF suppresses vessel invasion of the growth plate and impairs bone formation; OSSIF is the "
     "endochondral ossification readout.", "high"),
    ("chondro_ossification", "CART", "OSSIF", +1, "literature|blueprint",
     "", "Akiyama2002", "abstract",
     "Without Sox9-dependent cartilage neither cartilage nor endochondral bone forms; a cartilage template is "
     "taken as prerequisite for endochondral ossification.", "medium"),
]
EDGE_COLUMNS = ["module", "source_node", "target_node", "sign", "wirings", "latypova_passage", "primary_keys",
                "primary_evidence_level", "supporting_statement", "confidence"]

NODE_NOTES = {
    "DIFF": "readout: myocyte differentiation including fusion (muscle structural proteins, multinucleated "
            "myotubes). MYH3 and TNNI2 are not separate nodes in the myogenesis module: no retrieved source "
            "gives a specific regulatory wiring for them beyond being differentiation products.",
    "PROLIF": "composite node: IMP2-dependent translation of proliferation genes (N-RAS, c-MYC)",
    "ICR1": "input: methylation state of the paternal 11p15 imprinting control region 1",
    "CART": "readout: cartilage formation / growth",
    "OSSIF": "readout: endochondral ossification",
    "SMAD": "BMP-receptor-regulated SMAD signalling (SMAD1/5/8), one lumped node",
    "BMPR1B": "ligand-activated BMPR1B receptor",
    "TNNI2": "input in the chondro-ossification module: TNNI2 activity on the Hif3a promoter (F3: 2 = "
             "gain-of-function allele; F2: 1 = gain-of-function allele)",
}

# ------------------------------------------------------------------ model definitions
FORM_A = {   # canalizing lattice form; MIN = AND, MAX = OR, NOT(x) = p - 1 - x
    ("myogenesis", "literature"): {
        "LncMyoD": "MYOD1", "IMP2": "NOT(LncMyoD)", "PROLIF": "IMP2",
        "IGF2": "MIN(ICR1, MAX(MYOD1, IMP2))", "AKT1": "IGF2", "MYMK": "MYOD1",
        "DIFF": "MIN(MYOD1, AKT1, MYMK, NOT(PROLIF))"},
    ("myogenesis", "blueprint"): {
        "LncMyoD": "MYOD1", "IMP2": "NOT(LncMyoD)", "IGF2": "MIN(ICR1, IMP2)", "AKT1": "IGF2",
        "DIFF": "MIN(MYOD1, AKT1, MYMK)"},
    ("chondro_ossification", "literature"): {
        "BMPR1B": "MIN(GDF5, NOT(NOG))", "SMAD": "BMPR1B", "NOG": "SMAD", "SOX9": "SMAD",
        "CART": "MIN(SOX9, NOT(FGFR3))", "HIF3A": "TNNI2", "VEGF": "NOT(HIF3A)", "OSSIF": "MIN(CART, VEGF)"},
    ("chondro_ossification", "blueprint"): {
        "BMPR1B": "MIN(GDF5, NOT(NOG))", "SMAD": "BMPR1B", "SOX9": "SMAD",
        "CART": "MIN(SOX9, NOT(FGFR3))", "HIF3A": "TNNI2", "VEGF": "NOT(HIF3A)", "OSSIF": "MIN(CART, VEGF)"},
}
NODE_ORDER = {
    "myogenesis": ["DIFF", "AKT1", "IGF2", "PROLIF", "IMP2", "LncMyoD", "MYMK", "MYOD1", "ICR1"],
    "chondro_ossification": ["OSSIF", "CART", "VEGF", "HIF3A", "SOX9", "SMAD", "BMPR1B", "NOG", "GDF5",
                             "FGFR3", "TNNI2"],
}
READOUTS = {"myogenesis": ["DIFF"], "chondro_ossification": ["CART", "OSSIF"]}
# F2 wild-type value of input nodes: 1 = normal for activators; 0 = normal for excess-coded nodes
WT_F2 = {"ICR1": 1, "MYOD1": 1, "MYMK": 1, "GDF5": 1, "NOG": 0, "FGFR3": 0, "TNNI2": 0}
MUTANTS = {
    ("myogenesis", 2): ["MYOD1=0", "ICR1=0", "MYMK=0", "AKT1=0", "IGF2=0"],
    ("myogenesis", 3): ["MYOD1=0", "ICR1=0", "MYMK=0", "AKT1=0", "IGF2=0"],
    ("chondro_ossification", 2): ["GDF5=0", "BMPR1B=0", "NOG=0", "NOG=1", "FGFR3=1", "TNNI2=1", "SOX9=0"],
    ("chondro_ossification", 3): ["GDF5=0", "BMPR1B=0", "NOG=0", "NOG=2", "FGFR3=0", "FGFR3=2", "TNNI2=2",
                                  "SOX9=0"],
}
PRIMARY_MODEL = {"wiring": "literature", "form": "A", "p": 3}


@dataclass
class Model:
    module: str
    wiring: str
    form: str
    p: int
    nodes: list[str]
    regulators: dict[str, list[tuple[str, int]]]          # target -> [(regulator, sign)]
    rules: dict[str, str] = field(default_factory=dict)   # human-readable update rule per regulated node

    @property
    def model_id(self) -> str:
        return f"{self.module}|{self.wiring}|{self.form}|F{self.p}"

    @property
    def inputs(self) -> list[str]:
        return [v for v in self.nodes if v not in self.regulators]

    @property
    def readouts(self) -> list[str]:
        return READOUTS.get(self.module, self.nodes[:1])

    @property
    def wt_inputs(self) -> dict[str, int]:
        return {v: (1 if self.p == 3 else WT_F2[v]) for v in self.inputs}

    @property
    def primary(self) -> bool:
        return (self.wiring, self.form, self.p) == tuple(PRIMARY_MODEL.values())

    # ---- update functions (work on ints or numpy arrays)
    def evaluate(self, node: str, values: dict):
        p = self.p
        if self.form == "A":
            ns = {"MIN": lambda *a: np.minimum.reduce([np.asarray(x) for x in a]),
                  "MAX": lambda *a: np.maximum.reduce([np.asarray(x) for x in a]),
                  "NOT": lambda x: (p - 1) - np.asarray(x)}
            ns.update({r: np.asarray(values[r]) for r, _ in self.regulators[node]})
            return np.asarray(eval(self.rules[node], {"__builtins__": {}}, ns))   # rule strings are defined above
        regs = self.regulators[node]
        if p == 3:
            return np.clip(1 + sum(s * (np.asarray(values[r]).astype(int) - 1) for r, s in regs), 0, 2)
        act = sum(np.asarray(values[r]).astype(int) for r, s in regs if s > 0)
        inh = sum(np.asarray(values[r]).astype(int) for r, s in regs if s < 0)
        basal = 0 if any(s > 0 for _, s in regs) else 1
        return (np.asarray(basal + act) > np.asarray(inh)).astype(int)


def form_b_rule(regs: list[tuple[str, int]], p: int) -> str:
    if p == 3:
        return "clip(1 " + " ".join(f"{'+' if s > 0 else '-'} ({r} - 1)" for r, s in regs) + ", 0, 2)"
    act = [r for r, s in regs if s > 0]
    inh = [r for r, s in regs if s < 0]
    lhs = " + ".join(act) if act else "1"
    return f"[{lhs} > {' + '.join(inh) if inh else '0'}]"


def build_model(module: str, wiring: str, form: str, p: int) -> Model:
    regs: dict[str, list[tuple[str, int]]] = {}
    for m, src, tgt, sign, wirings, *_ in EDGES:
        if m == module and wiring in wirings.split("|"):
            regs.setdefault(tgt, []).append((src, sign))
    nodes = [v for v in NODE_ORDER[module] if v in regs or any(v == r for rs in regs.values() for r, _ in rs)]
    if form == "A":
        rules = dict(FORM_A[(module, wiring)])
        if set(rules) != set(regs):
            raise ValueError(f"form A rules and edge table disagree for {module}/{wiring}")
    else:
        rules = {t: form_b_rule(r, p) for t, r in regs.items()}
    return Model(module, wiring, form, p, nodes, regs, rules)


def all_models() -> list[Model]:
    return [build_model(m, w, f, p) for m in NODE_ORDER for w in ("literature", "blueprint")
            for f in ("A", "B") for p in (3, 2)]


def parse_clamp(s: str) -> dict[str, int]:
    return {k: int(v) for k, v in (c.split("=") for c in s.split("+"))}


# ------------------------------------------------------------------ exhaustive enumeration
def state_table(model: Model) -> np.ndarray:
    """All p^n states, shape (p^n, n); state index = sum_i x_i p^i."""
    n, p = len(model.nodes), model.p
    idx = np.arange(p ** n)
    return np.stack([(idx // p ** i) % p for i in range(n)], axis=1).astype(np.int16)


def transition(model: Model, clamps: dict[str, int] | None = None, states: np.ndarray | None = None
               ) -> np.ndarray:
    """Synchronous successor of every state (as state indices). Clamped nodes are set to their value;
    unclamped input nodes keep their value."""
    clamps = clamps or {}
    X = state_table(model) if states is None else states
    vals = {v: X[:, i] for i, v in enumerate(model.nodes)}
    nxt = np.zeros(len(X), dtype=np.int64)
    for i, v in enumerate(model.nodes):
        if v in clamps:
            new = np.full(len(X), clamps[v], dtype=np.int64)
        elif v in model.regulators:
            new = np.asarray(model.evaluate(v, vals)).astype(np.int64)
        else:
            new = X[:, i].astype(np.int64)
        nxt += new * model.p ** i
    return nxt


def attractors(T: np.ndarray) -> tuple[list[list[int]], np.ndarray]:
    """Attractors (each a list of state indices in cycle order, smallest first) of the map T and the
    attractor index reached from every state."""
    N = len(T)
    P = T.copy()
    for _ in range(int(np.ceil(np.log2(max(N, 2)))) + 1):
        P = P[P]                                            # T^(2^k); lands on the attractor once 2^k >= N
    on = np.zeros(N, bool)
    on[P] = True
    att, label = [], np.full(N, -1)
    for s in np.where(on)[0]:
        if label[s] >= 0:
            continue
        cyc, x = [int(s)], int(T[s])
        while x != s:
            cyc.append(x)
            x = int(T[x])
        k = cyc.index(min(cyc))
        cyc = cyc[k:] + cyc[:k]
        label[cyc] = len(att)
        att.append(cyc)
    return att, label[P]


def decode(model: Model, idx: int) -> list[int]:
    return [int((idx // model.p ** i) % model.p) for i in range(len(model.nodes))]


def readout_name(model: Model, states: list[list[int]]) -> str:
    """Name of an attractor: the value(s) of each readout node over the attractor's states."""
    parts = []
    for r in model.readouts:
        i = model.nodes.index(r)
        vals = sorted({s[i] for s in states})
        parts.append(f"{r}={vals[0]}" if len(vals) == 1 else f"{r} in {{{','.join(map(str, vals))}}}")
    name = ", ".join(parts)
    return name if len(states) == 1 else f"cycle(length {len(states)}): {name}"


def analyse(model: Model, clamps: dict[str, int] | None = None) -> dict:
    """Attractors, basins and fixed points of the (clamped) system over all p^n initial states."""
    T = transition(model, clamps)
    att, reach = attractors(T)
    sizes = np.bincount(reach, minlength=len(att))
    out = []
    for a, sz in zip(att, sizes):
        st = [decode(model, s) for s in a]
        out.append({"type": "fixed_point" if len(a) == 1 else "limit_cycle", "length": len(a), "states": st,
                    "readout": readout_name(model, st), "basin_size": int(sz),
                    "basin_fraction": float(sz / len(T))})
    by_readout: dict[str, float] = {}
    for a in out:
        by_readout[a["readout"]] = by_readout.get(a["readout"], 0.0) + a["basin_fraction"]
    return {"clamps": dict(clamps or {}), "n_states": int(len(T)), "attractors": out,
            "n_fixed_points": int(sum(a["type"] == "fixed_point" for a in out)),
            "n_limit_cycles": int(sum(a["type"] == "limit_cycle" for a in out)),
            "basin_fraction_by_readout": by_readout,
            "fixed_points_enumeration": sorted(a["states"][0] for a in out if a["type"] == "fixed_point")}


def asynchronous_attractors(model: Model, clamps: dict[str, int] | None = None) -> dict:
    """Attractors under fully asynchronous update (one node changes per step, any order): the terminal
    strongly connected components of the asynchronous state-transition graph. Fixed points are the
    same under every update scheme; cyclic attractors need not be. Robustness check for limit cycles
    found under synchronous update."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    clamps = clamps or {}
    X = state_table(model)
    N, p = len(X), model.p
    vals = {v: X[:, i] for i, v in enumerate(model.nodes)}
    src, dst = [], []
    idx = np.arange(N)
    for i, v in enumerate(model.nodes):
        if v in clamps:
            new = np.full(N, clamps[v], dtype=np.int64)
        elif v in model.regulators:
            new = np.asarray(model.evaluate(v, vals)).astype(np.int64)
        else:
            continue
        ch = new != X[:, i]
        src.append(idx[ch])
        dst.append(idx[ch] + (new[ch] - X[ch, i]) * p ** i)
    src, dst = np.concatenate(src), np.concatenate(dst)
    A = coo_matrix((np.ones(len(src), np.int8), (src, dst)), shape=(N, N)).tocsr()
    ncomp, lab = connected_components(A, directed=True, connection="strong")
    terminal = np.ones(ncomp, bool)
    terminal[lab[src[lab[src] != lab[dst]]]] = False
    sizes = np.bincount(lab, minlength=ncomp)
    fixed = sorted(decode(model, int(s_)) for s_ in np.where(terminal[lab] & (sizes[lab] == 1))[0])
    complex_ = []
    for c in np.where(terminal & (sizes > 1))[0]:
        st = [decode(model, int(s_)) for s_ in np.where(lab == c)[0]]
        complex_.append({"n_states": int(sizes[c]), "readout": readout_name(model, st)})
    return {"n_attractors": int(terminal.sum()), "fixed_points": fixed,
            "n_complex_attractors": len(complex_), "complex_attractors": complex_}


# ------------------------------------------------------------------ polynomial form and Groebner solution
def polynomial(model: Model, node: str, symbols: dict[str, sy.Symbol]) -> sy.Poly:
    """Interpolating polynomial of the update function over GF(p):
    f = sum_a f(a) prod_j (1 - (x_j - a_j)^(p-1))."""
    p = model.p
    regs = [r for r, _ in model.regulators[node]]
    gens = [symbols[r] for r in regs]
    f = sy.Poly(0, *gens, modulus=p)
    for a in itertools.product(range(p), repeat=len(regs)):
        val = int(model.evaluate(node, dict(zip(regs, a)))) % p
        if val == 0:
            continue
        term = sy.Poly(val, *gens, modulus=p)
        for x, aj in zip(gens, a):
            term = term * (sy.Poly(1, *gens, modulus=p) - sy.Poly(x - aj, *gens, modulus=p) ** (p - 1))
        f = f + term
    return f


def ideal_generators(model: Model, clamps: dict[str, int] | None = None):
    """Generators f_i(x) - x_i (or x_i - c for a clamped node) and the field equations x_i^p - x_i."""
    clamps = clamps or {}
    syms = {v: sy.Symbol(v) for v in model.nodes}
    gens = []
    for v in model.nodes:
        if v in clamps:
            gens.append(syms[v] - clamps[v])
        elif v in model.regulators:
            gens.append(polynomial(model, v, syms).as_expr() - syms[v])
        # unclamped input: f_i = x_i, the generator is identically zero
    gens += [syms[v] ** model.p - syms[v] for v in model.nodes]
    return gens, [syms[v] for v in model.nodes]


def groebner_fixed_points(model: Model, clamps: dict[str, int] | None = None) -> dict:
    """Fixed points from the reduced lex Groebner basis over GF(p), by back-substitution from the last
    variable; also the number of standard monomials (= number of solutions for this radical ideal)."""
    p = model.p
    gens, xs = ideal_generators(model, clamps)
    G = sy.groebner(gens, *xs, modulus=p, order="lex")
    polys = [sy.Poly(g, *xs, modulus=p) for g in G.exprs]
    n = len(xs)
    if any(pl.is_ground and not pl.is_zero for pl in polys):          # ideal = (1): no fixed point
        return {"fixed_points": [], "n_standard_monomials": 0, "basis_size": len(polys)}
    # group basis elements by the first (lex-largest) variable they involve
    first = []
    for pl in polys:
        used = [i for i in range(n) if pl.degree(xs[i]) > 0]
        first.append(min(used))
    terms = [[(np.array(m), int(c) % p) for m, c in pl.terms()] for pl in polys]

    def vanishes(k, x):
        mono_exp, coef = zip(*terms[k])
        tot = 0
        for e, c in zip(mono_exp, coef):
            t = c
            for i in np.nonzero(e)[0]:
                t = (t * pow(int(x[i]), int(e[i]), p)) % p
            tot = (tot + t) % p
        return tot == 0

    sols, partial = [], [[None] * n]
    for i in range(n - 1, -1, -1):                                    # assign x_n first, x_1 last
        check = [k for k in range(len(polys)) if first[k] == i]
        new = []
        for x in partial:
            for v in range(p):
                y = list(x)
                y[i] = v
                if all(vanishes(k, y) for k in check):
                    new.append(y)
        partial = new
    sols = sorted(partial)
    # standard monomials: exponent vectors in [0, p-1]^n not divisible by any leading monomial
    lms = np.array([pl.monoms(order="lex")[0] for pl in polys])
    E = np.stack([(np.arange(p ** n) // p ** i) % p for i in range(n)], axis=1)
    divisible = np.zeros(len(E), bool)
    for lm in lms:
        divisible |= (E >= lm[None, :]).all(1)
    return {"fixed_points": sols, "n_standard_monomials": int((~divisible).sum()), "basis_size": len(polys)}


# ------------------------------------------------------------------ control
def reaches_healthy(model: Model, clamps: dict[str, int], healthy_readout: dict[str, int],
                    full_space: bool = False) -> bool:
    """True if every initial state of the clamped system converges to a fixed point whose readout
    nodes equal ``healthy_readout``. By default only states that already satisfy the clamps are
    enumerated (every other state enters that set after one step); ``full_space`` enumerates all p^n."""
    p, nodes = model.p, model.nodes
    if full_space:
        X = state_table(model)
        T = transition(model, clamps, X)
    else:
        free = [i for i, v in enumerate(nodes) if v not in clamps]
        m = len(free)
        idx = np.arange(p ** m)
        X = np.zeros((p ** m, len(nodes)), dtype=np.int16)
        for j, i in enumerate(free):
            X[:, i] = (idx // p ** j) % p
        for v, c in clamps.items():
            X[:, nodes.index(v)] = c
        Tfull = transition(model, clamps, X)                           # indices in the full encoding
        T = np.zeros(p ** m, dtype=np.int64)
        for j, i in enumerate(free):
            T += ((Tfull // p ** i) % p) * p ** j
    fixed = T == np.arange(len(T))
    if not fixed.any():
        return False
    ok = np.ones(len(T), bool)
    for r, val in healthy_readout.items():
        ok &= X[:, nodes.index(r)] == val
    if not ok[fixed].all():                                            # some fixed point is unhealthy
        return False
    P = T.copy()
    for _ in range(int(np.ceil(np.log2(max(len(T), 2)))) + 1):
        P = P[P]
    return bool(fixed[P].all())                                        # no limit cycle; all fixed points healthy


def minimal_interventions(model: Model, mutant: dict[str, int], healthy_readout: dict[str, int],
                          wt_state: dict[str, int], max_size: int = MAX_INTERVENTION_SIZE) -> dict:
    """All minimum-cardinality clamp sets on non-mutated, non-readout nodes after which every initial
    state reaches a fixed point with the healthy readout. Exhaustive by increasing size."""
    base = {**model.wt_inputs, **mutant}
    cand = [v for v in model.nodes if v not in mutant and v not in model.readouts]
    n_tested = 0
    for size in range(0, max_size + 1):
        found = []
        for subset in itertools.combinations(cand, size):
            for values in itertools.product(range(model.p), repeat=size):
                iv = dict(zip(subset, values))
                n_tested += 1
                if reaches_healthy(model, {**base, **iv}, healthy_readout):
                    found.append(iv)
        if found:
            sets = []
            for iv in found:
                clamps = {**base, **iv}
                res = analyse(model, clamps)
                st = dict(zip(model.nodes, res["attractors"][0]["states"][0]))
                restored = len(res["attractors"]) == 1 and all(
                    st[v] == wt_state[v] for v in model.nodes if v not in mutant and v not in iv)
                sets.append({"clamps": iv, "restores_all_unclamped_nodes_to_wild_type": bool(restored)})
            return {"defined": True, "candidate_nodes": cand, "searched_up_to_size": size,
                    "minimal_size": size, "minimal_sets": sets, "none_found": False,
                    "n_clamp_combinations_tested": n_tested}
    return {"defined": True, "candidate_nodes": cand, "searched_up_to_size": max_size, "minimal_size": None,
            "minimal_sets": [], "none_found": True, "n_clamp_combinations_tested": n_tested}


# ------------------------------------------------------------------ runner
def _with_groebner(model: Model, clamps: dict[str, int] | None) -> dict:
    res = analyse(model, clamps)
    gb = groebner_fixed_points(model, clamps)
    res["fixed_points_groebner"] = gb["fixed_points"]
    res["n_standard_monomials"] = gb["n_standard_monomials"]
    res["groebner_basis_size"] = gb["basis_size"]
    res["groebner_equals_enumeration"] = bool(gb["fixed_points"] == res["fixed_points_enumeration"]
                                              and gb["n_standard_monomials"] == len(gb["fixed_points"]))
    if not res["groebner_equals_enumeration"]:
        raise RuntimeError(f"Groebner and enumeration disagree for {model.model_id} clamps={clamps}")
    if clamps:                                             # wild type and mutants: update-scheme robustness
        res["asynchronous"] = asynchronous_attractors(model, clamps)
        if res["asynchronous"]["fixed_points"] != res["fixed_points_enumeration"]:
            raise RuntimeError(f"asynchronous and synchronous fixed points differ for {model.model_id}")
    return res


def analyse_model(model: Model) -> dict:
    syms = {v: sy.Symbol(v) for v in model.nodes}
    out = {"model_id": model.model_id, "module": model.module, "wiring": model.wiring, "form": model.form,
           "p": model.p, "primary": model.primary, "nodes": model.nodes, "inputs": model.wt_inputs,
           "readouts": model.readouts, "update_rules": model.rules,
           "polynomials": {v: str(polynomial(model, v, syms).as_expr()) for v in model.regulators},
           "edges": [{"source": r, "target": t, "sign": s} for t, rs in model.regulators.items() for r, s in rs]}
    out["unclamped"] = _with_groebner(model, None)
    wt = _with_groebner(model, model.wt_inputs)
    out["wild_type"] = wt
    unique_fp = len(wt["attractors"]) == 1 and wt["attractors"][0]["type"] == "fixed_point"
    if unique_fp:
        st = dict(zip(model.nodes, wt["attractors"][0]["states"][0]))
        healthy = {r: st[r] for r in model.readouts}
        out["healthy_attractor"] = {"state": st, "readout": wt["attractors"][0]["readout"],
                                    "readouts_at_wild_type_level": bool(all(v == 1 for v in healthy.values()))}
    else:
        healthy, st = None, None
        out["healthy_attractor"] = None
    out["mutants"] = []
    for name in MUTANTS[(model.module, model.p)]:
        mut = parse_clamp(name)
        if any(v not in model.nodes for v in mut):
            continue
        clamps = {**model.wt_inputs, **mut}
        res = _with_groebner(model, clamps)
        res["name"] = name
        res["equals_wild_type_clamps"] = bool(clamps == model.wt_inputs)
        if healthy is None:
            res["healthy_basin_fraction"] = None
            res["control"] = {"defined": False,
                              "reason": "the wild type has no unique fixed-point attractor in this model"}
        else:
            hname = out["healthy_attractor"]["readout"]
            res["healthy_basin_fraction"] = float(res["basin_fraction_by_readout"].get(hname, 0.0))
            res["control"] = minimal_interventions(model, mut, healthy, st)
        out["mutants"].append(res)
    return out


def edge_evidence_table() -> pd.DataFrame:
    """Evidence table; DOI/PMID/titles are read from the cached Europe PMC records, never typed."""
    from . import literature as LT
    rec = {k: LT.record(k) for k in sorted({k for e in EDGES for k in e[6].split("|")})}
    rows = []
    for (module, src, tgt, sign, wirings, passage, keys, level, statement, conf) in EDGES:
        ks = keys.split("|")
        cite = "; ".join(f"{rec[k]['first_author']} {rec[k]['year']} ({rec[k]['journal']})" for k in ks)
        src_txt = ("Latypova et al. 2021 text + " if passage else "") + "primary paper: " + cite
        rows.append({"module": module, "source_node": src, "target_node": tgt, "sign": int(sign),
                     "wirings": wirings, "evidence_source": src_txt, "latypova_passage": passage,
                     "primary_reference": cite, "primary_doi": "; ".join(rec[k]["doi"] for k in ks),
                     "primary_pmid": "; ".join(str(rec[k]["pmid"]) for k in ks),
                     "primary_evidence_level": level, "supporting_statement": statement, "confidence": conf})
    return pd.DataFrame(rows)


def summarise(models: list[dict]) -> dict:
    """Cross-model comparison: does the conclusion for each mutant depend on field, form or wiring?"""
    rows = []
    for m in models:
        for mu in m["mutants"]:
            c = mu["control"]
            rows.append({"model_id": m["model_id"], "module": m["module"], "wiring": m["wiring"],
                         "form": m["form"], "p": m["p"], "mutant": mu["name"],
                         "healthy_basin_fraction": mu["healthy_basin_fraction"],
                         "n_attractors": len(mu["attractors"]), "n_limit_cycles": mu["n_limit_cycles"],
                         "async_n_attractors": mu["asynchronous"]["n_attractors"],
                         "async_n_complex_attractors": mu["asynchronous"]["n_complex_attractors"],
                         "control_defined": c["defined"],
                         "minimal_size": c.get("minimal_size"),
                         "n_minimal_sets": len(c.get("minimal_sets", [])),
                         "none_found": c.get("none_found")})
    wt_rows = []
    for m in models:
        w = m["wild_type"]
        wt_rows.append({"model_id": m["model_id"], "primary": m["primary"], "n_nodes": len(m["nodes"]),
                        "unclamped_fixed_points": m["unclamped"]["n_fixed_points"],
                        "unclamped_limit_cycles": m["unclamped"]["n_limit_cycles"],
                        "wt_fixed_points": w["n_fixed_points"], "wt_limit_cycles": w["n_limit_cycles"],
                        "wt_async_attractors": w["asynchronous"]["n_attractors"],
                        "wt_async_complex_attractors": w["asynchronous"]["n_complex_attractors"],
                        "healthy_attractor": None if m["healthy_attractor"] is None
                        else m["healthy_attractor"]["readout"],
                        "healthy_readouts_at_wild_type_level": None if m["healthy_attractor"] is None
                        else m["healthy_attractor"]["readouts_at_wild_type_level"]})
    return {"wild_type_table": wt_rows, "mutant_table": rows}


def run(out_dir) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    ev = edge_evidence_table()
    ev.to_csv(out_dir / "pds_edge_evidence.csv", index=False)
    models = [analyse_model(m) for m in all_models()]
    result = {
        "disclaimer": DISCLAIMER,
        "conventions": {
            "F3": "0 = loss, 1 = wild type, 2 = gain, for every node",
            "F2": "1 = normal/active and 0 = lost for activator-type nodes; for NOG, FGFR3, TNNI2 (inputs) "
                  "1 = excess and 0 = normal. F2 cannot represent loss of an inhibitor or gain of an activator.",
            "update": "synchronous; input nodes keep their value; clamped nodes are held",
            "wild_type": "all input nodes clamped to their wild-type value",
            "healthy_attractor": "the wild-type attractor when it is a unique fixed point, named by readout values",
            "intervention": "clamps on nodes other than the mutated node(s) and the readout nodes; success = "
                            "every initial state converges to a fixed point with the healthy readout values; "
                            f"exhaustive search by increasing size up to {MAX_INTERVENTION_SIZE}",
            "form_A": "canalizing lattice form: MIN = AND, MAX = OR, NOT(x) = p - 1 - x (modelling assumption)",
            "form_B": "additive threshold form: F3 clip(1 + sum sign*(x - 1), 0, 2); F2 [basal + activators > "
                      "inhibitors], basal = 1 only for nodes without activator (modelling assumption)",
            "state_order": "states are listed in the order of 'nodes'",
            "fixed_points": "sympy Groebner basis (lex, modulus p) with back-substitution, and exhaustive "
                            "enumeration; the two lists are required to be identical",
        },
        "primary_model": PRIMARY_MODEL, "node_notes": NODE_NOTES,
        "models": models, "summary": summarise(models)}
    (out_dir / "pds_attractors_and_control.json").write_text(json.dumps(result, indent=1))
    return result
