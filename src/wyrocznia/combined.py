"""Sondy na połączonych blokach cech i analiza przyrostu informacji (OpenSpec `e4-combined`).

Pytanie: czy reprezentacje modelu DNA wnoszą coś ponad trinukleotyd (Q1 = C − A) i czy to zasługa
pretrainingu (Q2 = C − B); wtórnie ponad trinukleotyd + k-mery (Q3 = D − D0). Drugi, niezależny od
nowych sond pomiar: AUC liczone tylko z par P–B o tej samej klasie trinukleotydu.

Plan analizy (zestawy, warstwy, statystyki, reguły interpretacji) zapisano przed uruchomieniem:
`openspec/changes/e4-combined/design.md`. Nic tu nie wybiera warstw ani wag — warstwy pochodzą z
pliku reguły D3 (`layer_selection.json`). Czyta wyłącznie `S_main`.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
import scipy.sparse as sp

from wyrocznia import analysis as A
from wyrocznia import metrics as M
from wyrocznia import probe as P

MODEL_BLOCKS = ("pre", "rand")


@dataclass(frozen=True)
class Block:
    """Jeden blok cech: katalog w `features/` oraz (dla modelu) pooling i warstwa."""

    source: str
    pool: str | None = None
    layer: int | None = None

    @property
    def label(self) -> str:
        return self.source if self.pool is None else f"{self.source}|{self.pool}|L{self.layer}"


# --- konfiguracja i reguła warstwy --------------------------------------------------------------


def combined_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Sekcja `combined` configu z kontrolą kompletności."""
    c = cfg.get("combined")
    if not c:
        raise KeyError("brak sekcji `combined` w configu")
    for key in ("layer_rule", "out_dir", "seeds", "sets"):
        if key not in c:
            raise KeyError(f"combined.{key}: brak w configu")
    return c


def read_layer_rule(path: str | Path) -> dict[str, tuple[str, int]]:
    """{"pre": (pool, warstwa), "rand": (pool, warstwa)} z pliku reguły D3 (`layer_selection.json`).

    Brak pliku = błąd: ta analiza nigdy nie wybiera warstwy sama (design P1).
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"brak pliku reguły wyboru warstwy: {path} — najpierw 07b_layers_s.py")
    d = json.loads(path.read_text())
    return {"pre": (d["pre"]["pool"], int(d["pre"]["layer"])),
            "rand": (d["rand_own_best"]["pool"], int(d["rand_own_best"]["layer"]))}


def expand_sets(sets: dict[str, Sequence[str]], rule: dict[str, tuple[str, int]],
                seeds: Sequence[int]) -> dict[str, list[Block]]:
    """Zestawy z configu → {nazwa: bloki}. Zestaw z „pre”/„rand” rozwija się na seedy (C → C_0, C_1…)."""
    out: dict[str, list[Block]] = {}
    for name, items in sets.items():
        if any(it in MODEL_BLOCKS for it in items):
            for k in seeds:
                blocks = []
                for it in items:
                    if it in MODEL_BLOCKS:
                        pool, layer = rule[it]
                        blocks.append(Block(f"{it}_s{k}", pool, layer))
                    else:
                        blocks.append(Block(it))
                out[f"{name}_{k}"] = blocks
        else:
            out[name] = [Block(it) for it in items]
    return out


# --- łączenie bloków -----------------------------------------------------------------------------


def stack_blocks(feat_root: str | Path, blocks: Sequence[Block], ids: Any, set_name: str = "S_main") -> Any:
    """Bloki cech połączone kolumnowo, każdy wczytany z kontrolą kolejności wariantów.

    Jeśli którykolwiek blok jest rzadki, wynik jest rzadki (CSR), inaczej gęsty. Wartości bloków
    są tylko rzutowane do float64 (float16/uint8 → float64 bez straty), nie przekształcane.
    """
    if not blocks:
        raise ValueError("pusty zestaw bloków")
    mats = [P.load_features(Path(feat_root) / b.source, set_name, ids, pool=b.pool, layer=b.layer)
            for b in blocks]
    if any(sp.issparse(m) for m in mats):
        parts = [m.astype(np.float64) if sp.issparse(m) else sp.csr_matrix(np.asarray(m, dtype=np.float64))
                 for m in mats]
        return sp.hstack(parts, format="csr")
    return np.hstack([np.asarray(m, dtype=np.float64) for m in mats])


# --- AUC wewnątrz klas trinukleotydu (design P5) ----------------------------------------------------


def within_groups(classes: Any, folds: Any) -> np.ndarray:
    """Grupa = klasa trinukleotydu × fold zewnętrzny (design P5).

    OOF to oceny 5 różnych modeli: pary z różnych foldów porównywałyby kalibrację modeli, nie warianty.
    """
    classes, folds = np.asarray(classes, dtype=np.int64), np.asarray(folds, dtype=np.int64)
    if len(classes) != len(folds):
        raise ValueError("classes i folds muszą mieć tę samą długość")
    return classes * (int(folds.max()) + 1) + folds


def trinuc_class(X: Any) -> np.ndarray:
    """Klasa trinukleotydu = indeks jedynki w wierszu cech one-hot (192 kolumny)."""
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    if X.ndim != 2 or not np.all(X.sum(axis=1) == 1):
        raise ValueError("cechy trinukleotydu muszą mieć dokładnie jedną jedynkę w wierszu")
    return X.argmax(axis=1).astype(np.int64)


class WithinGroupAUC:
    """AUC z par (P, B) z tej samej grupy, łącznie dla wszystkich grup z obiema etykietami.

    = Σ_grup (pary P>B + ½ remisów) / Σ_grup (#P · #B). Liczone na licznikach komórek
    (grupa, ranga wyniku), więc powtórzenie bootstrapu to dwa `bincount` — bez sortowania.
    W bootstrapie wariant wylosowanego wielokrotnie genu wchodzi tyle razy, ile go wylosowano.
    """

    def __init__(self, y: Any, score: Any, groups: Any) -> None:
        y = np.asarray(y).astype(np.int64)
        score = np.asarray(score, dtype=np.float64)
        groups = np.asarray(groups)
        if not (len(y) == len(score) == len(groups)):
            raise ValueError("y, score i groups muszą mieć tę samą długość")
        if np.isnan(score).any():
            raise ValueError("wynik zawiera NaN")
        _, g = np.unique(groups, return_inverse=True)
        _, r = np.unique(score, return_inverse=True)
        key = g.ravel().astype(np.int64) * (int(r.max()) + 1) + r.ravel()
        cells, self._cell = np.unique(key, return_inverse=True)   # komórki posortowane: grupa, potem wynik
        self._cell = self._cell.ravel()
        self._cell_group = (cells // (int(r.max()) + 1)).astype(np.int64)
        self._n_cells = len(cells)
        self._n_groups = int(g.max()) + 1
        self._y = y

    def _counts(self, idx: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
        cell = self._cell if idx is None else self._cell[idx]
        yy = self._y if idx is None else self._y[idx]
        pos = np.bincount(cell, weights=yy, minlength=self._n_cells)
        neg = np.bincount(cell, weights=1 - yy, minlength=self._n_cells)
        return pos, neg

    def compute(self, idx: np.ndarray | None = None) -> dict[str, float]:
        """AUC wewnątrz grup (NaN, gdy żadna grupa nie ma obu etykiet) + liczności."""
        pos, neg = self._counts(idx)
        cg = self._cell_group
        neg_cum = np.cumsum(neg)
        group_neg = np.bincount(cg, weights=neg, minlength=self._n_groups)
        group_pos = np.bincount(cg, weights=pos, minlength=self._n_groups)
        group_start = np.concatenate(([0.0], np.cumsum(group_neg)[:-1]))   # negatywy wcześniejszych grup
        neg_below = neg_cum - neg - group_start[cg]                       # B w tej grupie z niższym wynikiem
        wins = float(np.sum(pos * (neg_below + 0.5 * neg)))
        both = (group_pos > 0) & (group_neg > 0)
        pairs = float(np.sum(group_pos[both] * group_neg[both]))
        present = (group_pos + group_neg) > 0
        return {"auc": wins / pairs if pairs > 0 else float("nan"), "n_pairs": pairs,
                "n_groups_used": int(both.sum()), "n_groups_skipped": int((present & ~both).sum())}


def within_group_auc(y: Any, score: Any, groups: Any) -> dict[str, float]:
    """AUC wewnątrz grup na pełnych danych (wygodny skrót do `WithinGroupAUC`)."""
    return WithinGroupAUC(y, score, groups).compute()


def boot_within_matrix(y: Any, scores: dict[str, Any], groups: Any, genes: Any, n_boot: int,
                       seed: int) -> tuple[A.BootMatrix, dict[str, dict[str, float]]]:
    """Macierz AUC wewnątrz grup na tych samych próbach genów (`GeneBootstrap`) co reszta analiz."""
    names = list(scores)
    calc = {n: WithinGroupAUC(y, scores[n], groups) for n in names}
    gb = M.GeneBootstrap(np.asarray(genes), n_boot, seed)
    boot = np.empty((n_boot, len(names)))
    for b in range(n_boot):
        idx = gb.indices(b)
        for j, n in enumerate(names):
            boot[b, j] = calc[n].compute(idx)["auc"]
    full = {n: calc[n].compute() for n in names}
    bm = A.BootMatrix(names=names, boot=boot, point={n: full[n]["auc"] for n in names}, n_boot=n_boot, seed=seed)
    return bm, full


# --- analiza przyrostu (design P4) -------------------------------------------------------------------


def _strip_boot(d: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in d.items() if k != "boot"}


def _auc_ci(bm: A.BootMatrix, name: str) -> dict[str, float]:
    lo, hi = np.nanpercentile(bm.column(name), [2.5, 97.5])
    return {"auc": float(bm.point[name]), "ci_low": float(lo), "ci_high": float(hi)}


def seeded(prefix: str, seeds: Sequence[int]) -> list[str]:
    return [f"{prefix}_{k}" for k in seeds]


def incremental_analysis(bm: A.BootMatrix, seeds: Sequence[int]) -> dict[str, Any]:
    """Q1 = C − A, Q2 = C − B (rodzina z korektą Holma), Q3 = D − D0 (wtórne)."""
    C, B, D = seeded("C", seeds), seeded("B", seeds), seeded("D", seeds)
    q1 = A.pair_aggregate(bm, C, ["A"] * len(C))
    q2 = A.pair_aggregate(bm, C, B)
    q3 = A.pair_aggregate(bm, D, ["D0"] * len(D))
    p_holm = A.holm([q1["p"], q2["p"]])
    out = {
        "Q1": {**_strip_boot(q1), "p_holm": p_holm[0], "question": "C − A: czy pre dodaje coś do trinukleotydu"},
        "Q2": {**_strip_boot(q2), "p_holm": p_holm[1], "question": "C − B: czy przyrost to zasługa pretrainingu"},
        "Q3": {**_strip_boot(q3), "secondary": True, "question": "D − D0: czy pre dodaje coś do trinukleotydu + k-merów"},
        "auc": {n: _auc_ci(bm, n) for n in bm.names},
        "mean_auc": {g: float(np.mean([bm.point[n] for n in seeded(g, seeds)])) for g in ("B", "C", "D")},
    }
    return out


def within_analysis(bm: A.BootMatrix, full: dict[str, dict[str, float]], pre: Sequence[str],
                    rand: Sequence[str]) -> dict[str, Any]:
    """AUC wewnątrz klas trinukleotydu każdej metody z CI + Δ pre − rand (średnia seedów)."""
    d = A.pair_aggregate(bm, list(pre), list(rand))
    return {
        "per_method": {n: {**_auc_ci(bm, n), "n_pairs": full[n]["n_pairs"],
                           "n_groups_used": full[n]["n_groups_used"],
                           "n_groups_skipped": full[n]["n_groups_skipped"]} for n in bm.names},
        "pre_minus_rand": _strip_boot(d),
        "mean_pre": float(np.mean([bm.point[n] for n in pre])),
        "mean_rand": float(np.mean([bm.point[n] for n in rand])),
    }


# --- przebieg całości (scripts/07c_combined.py) --------------------------------------------------------


def _to_jsonable(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer, np.bool_)):
        return obj.item()
    return obj


def _read_oof(path: Path, ids: np.ndarray) -> pd.DataFrame:
    oof = pd.read_parquet(path)
    if not np.array_equal(oof["variation_id"].to_numpy(), ids):
        raise ValueError(f"{path.name}: kolejność OOF ≠ S_main")
    return oof


def t3_row(name: str, blocks: Sequence[Block], n_features: int, s: dict[str, Any], source: str,
           commit: str) -> dict[str, Any]:
    """Wiersz tabeli T3 (jeden zestaw cech)."""
    return {
        "set": name, "blocks": " + ".join(b.label for b in blocks), "n_features": int(n_features),
        "auc": s["auc"], "ci_low": s["ci_low"], "ci_high": s["ci_high"], "pr_auc": s.get("pr_auc"),
        "C_per_fold": " ".join(f"{c:g}" for c in s.get("C_per_fold", [])),
        "C_edge_folds": s.get("C_edge_folds"), "n_conv_warnings": s.get("n_conv_warnings"),
        "source": source, "git_commit": commit,
    }


def run_combined(cfg: dict[str, Any], s_main: pd.DataFrame, feat_root: str | Path, probe_dir: str | Path,
                 out_dir: str | Path, tables_dir: str | Path, layer_rule: str | Path, commit: str = "unknown",
                 force: bool = False, log: Any = print) -> dict[str, Any]:
    """Sondy zestawów, analiza Q1–Q3 i AUC wewnątrz klas; zapis OOF, `combined.json`, T3.

    Zestawy z `combined.existing` biorą OOF sondy pojedynczej z `probe_dir` (bez liczenia).
    Sondy z gotowym wynikiem przy tej samej siatce C są pomijane, chyba że `force`.
    """
    c = combined_params(cfg)
    pp = P.probe_params(cfg)
    st = M.stats_params(cfg)
    seeds = list(c["seeds"])
    feat_root, probe_dir, out_dir, tables_dir = map(Path, (feat_root, probe_dir, out_dir, tables_dir))
    out_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    ids = s_main["variation_id"].to_numpy()
    y, genes, folds = s_main["label"].to_numpy(), s_main["gene"].to_numpy(), s_main["fold"].to_numpy()

    rule = read_layer_rule(layer_rule)
    sets = expand_sets(c["sets"], rule, seeds)
    existing = c.get("existing", {}) or {}

    # --- 1. sondy -----------------------------------------------------------------------------------------
    state_path = out_dir / "run_state.json"
    state = json.loads(state_path.read_text()) if state_path.exists() else {}
    rows, scores, timing = [], {}, {}
    for name, blocks in sets.items():
        if name in existing:
            src = existing[name]
            oof = _read_oof(probe_dir / P.oof_filename(src), ids)
            summ = pd.read_csv(probe_dir / "summary.csv")
            r = summ[(summ["features"] == src) & summ["pool"].isna()].iloc[0]
            s = {"auc": r["auc"], "ci_low": r["ci_low"], "ci_high": r["ci_high"], "pr_auc": r["pr_auc"],
                 "C_per_fold": [float(v) for v in str(r["C_per_fold"]).split()],
                 "C_edge_folds": r.get("C_edge_folds"), "n_conv_warnings": r.get("n_conv_warnings")}
            n_feat = P.load_features(feat_root / src, "S_main", ids).shape[1]
            rows.append(t3_row(name, blocks, n_feat, s, f"istniejąca sonda {src}", commit))
            scores[name] = oof["score"].to_numpy()
            continue
        oof_path = out_dir / P.oof_filename(name)
        done = state.get(name)
        if not force and done and done.get("C_grid") == list(pp["C_grid"]) and oof_path.exists():
            s, n_feat = done["summary"], done["n_features"]
            log(f"  {name:<5} gotowe (pomijam)  AUC {s['auc']:.4f}")
        else:
            t0 = time.perf_counter()
            X = stack_blocks(feat_root, blocks, ids)
            res = P.run_probe(X, y, genes, folds, ids=ids, cfg=cfg)
            P.save_oof(res, out_dir, name)
            s = {k: v for k, v in res.summary.items() if k != "confusion"}
            n_feat = X.shape[1]
            timing[name] = time.perf_counter() - t0
            state[name] = {"C_grid": list(pp["C_grid"]), "n_features": int(n_feat), "summary": _to_jsonable(s),
                           "seconds": timing[name]}
            state_path.write_text(json.dumps(state, indent=1))
            log(f"  {name:<5} {' + '.join(b.label for b in blocks):<52} AUC {s['auc']:.4f} "
                f"[{s['ci_low']:.4f}; {s['ci_high']:.4f}]  ({timing[name]:.0f} s)")
        rows.append(t3_row(name, blocks, n_feat, s, "sonda łączona", commit))
        scores[name] = _read_oof(oof_path, ids)["score"].to_numpy()

    # --- 2. przyrost Q1–Q3 -------------------------------------------------------------------------------
    bm = A.boot_auc_matrix(y, scores, genes, n_boot=st["n_boot"], seed=st["seed"])
    inc = incremental_analysis(bm, seeds)

    # --- 3. AUC wewnątrz klas trinukleotydu --------------------------------------------------------------
    tri_src = c.get("trinuc_features", "baseline_trinuc")
    groups = within_groups(trinuc_class(P.load_features(feat_root / tri_src, "S_main", ids)), folds)
    w_scores: dict[str, np.ndarray] = {tri_src: _read_oof(probe_dir / P.oof_filename(tri_src), ids)["score"].to_numpy()}
    for extra in c.get("within_extra", []) or []:
        w_scores[extra] = _read_oof(probe_dir / P.oof_filename(extra), ids)["score"].to_numpy()
    pre_cols, rand_cols = [], []
    for g, cols in (("pre", pre_cols), ("rand", rand_cols)):
        pool, layer = rule[g]
        for k in seeds:
            m = f"{g}_s{k}"
            col = A.column_name(m, pool, layer)
            w_scores[col] = _read_oof(probe_dir / P.oof_filename(m, pool, layer), ids)["score"].to_numpy()
            cols.append(col)
    bmw, full = boot_within_matrix(y, w_scores, groups, genes, n_boot=st["n_boot"], seed=st["seed"])
    within = within_analysis(bmw, full, pre_cols, rand_cols)

    # --- 4. zapis -------------------------------------------------------------------------------------------
    report = {
        "plan": "openspec/changes/e4-combined/design.md (commit 87f5b84), status: eksploracyjne",
        "layer_rule": {"pre": list(rule["pre"]), "rand": list(rule["rand"])},
        "sets": {n: [b.label for b in bl] for n, bl in sets.items()},
        "incremental": inc, "within_trinuc": within,
        "n": int(len(s_main)), "n_genes": int(pd.Series(genes).nunique()),
        "n_boot": bm.n_boot, "boot_seed": bm.seed, "C_grid": list(pp["C_grid"]),
        "probe_seconds": timing, "git_commit": commit,
    }
    (out_dir / "combined.json").write_text(json.dumps(_to_jsonable(report), indent=1, ensure_ascii=False))
    order = {n: i for i, n in enumerate(["A", "D0"] + seeded("B", seeds) + seeded("C", seeds) + seeded("D", seeds))}
    t3 = pd.DataFrame(rows).sort_values("set", key=lambda s: s.map(lambda n: order.get(n, len(order))))
    t3.to_csv(tables_dir / "T3_combined.csv", index=False)
    return report
