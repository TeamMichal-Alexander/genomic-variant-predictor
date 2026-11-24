"""Ewaluacja zamrożonych predykcji dla zbioru T (OpenSpec `e9-evaluate-t`, capability `timetest-evaluation`).

Plan: `openspec/changes/e9-evaluate-t/design.md` (E1–E10), TECHNICAL §13.5.

Czysta funkcja: dostaje tabelę predykcji, etykiety, prerejestrację i aneks; niczego nie uczy,
nie czyta cech i nie zna ścieżki pliku etykiet (to robi wyłącznie skrypt 09). Lista metod,
hipotez i poziom istotności pochodzą z `results/prereg.json` i z aneksu.
"""

from __future__ import annotations

import json
import subprocess
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

from . import analysis as A
from . import combined as CB
from . import metrics as M
from .utils import REPO_ROOT, git_commit, sha256_file

REQUIRED = ("predictions", "manifest", "out_dir", "rehearsal_dir", "table", "figure", "run_log",
            "descriptive_pairs", "roc_methods")
CHANCE = "chance"
SENS_SITE, SENS_VARSPLIT = "sens_site_", "sens_varsplit_"


def eval_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Sekcja `evaluate` konfiguracji z kontrolą kluczy."""
    if "evaluate" not in cfg:
        raise KeyError("brak sekcji `evaluate` w konfiguracji")
    p = cfg["evaluate"]
    missing = [k for k in REQUIRED if k not in p]
    if missing:
        raise KeyError(f"sekcja `evaluate`: brak kluczy {missing}")
    return p


# ---------------------------------------------------------------- wejścia i warunki dostępu

def tag_exists(tag: str, root: Path = REPO_ROOT) -> bool:
    r = subprocess.run(["git", "rev-parse", "-q", "--verify", f"refs/tags/{tag}"], cwd=root, capture_output=True)
    return r.returncode == 0


def check_access(root: Path, predictions_tag: str, tagged_files: list[tuple[str, str]], predictions_rel: str,
                 manifest_rel: str, labels_path: Path, labels_sha: str | None,
                 matches: Any = None) -> None:
    """Warunki przed odczytem etykiet (design E2). Każdy niespełniony = błąd; plik etykiet nie jest otwierany.

    Kolejność: tag predykcji → pliki równe wersjom pod tagami → suma predykcji z manifestu →
    suma pliku etykiet z manifestu danych. Suma pliku etykiet jest liczona, ale treść nie jest czytana.
    """
    from . import timetest as TT

    matches = matches or TT.file_matches_tag
    if not tag_exists(predictions_tag, root):
        raise PermissionError(f"brak taga `{predictions_tag}` — predykcje nie są zamrożone, etykiet nie otwieram")
    for rel, tag in tagged_files:
        if not matches(rel, tag, root):
            raise PermissionError(f"{rel} na dysku różni się od wersji pod tagiem `{tag}`")
    manifest = json.loads((root / manifest_rel).read_text())
    if sha256_file(root / predictions_rel) != manifest["predictions"]["sha256"]:
        raise PermissionError("plik predykcji ma inną sumę SHA-256 niż w manifeście")
    if not labels_sha:
        raise PermissionError("brak sumy SHA-256 pliku etykiet w manifeście danych")
    if not Path(labels_path).exists():
        raise FileNotFoundError(f"brak pliku etykiet: {labels_path}")
    if sha256_file(labels_path) != labels_sha:
        raise PermissionError("plik etykiet ma inną sumę SHA-256 niż zapisana przy budowie zbiorów")


def align_labels(pred: pd.DataFrame, labels: pd.DataFrame, label_col: str = "label_2026",
                 stars_col: str = "stars_2026") -> tuple[np.ndarray, np.ndarray]:
    """Etykiety i gwiazdki w kolejności pliku predykcji (łączenie po `variation_id`)."""
    if pred["variation_id"].duplicated().any() or labels["variation_id"].duplicated().any():
        raise ValueError("powtórzone identyfikatory wariantów")
    if set(pred["variation_id"]) != set(labels["variation_id"]):
        raise ValueError("zbiór wariantów w etykietach jest inny niż w pliku predykcji")
    lab = labels.set_index("variation_id").loc[pred["variation_id"]]
    y = lab[label_col].to_numpy()
    if not np.isin(y, (0, 1)).all():
        raise ValueError("etykiety muszą mieć wartości 0/1")
    return y.astype(np.int64), lab[stars_col].to_numpy().astype(np.int64)


# ---------------------------------------------------------------- metryki metod

def _col(pred: pd.DataFrame, name: str) -> np.ndarray:
    if name not in pred.columns:
        raise KeyError(f"w pliku predykcji brakuje kolumny `{name}`")
    return pred[name].to_numpy(dtype=np.float64)


def method_metrics(pred: pd.DataFrame, y: np.ndarray, genes: np.ndarray, name: str, seeds: list[int],
                   st: dict[str, int]) -> dict[str, Any]:
    """AUC + CI 95% (bootstrap po genach), PR-AUC, liczności; z predykcją binarną także metryki progowe."""
    score = _col(pred, f"score_{name}")
    decision = pred[f"pred_{name}"].to_numpy() if f"pred_{name}" in pred.columns else None
    out = M.classification_metrics(y, score, genes, decision)
    b = M.bootstrap_auc(y, score, genes, st["n_boot"], st["seed"])
    out.update(ci_low=b["ci_low"], ci_high=b["ci_high"], n_boot_skipped=b["n_skipped"])
    per_seed = [M.auc(y, _col(pred, f"score_{name}_s{k}")) for k in seeds if f"score_{name}_s{k}" in pred.columns]
    if per_seed:
        out["per_seed_auc"] = per_seed
        out["seed_summary"] = M.seed_summary(per_seed) if len(per_seed) > 1 else {"mean": per_seed[0], "n": 1}
    return out


def pair(pred: pd.DataFrame, y: np.ndarray, genes: np.ndarray, a: str, b: str, st: dict[str, int]) -> dict[str, Any]:
    """ΔAUC = AUC(a) − AUC(b), sparowany bootstrap po genach; p dwustronne, etykieta efektu."""
    r = M.paired_bootstrap(y, _col(pred, f"score_{a}"), _col(pred, f"score_{b}"), genes, st["n_boot"], st["seed"])
    r.pop("deltas")
    r["label"] = M.classify_effect(r["delta"], r["ci_low"], r["ci_high"])
    r.update(a=a, b=b)
    return r


# ---------------------------------------------------------------- hipotezy

def test_chance(y: np.ndarray, score: np.ndarray, genes: np.ndarray, direction: str, st: dict[str, int],
                return_dist: bool = False) -> dict[str, Any]:
    """Test permutacyjny wobec 0,5 w zadeklarowanym kierunku + CI AUC z bootstrapu po genach.

    Kierunek „less”: ogon dolny = ogon górny dla wyniku z przeciwnym znakiem (AUC(−s) = 1 − AUC(s)).
    Raportowane AUC dotyczy zawsze wyniku w oryginalnym znaku.
    """
    sign = 1.0 if direction == "greater" else -1.0
    t = M.permutation_test(y, sign * score, st["n_perm"], st["seed"], return_dist=return_dist)
    b = M.bootstrap_auc(y, score, genes, st["n_boot"], st["seed"])
    auc = M.auc(y, score)
    out = {"test": "permutation", "auc": auc, "p": float(t["p"]), "p_floor": 1.0 / (1 + st["n_perm"]),
           "ci_low": b["ci_low"], "ci_high": b["ci_high"],
           "direction_ok": bool(auc > 0.5 if direction == "greater" else auc < 0.5),
           "ci_excludes_chance": bool(b["ci_low"] > 0.5 if direction == "greater" else b["ci_high"] < 0.5)}
    if return_dist:
        out["perm_aucs"] = t["perm_aucs"] if sign > 0 else 1.0 - t["perm_aucs"]
    return out


def test_pair(pred: pd.DataFrame, y: np.ndarray, genes: np.ndarray, a: str, b: str, direction: str,
              st: dict[str, int]) -> dict[str, Any]:
    """Sparowany bootstrap metoda − komparator; p dwustronne, kierunek sprawdzany osobno."""
    r = pair(pred, y, genes, a, b, st)
    return {"test": "paired_bootstrap", "delta": r["delta"], "ci_low": r["ci_low"], "ci_high": r["ci_high"],
            "p": float(r["p"]), "p_floor": float(r["p_floor"]), "auc_a": r["auc_a"], "auc_b": r["auc_b"],
            "label": r["label"], "n_skipped": r["n_skipped"],
            "direction_ok": bool(r["delta"] > 0 if direction == "greater" else r["delta"] < 0)}


def _verdict(direction_ok: bool, p: float, alpha: float) -> str:
    if p < alpha and direction_ok:
        return "potwierdzona"
    return "niepotwierdzona (kierunek przeciwny)" if p < alpha else "niepotwierdzona"


def run_hypotheses(pred: pd.DataFrame, y: np.ndarray, genes: np.ndarray, prereg: dict[str, Any],
                   st: dict[str, int]) -> tuple[list[dict[str, Any]], np.ndarray | None]:
    """Wszystkie hipotezy z prerejestracji z werdyktami; rozkład permutacji hipotezy metody głównej do F3."""
    alpha, out, dist = float(prereg["alpha"]), [], None
    for h in prereg["hypotheses"]:
        if h["comparator"] == CHANCE:
            want = h["method"] == prereg["primary"] and h["direction"] == "greater"
            r = test_chance(y, _col(pred, f"score_{h['method']}"), genes, h["direction"], st, return_dist=want)
            if want:
                dist = r.pop("perm_aucs")
        else:
            r = test_pair(pred, y, genes, h["method"], h["comparator"], h["direction"], st)
        r["p_is_floor"] = bool(r["p"] <= 0.0)
        r["p_used"] = max(r["p"], r["p_floor"])          # p = 0 → dolna granica przed korektą (design E5)
        out.append({**{k: h[k] for k in ("id", "role", "statement", "method", "comparator", "direction")}, **r})
    sec = [h for h in out if h["role"] == "secondary"]
    for h, p_adj in zip(sec, A.holm([h["p_used"] for h in sec])):
        h["p_holm"] = float(p_adj)
    for h in out:
        h["p_decision"] = h.get("p_holm", h["p_used"])
        h["verdict"] = _verdict(h["direction_ok"], h["p_decision"], alpha)
        h["confirmed"] = h["verdict"] == "potwierdzona"
        if h["test"] == "permutation":                   # test (warianty) a CI (geny) — design E6
            h["ci_disagrees"] = bool((h["p_decision"] < alpha) != h["ci_excludes_chance"])
    return out, dist


# ---------------------------------------------------------------- analizy opisowe i wrażliwości

def within(y: np.ndarray, score: np.ndarray, groups: np.ndarray) -> dict[str, Any]:
    """AUC wewnątrz grup + liczba grup mających obie klasy."""
    r = CB.within_group_auc(y, score, groups)
    return {"auc": float(r["auc"]), "n_groups_both_classes": int(r["n_groups_used"]),
            "n_groups_one_class": int(r["n_groups_skipped"])}


def descriptive(pred: pd.DataFrame, y: np.ndarray, genes: np.ndarray, tri: np.ndarray, prereg: dict[str, Any],
                extra_pairs: list[list[str]], st: dict[str, int]) -> dict[str, Any]:
    """Analizy bez reguły decyzyjnej: porównania opisowe, AUC wewnątrz genów i klas trinukleotydu, liczności."""
    main = prereg["primary"]
    pairs = [(main, c) for c in list(prereg["comparator_ids"]) + list(prereg["extra_comparator_ids"])]
    pairs += [tuple(p) for p in extra_pairs]
    gene_codes = np.unique(genes, return_inverse=True)[1]
    return {
        "note": "analizy opisowe — bez reguły decyzyjnej",
        "comparisons": [pair(pred, y, genes, a, b, st) for a, b in pairs],
        "within_gene": {m: within(y, _col(pred, f"score_{m}"), gene_codes) for m in prereg["methods"]},
        "within_trinuc": {m: within(y, _col(pred, f"score_{m}"), tri) for m in prereg["methods"]},
        "counts": {"n": int(len(y)), "VUS_to_B": int((y == 0).sum()), "VUS_to_P": int((y == 1).sum()),
                   "n_genes": int(len(np.unique(genes)))},
    }


def sensitivity(pred: pd.DataFrame, y: np.ndarray, genes: np.ndarray, stars: np.ndarray, prereg: dict[str, Any],
                addendum: dict[str, Any], st: dict[str, int], allow_missing_varsplit: bool = False) -> dict[str, Any]:
    """Trzy analizy wrażliwości z aneksu (pooling `site`, gwiazdki, podział wariantowy) — bez werdyktów."""
    seeds, s = list(prereg["seeds"]), addendum["sensitivity"]
    twin = {"pre": prereg["primary"], "rand": prereg["comparator_ids"][0]}
    site_models = list(s["site"]["models"])
    site = {"note": "analiza wrażliwości — bez reguły decyzyjnej",
            "methods": {f"{SENS_SITE}{m}": method_metrics(pred, y, genes, f"{SENS_SITE}{m}", seeds, st) for m in site_models},
            "vs_down": [pair(pred, y, genes, f"{SENS_SITE}{m}", twin[m], st) for m in site_models if m in twin]}
    if {"pre", "rand"} <= set(site_models):
        site["pre_minus_rand"] = pair(pred, y, genes, f"{SENS_SITE}pre", f"{SENS_SITE}rand", st)

    k = int(s["stars"]["min_stars"])
    mask = stars >= k
    sub: dict[str, Any] = {"note": "analiza wrażliwości — bez reguły decyzyjnej", "min_stars": k, "n": int(mask.sum()),
                           "n_B": int((y[mask] == 0).sum()), "n_P": int((y[mask] == 1).sum())}
    if sub["n_B"] > 0 and sub["n_P"] > 0:
        ps = pred[mask].reset_index(drop=True)
        sub["methods"] = {m: method_metrics(ps, y[mask], genes[mask], m, seeds, st) for m in prereg["methods"]}
    else:
        sub["methods"] = None                              # podzbiór z jedną klasą — AUC nieokreślone

    vs_names = list(s["varsplit"]["methods"])
    if all(f"score_{SENS_VARSPLIT}{m}" in pred.columns for m in vs_names):
        vs: dict[str, Any] = {"note": "analiza wrażliwości — bez reguły decyzyjnej; " + s["varsplit"]["caveat"],
                              "methods": {f"{SENS_VARSPLIT}{m}": method_metrics(pred, y, genes, f"{SENS_VARSPLIT}{m}", seeds, st)
                                          for m in vs_names},
                              "vs_gene_split": [pair(pred, y, genes, f"{SENS_VARSPLIT}{m}", m, st) for m in vs_names]}
        main = prereg["primary"]
        if main in vs_names and "trinuc" in vs_names:
            vs["main_minus_trinuc"] = pair(pred, y, genes, f"{SENS_VARSPLIT}{main}", f"{SENS_VARSPLIT}trinuc", st)
    elif allow_missing_varsplit:
        vs = {"skipped": "brak kolumn podziału wariantowego (próba na S_main)"}
    else:
        raise KeyError("w pliku predykcji brakuje kolumn podziału wariantowego")
    return {"site": site, "stars": sub, "varsplit": vs}


# ---------------------------------------------------------------- całość

def evaluate(pred: pd.DataFrame, y: np.ndarray, stars: np.ndarray, tri: np.ndarray, prereg: dict[str, Any],
             addendum: dict[str, Any], st: dict[str, int], extra_pairs: list[list[str]] | None = None,
             allow_missing_varsplit: bool = False) -> tuple[dict[str, Any], np.ndarray | None]:
    """Pełna ewaluacja według prerejestracji i aneksu. Zwraca (wyniki, rozkład AUC z permutacji do F3)."""
    y, stars, tri = np.asarray(y).astype(np.int64), np.asarray(stars), np.asarray(tri)
    if not (len(pred) == len(y) == len(stars) == len(tri)):
        raise ValueError("predykcje, etykiety, gwiazdki i klasy trinukleotydu mają różne długości")
    genes, seeds = pred["gene"].to_numpy(), list(prereg["seeds"])
    for m in prereg["methods"]:
        _col(pred, f"score_{m}")                              # brak kolumny metody = błąd z nazwą (design E1)
    hyps, dist = run_hypotheses(pred, y, genes, prereg, st)
    res = {
        "n": int(len(y)), "n_B": int((y == 0).sum()), "n_P": int((y == 1).sum()),
        "n_genes": int(len(np.unique(genes))), "alpha": float(prereg["alpha"]), "primary": prereg["primary"],
        "methods": {m: method_metrics(pred, y, genes, m, seeds, st) for m in prereg["methods"]},
        "hypotheses": hyps,
        "descriptive": descriptive(pred, y, genes, tri, prereg, extra_pairs or [], st),
        "sensitivity": sensitivity(pred, y, genes, stars, prereg, addendum, st, allow_missing_varsplit),
        "stats": dict(st),
        "note_ensemble": "wynik metody = średnia seedów; jego AUC może być nieco wyższe niż średnia AUC seedów",
    }
    return res, dist


def roc_points(pred: pd.DataFrame, y: np.ndarray, methods: list[str], labels: dict[str, str],
               max_points: int = 400) -> dict[str, dict[str, Any]]:
    """Punkty krzywych ROC (przerzedzone) do wykresu F3 — dane zbiorcze, bez etykiet wariantów."""
    out = {}
    for m in methods:
        if f"score_{m}" not in pred.columns:
            continue
        s = _col(pred, f"score_{m}")
        fpr, tpr, _ = roc_curve(y, s)
        idx = np.unique(np.linspace(0, len(fpr) - 1, min(max_points, len(fpr))).astype(int))
        out[m] = {"fpr": fpr[idx].tolist(), "tpr": tpr[idx].tolist(), "auc": M.auc(y, s), "label": labels.get(m, m)}
    return out


# ---------------------------------------------------------------- raport

def t7_rows(res: dict[str, Any], labels: dict[str, str]) -> list[dict[str, Any]]:
    """Tabela T7: wiersz na metodę i na hipotezę."""
    rows = []
    for m, r in res["methods"].items():
        ss = r.get("seed_summary", {})
        rows.append({"rodzaj": "metoda", "id": m, "opis": labels.get(m, m), "auc": r["auc"], "ci_low": r["ci_low"],
                     "ci_high": r["ci_high"], "pr_auc": r["pr_auc"], "macro_f1": r["macro_f1"],
                     "balanced_accuracy": r["balanced_accuracy"], "auc_seedy_srednia": ss.get("mean"),
                     "auc_seedy_sd": ss.get("sd"), "n": r["n"], "n_B": r["n_B"], "n_P": r["n_P"]})
    for h in res["hypotheses"]:
        rows.append({"rodzaj": f"hipoteza ({h['role']})", "id": h["id"], "opis": h["statement"],
                     "auc": h.get("auc"), "delta": h.get("delta"), "ci_low": h["ci_low"], "ci_high": h["ci_high"],
                     "p": h["p_used"], "p_ponizej_granicy": h["p_is_floor"], "p_holm": h.get("p_holm"),
                     "werdykt": h["verdict"], "rozbieznosc_test_ci": h.get("ci_disagrees")})
    return rows


def _plain(o: Any) -> Any:
    """Typy numpy → typy JSON."""
    if isinstance(o, dict):
        return {str(k): _plain(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_plain(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.generic):
        return o.item()
    return o


def save_report(res: dict[str, Any], out_dir: Path, tables_dir: Path, table_name: str, run_log: str,
                info: dict[str, Any], labels: dict[str, str]) -> dict[str, Path]:
    """`metrics.json`, tabela T7 i wiersz w dzienniku uruchomień (plik tylko dopisywany)."""
    out_dir, tables_dir = Path(out_dir), Path(tables_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    run = {"date": datetime.now().isoformat(timespec="seconds"), "git_commit": git_commit(), **info}
    paths = {"metrics": out_dir / "metrics.json", "table": tables_dir / table_name, "run_log": out_dir / run_log}
    paths["metrics"].write_text(json.dumps(_plain({**res, "run": run}), indent=1, ensure_ascii=False) + "\n")
    pd.DataFrame(t7_rows(res, labels)).to_csv(paths["table"], index=False)
    with open(paths["run_log"], "a", encoding="utf-8") as f:
        f.write(json.dumps(_plain(run), ensure_ascii=False) + "\n")
    return paths


# ---------------------------------------------------------------- próba na S_main

def oof_path(spec: dict[str, Any], seed: int | None, probe_dir: Path) -> Path:
    """Plik OOF tej samej sondy z walidacji krzyżowej na `S_main`."""
    from . import probe as P

    kind = spec["kind"]
    if kind == "baseline":
        return probe_dir / P.oof_filename(spec["features"])
    if kind == "model":
        return probe_dir / P.oof_filename(f"{spec['model']}_s{seed}", spec["pool"], spec["layer"])
    if kind == "combined":
        return probe_dir / "combined" / f"oof_{spec['set']}_{seed}.parquet"
    key = "K" if "trinuc" in spec["blocks"] else "A3"
    return probe_dir / "abs" / f"oof_{key}_{spec['model']}_s{seed}.parquet"


def rehearsal_predictions(specs: list[dict[str, Any]], s_main: pd.DataFrame, probe_dir: Path,
                          llr: dict[str, np.ndarray] | None, llr_method: str | None,
                          threshold: float = 0.5) -> pd.DataFrame:
    """Pseudo-plik predykcji dla `S_main` z zapisanych OOF, pod tymi samymi nazwami kolumn co dla T."""
    ids = s_main["variation_id"].to_numpy()
    cols: dict[str, np.ndarray] = {}
    for spec in specs:
        if spec["train"] != "S_main":
            continue
        per_seed = []
        for seed in spec["seeds"]:
            o = pd.read_parquet(oof_path(spec, seed, probe_dir))
            if not np.array_equal(o["variation_id"].to_numpy(), ids):
                raise ValueError(f"OOF sondy {spec['name']} (seed {seed}): kolejność ≠ S_main")
            sc = o["score"].to_numpy(dtype=np.float64)
            per_seed.append(sc)
            if seed is not None:
                cols[f"score_{spec['name']}_s{seed}"] = sc
        mean = np.mean(per_seed, axis=0)
        cols[f"score_{spec['name']}"] = mean
        cols[f"pred_{spec['name']}"] = (mean >= threshold).astype(np.int8)
    if llr_method and llr:
        for k, v in llr.items():
            cols[f"score_{llr_method}_{k}"] = v
        cols[f"score_{llr_method}"] = np.mean(list(llr.values()), axis=0)
    return pd.DataFrame({"variation_id": ids, "gene": s_main["gene"].to_numpy(), **{c: cols[c] for c in sorted(cols)}})
