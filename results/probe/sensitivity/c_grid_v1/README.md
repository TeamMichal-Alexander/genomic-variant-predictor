# Analiza wrażliwości: stara siatka C

Wyniki baseline'ów ze **starą siatką** `C ∈ {0.001, 0.01, 0.1, 1}` (przed decyzją zespołu
2026-11-15, plan analizy S_main D1). Główne wyniki liczone są z siatką `[1e-6 … 1]`
(`results/probe/summary.csv`). Pliki przeniesione bez zmian (commit `7ed43ff`).

| Cechy | AUC [CI 95%] | C w foldach |
|---|---|---|
| trinukleotyd | 0,586 [0,577; 0,595] | 1 / 0,01 / 1 / 0,001 / 1 |
| k-mery | 0,571 [0,560; 0,581] | 0,001 we wszystkich (krawędź) |
