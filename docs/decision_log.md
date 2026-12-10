---
title: "Decision log"
---

Each decision with date, who decided, and why. Analysis-ready products are versioned against these.

| Date | Decision | Who | Reason |
|---|---|---|---|
| 2026-12-10 | Common climate grid is PRISM daily at 4 km | Mike | 800 m adds no precipitation information and little for seasonal questions; matches gridMET; pull 800 m points only if a specific analysis needs them |
| 2026-12-10 | Hourly data (RAWS, RTMA) only in windows around fire dates, for respond-horizon questions | Mike | Keeps volumes small; daily data answers plan and mitigate questions |
| 2026-12-10 | Fuel, vegetation and fire products used as published, with documented limitations | Mike | Team expertise is weather and climate; fuel questions go to partners |
| 2026-12-10 | Analyses run for all fires combined, and lightning- and human-caused fires separately | Mike | Different weather controls (spring wind vs monsoon-onset lightning) |
| 2026-12-10 | Seasons defined from data before pathway analyses (analyses/01) | Mike | Every lag and sequence analysis depends on season definitions |
| 2026-12-10 | Fire year proposed as Oct 1 - Sep 30 (water year), pending analyses/01 | Mike (proposed) | Matches water-year summaries; fall has fewest fires |
| 2026-12-10 | No NLDN access; use FOD cause, NCEI SWDI daily tiles, GOES GLM | Mike | NLDN is licensed |
| 2026-12-10 | Analyses by Mike Crimmins and Matt Meko; code in Quarto (Mike in R) | Mike | |
