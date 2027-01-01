---
title: "Walkthroughs: explore an analysis in RStudio"
---

A walkthrough is a short R script that takes one analysis apart on a small slice of data: load it, do the main calculation by hand, check it against the project's own function, then change something and see what happens. Each takes about 20 minutes on a laptop.

**They are optional.** No analysis waits for one, and they can be done in any order, at any time.

## How to use one

1. In RStudio, open the project, click **Pull** in the Git tab, and open the script in `walkthroughs/`.
2. Run it a line at a time with Ctrl+Enter. **LOOK** says what to notice, and **TRY** suggests something to change.
3. When something is unclear or looks wrong, tell Claude the walkthrough and step number.

To keep your own changes, save the script under a new name that starts with `my_`. Git ignores those files.

## The list

| Analysis | Walkthrough | Data it uses |
|---|---|---|
| [01. Season definitions](../analyses/01_season_definitions.qmd) | Not written yet | |
| [02. Crossing fires](../analyses/02_crossing_fires.qmd) | Not written yet | |
| [03. Where desert fires burn](../analyses/03_where_desert_fires_burn.qmd) | Not written yet | |
| [04. Daily climate indices](../analyses/04_daily_climate_indices.qmd) | `walkthroughs/04_daily_indices.R`: how rain at one station turns into growth days, growth memory and the drying clock, in fire years 2002 and 2005 | NOAA station records. The script downloads them (about 8 MB) |
| [05. Climate before big fire years](../analyses/05_climate_before_big_fire_years.qmd) | Not written yet | |
| [06. Spring curing dates](../analyses/06_spring_curing.qmd) | Not written yet | |
| [07. Fuel, drying dates and fire years](../analyses/07_curing_and_fire.qmd) | Not written yet | |
| [08. Why fuel-rich years stayed quiet](../analyses/08_quiet_years.qmd) | Not written yet | |

Ask Claude for any that aren't written yet.

## Writing one

- Copy `walkthroughs/_template.R` and keep its steps. Name it after the analysis, such as `05_big_fire_years.R`, and fill in its row above.
- Use the project's own functions and settings, so the walkthrough can't drift from the analysis.
- It must run on Windows, with few packages and in seconds after the data are there.
- No data in git. The script downloads a public slice, or its header gives the command that copies a small results file from the ThinkCentre.
- Synoptic station data and results are for internal use only. A walkthrough may read them from a private copy, but must not print their values in the script.
