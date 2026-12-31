---
title: "Workflow: where things run"
---

Code always travels through GitHub. Data never does. Each machine has one main job.

| Where | Job |
|---|---|
| **GitHub** | The one true copy of code, settings and notes |
| **ThinkCentre** (nimbus) | Downloads, light processing, the main copy of the data, and publishing the lab book |
| **Network share** | Second copy of the data. Analyses only read it |
| **ThinkStation** | Heavy processing. Results go to its own disk first |
| **Laptop with RStudio** | Reviewing and merging changes, editing, and exploring small slices |

Two rules keep the copies straight:

- New downloads happen only on the ThinkCentre, then get copied to the share.
- Only the ThinkCentre publishes the site.

## A typical analysis

1. The script and its lab book page are written on a branch, then reviewed and merged on GitHub.
2. On the **ThinkStation**, pull the code, run the script's short test, then start the full run in `tmux`:

   ```sh
   cd ~/RProjects/sonoran-fire-climate && git pull
   tmux new -s job                                # Ctrl-B then D leaves it running; tmux attach -t job returns
   Rscript R/run_<name>.R 2>&1 | tee <name>.log
   ```
3. Send the results to the ThinkCentre, by dataset key (the name in `config.yml`):

   ```sh
   tools/send_results.sh <key>
   ```
4. On the **ThinkCentre**, build and publish the page. It reads the results and never repeats the heavy work:

   ```sh
   cd ~/sonoran-fire-climate && git pull && tools/publish_site.sh
   ```
5. Optional, at any time: explore the analysis in RStudio with its [walkthrough](walkthroughs.md). Nothing waits for this.

### What a heavy script needs

- A key under `datasets:` in `config.yml` with `in: processed`, and `data_path("<key>")` for every path. The same script then reads the share and writes to the local disk without changes.
- A short test mode, and a number of workers that `config_local.yml` can raise. The default suits the ThinkCentre.
- Compact results, such as yearly maps and tables, that are all the page needs.
- Temporary files on the local disk, not the share.

## Setting up the ThinkStation

It needs R 4.2 or later, git and rsync, and the share must be mounted.

```sh
mkdir -p ~/RProjects && cd ~/RProjects
git clone https://github.com/mcrimmins/sonoran-fire-climate.git
cd sonoran-fire-climate
Rscript tools/setup_analysis_machine.R <share>/sonoran-fire-climate
```

The script installs the missing R packages, writes `config_local.yml`, and then opens one file from every dataset. It ends with `RESULT: ready` when all is well. `Rscript tools/setup_analysis_machine.R check` repeats only the check.

If `which R` shows a conda folder, run `conda deactivate` first, so that the system's R is used.

`tools/send_results.sh` reaches the ThinkCentre by the name `nimbus`. Give that name its address and user once, in `~/.ssh/config` on the ThinkStation:

```
Host nimbus
    HostName <address of the ThinkCentre>
    User <user on the ThinkCentre>
```

### How it finds the data

`config_local.yml` points each dataset at its folder on the share. A processed dataset that isn't on the share yet is read from and written to the local `processed/` folder, so new results stay off the share.

- **To rebuild a processed dataset that is already on the share,** delete its line in `config_local.yml` first. Otherwise the script would write to the share.
- **Processed folders without a dataset key** (such as `seasons` and `fire_climate`) are not pointed at the share. Give one a key if a heavy script needs it.

## Keeping the share up to date

After new downloads or published results, first refresh the ThinkCentre's backup on its external drive, then copy that drive's project folder to the share. On the ThinkStation, run the setup script again if a dataset is new.

To see whether the share is complete, run the copy command again with `-n --stats` added. That copies nothing, and "Number of regular files transferred: 0" means there is nothing left to copy.
