# Point-cloud preparation and metric computation: working map

This is a map of the current research scripts, not a validated preparation pipeline.
Run scripts from the repository root and inspect them before running: many write
directly into the input data tree and can overwrite existing files. Use a copy of
the data for testing. Example preparation is partial; end-to-end comparison is pending.

For the prepared SB_1 metrics example, see `README.md` and
`Scripts/run_example.R`. That script also contains commented manual preparation
sections, which are not run for the prepared example.

## WIP update: SB_1 (2026-11-30)

`Scripts/B_Metrics_Computation.R` now creates its own single-plot neighborhood
configuration, uses the requested plot filename, reads normalized full-resolution
trees for complementarity, and keeps all individual-tree rows when attaching
inventory distances. It refuses existing metric outputs by default; structural
neighbor result directories must always be fresh because the helper resumes old
focal results. Use a separate working copy: partial outputs have no rollback.
The SB_1 metrics workflow needs its plot cloud, reviewed inventory, annotations,
prepared tree data, normalized and downsampled trees, and
`Ea_proximity_neighbors.RData`. The prepared SB_1 example includes normalized
trees for the two selected samples and all their saved proximity-neighbor
candidates, not every tree in the plot. It is intended to run the metrics stage
for IDs 11 and 16; expanding the sample selection requires additional inputs
and review. Use a fresh working copy.

Run the read-only, limited check with
`Rscript --vanilla Scripts/test_sb1_neighborhood_inputs.R path/to/prepared/SB/SB_1`.
On the local prepared copy it computed radial indices for the two trees in the
existing metrics table, and noted that sample ID 22 was absent from that table.
The stem-and-crown intermediate contains IDs 11, 16 and 22; the old inventory
join filtered on `sample_tree` and dropped 22. The new left join preserved all
three intermediate rows in the check. The local R subprocess printed successful
checks but exited with Windows status -1073741819, consistent with the previously observed R
shutdown issue. This is not a clean end-to-end SB_1 run: 3D competition,
structural neighbors, complementarity and terrain remain unverified. The local
copy's sample list then had three trees, not the five in the historical input
inspection below; do not mix these test configurations.

In a fresh copy on 2026-11-30, the current three-tree metrics workflow stopped
before writing outputs because its proximity list lacks ID 22; the corrected
inventory also lacks ID 22. A separate diagnostic copy restricted to IDs 11
and 16 completed the crown stage but could not load Torch Lantern for stem
metrics; its shell-launched R process then exited with -1073741819. Neither
attempt established a full run or produced a driver CSV. Reconcile the inventory
and proximity list rather than silently dropping ID 22. Subsequently, the user
requested limiting the local and repository SB_1 sample lists to IDs 11 and 16.
A downstream-only diagnostic using the existing two-tree metrics wrote a two-row
driver CSV after structural-neighbor and complementarity steps; it printed a
completion marker but exited with -1073741819. It is not an end-to-end run.

The first fresh two-tree end-to-end attempt with R 4.5.1 saved metrics for
both trees, then stopped before saving drivers because multisession structural
workers could not find `readLAS`. Its outputs and log are retained at
`C:/Users/Kroener/Documents/Example/SB_1-computation-check-20261130`.
The structural worker now explicitly loads `lidR` and `sf`; a synthetic
multisession test saved results for both focal trees, although R again exited
with -1073741819. `Scripts/test_structural_parallel_packages.R` exercises this
package-loading fix; it is not scientific validation.

The fixed end-to-end rerun in the fresh local copy
`C:/Users/Kroener/Documents/Example/SB_1-computation-check-20261130-fixed`
reached `FULL_WORKFLOW_COMPLETED` and saved both final CSVs under `SB/SB_1`.
An independent read verified two rows for IDs 11 and 16 in each file: 125
columns in `SB_1_all_individual_tree_metrics.csv` and 89 in
`All_external_drivers.csv`. The process reported 29 warnings without their
details in the log and exited with Windows status -1073741819 after the
completion marker; clean shutdown and the warning causes remain unresolved.
These checks confirm file production and IDs, not scientific validity.

Before writing metrics for explicit-neighbor plots, B now checks that the saved
proximity list covers the current prepared sample IDs and restricts focal trees
to those samples. Regenerate or review the list if inventory sample flags have
changed; coverage alone does not verify neighbor candidates. Worker errors or
missing focal results stop the structural-neighbor stage rather than silently
combining partial output. Partial files remain and require a fresh working copy.
`Rscript --vanilla Scripts/test_structural_worker_failure.R` checks that control
flow with synthetic workers, not real point-cloud processing.

The manuscript and supplementary comments are quoted draft descriptions, not
verified executable specifications. Reconcile the manuscript's centroid-based
maximum-radius definition with the supplement's crown-base definition; the
stem caller's `iqr_mult = 0.7` differs from the supplement's 1.5. Placeholder
citations and JF's circle-fitting wording suggestion remain unresolved. Relative
height, volume and 3D-radius variation are downstream statistical calculations,
not computed by the individual metric functions. The comments do not assert
scientific equivalence to the manuscript; review other discrepancies as well.

## Sequence and alternatives

1. **A automated** (`A_Preparation_automate_part.R`): reads `Metadata_master.csv`,
   plot/tree point clouds, and where applicable sample and exclusion IDs. It saves
   normalized trees, `stem_bases_and_offsets.csv`, and plot or neighborhood
   inventories in `intermediate_results/`. It currently filters hood files to
   `QR`; this and its dataset/plot selection need review for each new dataset.
2. **A review and completion**: commented examples in `Scripts/run_example.R`
   call the inventory, neighbor, CBH annotation, snapshot review, tree-data and
   downsampling functions. `A_Preparation_automate_part.R` loads their definitions
   from `R/`; sourcing it does not run a plot. The old manual script is a
   compatibility source only. Inventory edits, filtering and GAM settings are
   explicit decisions. Sample-only plots skip inventory and neighbor steps. Save
   annotations, notes and decisions with their data to preserve provenance. Final
   downsampling requires a `CspStandSegmentation::fds` version supporting `spacing`;
   validation with that version and an interactive CBH review is still pending.
3. **B–E standalone scripts**: original individual crown, stem,
   complementarity, and competition/neighborhood development or checking
   scripts, not required sequential steps before F. Static search found no R
   script sourcing these standalone entry points. Retain their underlying `R/`
   functions: F and A source those functions directly. Archiving the standalone
   scripts is reasonable after example-data validation; do not delete them yet.
4. **F combined** (`F_Computation_metrics_drivers_master.R`): computes crown
   and stem metrics, and for eligible dataset types neighborhood/competition,
   slope/aspect and complementarity. It writes per-plot
   `<plot>_all_individual_tree_metrics.csv`, `All_external_drivers.csv`, and
   intermediate results such as `F_complementarity.csv`. The currently active
   loop is `for (i in 3)`, not all configured plots. Preserve this selection
   until deliberately configured for the example. **F individual-only**
   (`F_Computation_master_only_individual_tree_metrics.R`) is an alternative;
   most neighborhood computation is commented out, though it can still add
   distance-to-hull. It contains an `AD_1`-specific selection and its checkpoint
   handling differs from the combined script; it is not yet validated.
5. **G** (`G_Data_Collection_Quality_Control.R`): combines per-plot metric and
   driver tables as `space_exploration_all_data_notcleaned.csv`, then applies
   dataset-specific corrections and exclusions and writes
   `all_data_corrected_20261021.csv`; it also gathers complementarity separately.
   The current script encodes manual decisions, not a general QC recipe. The
    exact provenance and completeness of historical manual changes relative to
    the analysis CSV still need verification against the original files. G can
    overwrite these dated outputs if run against the original data root.

Complementarity is retained for **Q1** and is excluded from **Q2**, not from
the computation pipeline. Q2 also still depends on guarded historical objects;
see `Scripts/Statistical_Analysis/Q2/Q2_clean_README.md`.

## Local paths

For the newer `Scripts/B_Metrics_Computation.R` stem workflow, the intended
compatible revision is shown below. It installed and passed an export check in
an isolated R 4.5.1 library when launched through Positron on this Windows
system. A shell-launched attempt failed during lazy loading, so a portable,
end-to-end fresh installation remains unverified.

```r
remotes::install_github("JulFrey/CspStandSegmentation@40ac127a2860e23d912808694710266f7d7742ab")
```

Optionally set `TREE_SPACE_CSP_STEM_LIBRARY` to the library containing that
package before sourcing B. The first stem run downloads the pinned checkpoint
into the user's DendroMetrics cache and checks its SHA-256; subsequent runs
reuse it. The first run needs internet access and the R package `digest`. An
optional `CNN_CHECKPOINT` path overrides the download (the user supplies and
is responsible for validating that file). B's stem code no longer requires a
CSP source checkout. Restart R when switching incompatible package versions.
Other dependencies, including torch's native libraries, must also be installed.

`Scripts/setup_example.R` is an experimental separate-library installer; it is
not called by `run_example.R` because the clean installation test has not
passed in one uninterrupted run. In the clean test, Torch downloaded its native
runtime but failed its automatic load check when launched from the shell. After
restarting and launching through Positron, setup completed and a simple Torch
tensor worked with the normal verification enabled. The shell-launched R process
still exited abnormally. Do not disable verification as a general fix.

Using the resulting isolated R 4.5.1 library, the two-plot example launched
through Positron completed with process exit status 0: SB_1 produced two metric
rows and two driver rows, and sample-only SB_2 produced five metric rows. No
step-error log was found. The run reported 37 warnings whose details were not
captured, so inspect warnings on subsequent runs. The setup was assembled in
multiple sessions, not validated as a single uninterrupted clean install.

The following notes describe the older scripts and have not been revalidated
for the newer B workflow:

Set these in R before starting A, F or G; do not put private paths into shared
files. `TREE_SPACE_DATA_DIR` must already exist. The CSP source checkout is
needed for F because it sources two files and the adapted stem implementation.
Optional library variables select the existing main or stem CSP installations;
otherwise R uses its normal library paths. Both versions must be checked for
compatibility; they are not assumed interchangeable.

```r
Sys.setenv(
  TREE_SPACE_DATA_DIR = "path/to/a/copy/of/SpaceExplorationData",
  TREE_SPACE_CSP_SOURCE_DIR = "path/to/CspStandSegmentation",
  TREE_SPACE_CSP_MAIN_LIBRARY = "path/to/main/R/library",
  TREE_SPACE_CSP_STEM_LIBRARY = "path/to/stem/R/library"
)
# Optional: use a separately downloaded copy rather than the source checkout.
Sys.setenv(TREE_SPACE_CNN_CHECKPOINT = "path/to/CNN_MobileNetV3Large_v1.pt")
```

Set only library variables that are needed and exist. F still requires a CSP
source checkout even when a separate checkpoint is specified. The standalone
B–E and auxiliary X/Y scripts retain their historical local paths; they are not
yet portable. G changes the R working directory to the configured data root;
return to the repository root before sourcing other scripts.

## CSP and checkpoint provenance

The local clean CSP checkout examined was branch `StemInventory`, commit
`a8bf887f85ec10d2c40d38d830710f0fa44e3ab7`, package version 0.1.3, GPL-3.
The public upstream branch has since moved, so branch name alone is not a
reproducible version. The checkpoint is publicly available at:

https://raw.githubusercontent.com/JulFrey/CspStandSegmentation/a8bf887f85ec10d2c40d38d830710f0fa44e3ab7/R/CNN_MobileNetV3Large_v1.pt

The local file is 22,118,147 bytes and has SHA-256
`c613bc2d4eb289d54de0a50931212fb230ebf516ce6fced57c423f8d465eaf14`.
Check a download against that hash before use. This identifies the observed
checkpoint; scientific output equivalence is still untested. The
repository's `R/C1_stem_quality_fit.R` contains the local
`process_trunk_slices_KK` adaptation and CPU prediction; do not replace it
with upstream code without an output comparison. Other CSP source files are
still sourced from the specified checkout by the older workflows where applicable.
A pinned checkpoint alone is not a guarantee
of scientific equivalence or license clearance for redistributing data/models.

R 4.6.2 was installed separately for testing, not as a proven project
environment. Package compatibility, torch runtime, checkpoint loading and a
full example-data run remain to be checked. Earlier R fitting processes crashed
on shutdown even after saving outputs; R 4.6.2 also crashed after loading the
existing isolated `cli` package. A base-R path test exited cleanly. Do not rely
on unattended exit status. The inspected older installations report CSP 0.2.0
for the main library and 0.1.3 for the stem library, both built under R 4.4.3;
their compatibility under R 4.6.2 is not established. Their installed package
metadata records `RemoteSha` values `f6ea98951fa22cbbf80755c69b8a653c365faa2c`
(main) and `40ac127a2860e23d912808694710266f7d7742ab` (stem), both different
from the pinned source checkout. These values identify the recorded source
revisions, not proven equivalence to the files currently installed.

In a standalone R 4.4.3 check, both installed CSP packages loaded and exited
cleanly. The stem package exported the expected checkpoint loader. Sourcing the
pinned CNN and inventory files printed a success message, but the process
crashed on exit. Torch 0.16.3 reported that its native Lantern library could
not load; a CPU tensor and checkpoint loading both failed, and the processes
crashed on exit. The checkpoint hash matched the value above. These checks do
not establish that model inference or the combined source/package setup works.
Do not select the temporary R 4.6.2 installation as a permanent Positron
interpreter until its package and shutdown issues have been resolved.

### R 4.6.1 diagnostic update (2026-11-24)

Positron was configured for R 4.6.1. In a separate test library, a clean
Positron-launched R child loaded torch, created a CPU tensor, sourced the pinned
CNN definition, loaded the checkpoint and produced a synthetic prediction; it
exited with status 0 with `TORCH_VERIFY_LOAD` unset. This is not a scientific
validation. R children launched from the assistant's shell instead crashed on
shutdown, and torch verification failed there. The cause remains unresolved;
do not treat disabling verification as a production fix.

Building the unmodified pinned CSP checkout using Rtools 4.5 compiled its C++
code, but lazy loading failed because its `NAMESPACE` imports `stats::predict`
and `stats::sd` twice. A diagnostic copy with only those duplicate imports
removed installed into the separate R 4.6.1 test library; this is not an
unmodified pinned installation. A Positron-launched child used its exported
checkpoint loader and reproduced the sourced CNN's synthetic CPU prediction
with `TORCH_VERIFY_LOAD` unset and exit status 0. Scientific equivalence remains
untested. The original checkout and existing R libraries were not modified.

### Example input inspection (2026-11-24)

SB_1's LAS 1.4 plot has 42,807,496 points with `TreeID` and `PredSemantic`
extra dimensions. All sample IDs (9, 11, 16, 22, 34) occur in the cloud.
ID 0, listed in `TreeID_exclude.csv`, occurs on 17,661,274 points and was
confirmed to represent ground. Automated preparation passes ID 0 to the splitter
as an exclusion when it appears in that file; the original plot cloud remains
unchanged, and other exclusions retain their previous downstream handling. The
splitter's default remains unchanged. A synthetic LAS test confirmed exclusion of
0 and retention of IDs 9 and 11, and confirmed the default still includes 0.
Automated preparation also omits a conventionally named ground file left by an
earlier split from normalization without deleting it. A targeted test exercised
the actual filtering statements, including default behavior and retaining ID 01.
Use a clean output folder to avoid confusing other stale outputs with a new run.
The five SB_2 LAS files each contain only their matching ID 1–5. A disposable
copy of all ten example files was verified against the originals by SHA-256;
SB_2 automated preparation completed in a Positron-launched R 4.6.1 child with
seed 20261124. All five normalized files and offset rows were produced. Their
coordinates, reconstructed using offsets, are present in the corresponding input
clouds at millimetre precision; point-count reductions match logged noise counts
(6, 0, 1, 4, 13). These are consistency checks, not validation of fitted DBH or
scientific equivalence. The test library includes a namespace-adjusted CSP and
diagnostic TreeCompR, and several R binaries warn they were built under R 4.6.2.

The historical SB_1 plot cloud is larger and has different bounds than the
example. The five example sample IDs' split coordinates agree with their example
plot points at millimetre precision; their historical individual files have the
same point counts and non-coordinate attributes and decoded coordinates agree to
floating-point precision, though their LAS header offsets differ. This comparison
does not establish equivalence of the whole plot, inventories or metrics.
An isolated SB_1 split-and-normalize-only run on the copy produced 144 split and
144 normalized files and 144 distinct offset rows, with no ground file or row.
For the five sample trees, normalized points reconstruct to their corresponding
split inputs at millimetre precision and heights agree with the historical
offset table. The new versus historical DBH values were 0.58 vs 0.57 (ID 9),
0.50 vs 0.50 (11), 0.55 vs 0.55 (16), 0.34 vs 0.33 (22), and 0.37 vs 0.39
(34); the cause of differences is not established. The run used seed 20261124.
Its launcher failed to capture a trustworthy child exit status or completion
marker, and reported at least 50 warnings; output presence is not proof of a
clean process exit. All ten copied example inputs still matched their original
SHA-256 hashes after testing. Inventory and downstream steps were not run.
SB_1 lacks `Znorm`; `forest_inventory_KK()` excludes ID 0 before estimating
ground when that attribute is absent. Review this order scientifically before
using the inventory, rather than assuming the original ground is used. The
routine also starts a cluster based on detected cores although its loop uses
`%do%`; resource behavior needs attention before a full run.

G's explicit numeric assignments include a repeated DBH correction for
`HS_46_FS_19`, for which the later 0.12 assignment wins. Of 51 distinct final
tree/column assignments, 43 appear in the corrected analysis CSV and all 43
match; the remaining eight target trees absent from that CSV. This limited
comparison does not establish that G generated the CSV or reproduce its other
joins, exclusions, manual decisions and ordering. Do not rerun G on originals.

Run the dependency-free path checks with
`Rscript --vanilla Scripts/Preparation_Metrics_Drivers_Computation/test_metric_paths.R`.
They check path resolution and error handling, not model loading or calculations.
