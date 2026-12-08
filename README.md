# DendroMetrics

**WORK IN PROGRESS:** Repository to calculate individual-tree
morphological metrics (such as crown asymmetry and stem lean) and environmental
drivers (such as competition and terrain) from LAS/LAZ point clouds.
Manuscript-derived comments are draft descriptions to be reviewed against the
code, not evidence of scientific equivalence.

The [metrics and neighborhood methods](METHODS.md)
gives descriptions for metric computation and neighbour identification alongside implementation notes.

## Current SB_1 check

The prepared SB_1 metrics and drivers workflow produced both output tables for
sample trees 11 and 16. In a shell-launched Windows R run, the process exited
with status `-1073741819` after completion; the cause remains unresolved.

## Running the example

`Scripts/run_example.R` is a section-by-section workflow, including commented
manual preparation steps. It copies `Example/Data` to `Example/Data_copy`,
then computes metrics for the plots in its list. From the repository root in R,
run the sections in order, or source the file:

```r
source("Scripts/run_example.R")
```

Alternatively, use `Rscript --vanilla Scripts/run_example.R` from a terminal in
the repository root. Results and intermediates are written to the corresponding
plot folders under `Example/Data_copy`. For another run, change `DATA_DIR` in
the script to a new path outside `Example/Data`. Allow disk space for the input
copy and results. SB_1 computes tree metrics and plot-level drivers for trees 11
and 16; SB_2 computes tree metrics for five sample trees, without plot-level
drivers.

This example requires the R dependencies, Torch's native runtime, and a
stem-compatible `CspStandSegmentation`. An experimental setup installs missing
packages in a separate library. From the repository root in a fresh R session:

```r
source("Scripts/setup_example.R")
setup_example()
```

If Torch's runtime was just installed, restart R and run these two lines again
before running the example. Run them again in later fresh sessions to select the
separate library. On Windows, the isolated setup and both plots worked when
launched through Positron, although setup required a restart; shell-launched R
exited abnormally on the test machine. A one-pass clean installation and other
systems remain unverified. See `Scripts/WORKFLOW.md` for details.

The first stem run downloads a verified model checkpoint. Internet access and a
C++ build toolchain (Rtools on Windows) are required for installation. Restart
R before switching between incompatible CSP versions.

If a run stops, partial files remain in the working folder;
choose a new working path to retry. The preparation steps in `run_example.R` are
commented out: for new data, select and adapt them deliberately, in order.
