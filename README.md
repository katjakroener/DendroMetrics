# DendroMetrics

Repository to calculate individual-tree
morphological metrics (such as crown asymmetry and stem lean) and environmental
drivers (such as competition and terrain) from LAS/LAZ point clouds.
The methods descriptions reflect the current implementation; they do not by
themselves establish scientific validation.

The [metrics and neighborhood methods](METHODS.md)
describe metric computation and neighbour identification.
The [workflow guide](WORKFLOW.md) outlines the preparation and
computation sequence.
The [output data dictionary](DATA_DICTIONARY.md) describes the columns in the
main metrics and driver output tables.


## Running the example

`Scripts/run_example.R` is a section-by-section workflow, including commented
manual preparation steps. It copies `Example/Data` to a new, automatically named
`Example/Data_copy_*` working directory, reports that path, and computes metrics
for the plots in its list. Existing working directories are left untouched. From the repository root in R,
run the sections in order, or source the file:

```r
source("Scripts/run_example.R")
```

On the test machine, the complete example took approximately 11 minutes. Runtime depends on hardware, point-cloud size and whether neighbourhood analyses are included (structural neighbour identification uses most of that time).

This example requires the R dependencies, Torch's native runtime, and an
installation of the Stem Inventory Branch of `CspStandSegmentation`. 
An experimental setup installs missing packages in a separate library. 
From the repository root in a fresh R session:

```r
source("Scripts/setup_example.R")
setup_example()
```

If Torch's runtime was just installed, restart R and run these two lines again
before running the example. Run them again in later fresh sessions to select the
separate library. On Windows, the isolated setup and both plots worked when
launched through Positron, although setup required a restart; shell-launched R
exited abnormally on the test machine. A one-pass clean installation and other
systems remain unverified. See `WORKFLOW.md` for details.

The first stem run downloads a verified model checkpoint. Internet access and a
C++ build toolchain (Rtools on Windows) are required for installation. Restart
R before switching between incompatible CSP versions.

If a run stops, partial files remain in the working folder; rerun the path setup
section to generate a fresh path before retrying. The preparation steps in `run_example.R` are
commented out: for new data, select and adapt them deliberately, in order.

## Example data contributors

The Schönberg example data were contributed by Christopher Morhart
([ORCID](https://orcid.org/0000-0003-1874-5011)), Julian Frey
([ORCID](https://orcid.org/0000-0001-7895-702X)), Rafael Bohn Reckziegel
([ORCID](https://orcid.org/0000-0001-8781-1970)),
and Katja Kröner ([ORCID](https://orcid.org/0009-0001-9896-8057)).
