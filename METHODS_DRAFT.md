# Metrics and neighborhood methods - working draft

This document collects manuscript-derived descriptions already copied into the repository for co-author review. The draft passages below are reproduced without rewriting (comment markers removed); alternative or overlapping passages are retained where useful. Added formulas, code excerpts and review notes are separate from the draft text. Citations, typos and placeholders remain as found. These descriptions are **not yet validated against the code or established as equivalent to manuscript results**. Parameters can differ between function defaults and the active workflow. See [Scripts/WORKFLOW.md](Scripts/WORKFLOW.md) for the running workflow and its limitations.

## Contents

- [Preparation and annotations](#preparation-and-annotations)
- [Crown metrics](#crown-metrics)
- [Stem metrics and crown displacement](#stem-metrics-and-crown-displacement)
- [Neighborhood identification and drivers](#neighborhood-identification-and-drivers)
- [Crown complementarity](#crown-complementarity)

## Preparation and annotations

### Crown base and stem height annotations

**Draft text** - source: [`R/A2_CBH_annotation_tool.R`](R/A2_CBH_annotation_tool.R).

Crown base height, secondary crown base height, stem height, and the height of the lowest dead branch (for conifers) were manually annotated for all sample trees and their proximity neighbours. The primary crown base height was defined as the lowest point of the primary live crown and used to extract crown points as points above this height for the computation of all further crown-related space exploration metrics. Similarly, the secondary crown base height was defined as the lowest point of the secondary live crown. For trees with a secondary crown of relevant size, the secondary crown base height was used to extract crown points. Stem height was defined for broadleaved trees as the height of the first stem bifurcation, or, alternatively, as the height at which the diameter of the primary branches reached approximately one third of the stem diameter or the stem diameter fell below approximately 7 cm. For conifers, the latter criterion was generally applicable, but stem height was not used in subsequent analyses because within-crown point cloud quality was insufficient in most cases.

### Annotation wording in the example workflow

**Alternative draft text** - source: [`Scripts/run_example.R`](Scripts/run_example.R).

The primary crown base height was defined as the lowest point of the primary live crown and used to extract crown points as points above this height for the computation of all further crown-related space exploration metrics. Similarly, the secondary crown base height was defined as the lowest point of the secondary live crown. For trees with a secondary crown of relevant size, the secondary crown base height was used to extract crown points. Stem height was defined for broadleaved trees as the height of the first stem bifurcation, or, alternatively, as the height at which the diameter of the primary branches reached approximately one third of the stem diameter or the stem diameter fell below approximately 7 cm. For conifers, the latter criterion was generally applicable, but stem height was not used in subsequent analyses because within-crown point cloud quality was insufficient in most cases. The height of the lowest dead branch was additionally recorded to delineate the dead-branch zone in conifers.

**Implementation / review note.** This passage is an alternative draft of the annotation description above; it adds the dead-branch-zone sentence.

## Crown metrics

### Crown ratios

**Draft text** - source: [`R/B0_crown_ratios.R`](R/B0_crown_ratios.R).

Crown ratio metrics were calculated from crown base height, tree height, maximum crown radius and the height of the latter.
Crown ratios were calculated based on the manually annotated crown base heights, together with previously computed tree heights and maximum crown radii.
The maximum horizontal crown radius was defined as the horizontal distance from the crown centre at the crown base (CBH ±0.2 m).
The crown depth ratio was computed as the ratio of crown length to tree height, and the crown slenderness ratio as the ratio of the maximum horizontal crown radius to the crown length.
The top heaviness was defined as the ratio of the height of this maximum crown radius to tree height, following Pretzsch et al. (XX).
The sun crown ratio is the proportion of crown length above the height of the maximum horizontal crown radius to the total crown length.
Manuscript also states: The maximum crown radius was defined as the horizontal distance between the crown centroid and the farthest point in the crown.

**Implementation / review note.** The crown master uses `center_method = "centroid"` for the **CBH band**, not the 3D whole-crown centroid, and `cbh_band = 0.2`. In `crown_ratios()`, the following relationships use `z_top`, `crown_base_z` and `h_cr_max` from the point cloud; `tree_height` comes from the input table. The two draft radius definitions above need reconciliation.

```r
crown_length <- z_top - crown_base_z
crown_depth_ratio <- crown_length / tree_height
crown_slenderness_ratio <- max_radius / crown_length
top_heaviness <- h_cr_max / z_top
sun_crown_ratio <- (z_top - h_cr_max) / crown_length
```

The code reports rounded values; see [`R/B0_crown_ratios.R`](R/B0_crown_ratios.R) and the active settings in [`R/BX_crown_metrics_master.R`](R/BX_crown_metrics_master.R).

### Crown centroid

**Draft text** - source: [`R/B1_crown_centroid.R`](R/B1_crown_centroid.R).

The crown centroid was calculated as the mean of the 3D coordinates of the downsampled crown points.

### Crown volume asymmetry

**Draft text** - source: [`R/B2_crown_volume.R`](R/B2_crown_volume.R).

Crown volume asymmetry was quantified by partitioning the crown points into eight cardinal sectors, with the stem base and the stem position at crown centroid height as the origin, and into ten equal-thickness layers along tree height and crown length.
For each partitioning scheme, partition volumes were derived from sector or layer alphashapes (alpha = 1) and summarized by their coefficient of variation (CV).

**Implementation / review note.** The same draft is also present in [`R/B2b_crown_volume.R`](R/B2b_crown_volume.R); the latter additionally computes sector volumes about the crown centroid and the stem position at crown-centroid height. The master calls `compute_volume_asymmetry(..., alpha_vol = 1, n_height_layers = 10)`. See both source files for the available partitioning schemes and their summaries.

### Crown alpha shapes, volume and complexity

**Draft text** - source: [`R/B3_crown_compactness_roughness.R`](R/B3_crown_compactness_roughness.R).

3D crown alpha shapes (alpha = 1) were fit using the alphashape3d R-package (Lafarge and Pateiro-Lopez, 2023) to extract the crown volume and crown surface area required for the computation of the crown volume, complexity, and complementarity metrics.
Crown volume, derived from the crown alphashape, was strongly correlated with DBH (Spearman’s ρ = 0.75), reflecting allometric scaling. To isolate species-specific variation of crown volume from tree size, we derived a relative crown volume metric using back transformed residuals from a species-pooled log-log model with DBH.
The crown complexity index was computed as the ratio of the crown alpha shape surface area to the surface area of a sphere with the same volume as the crown alpha shape.

**Implementation / review note.** The relative crown-volume metric is a downstream statistical calculation, not computed in this individual-tree function. The draft complexity definition is surface area divided by the area of an equal-volume sphere, i.e. $A/[4\pi(3V/(4\pi))^{2/3}]$. Do not equate it with the function's `crown_compactness`, which is currently calculated as `crown_volume / crown_surface_area`; the draft complexity calculation was not found in the inspected R files.

### Variation in 3D crown radii

**Draft text** - source: [`R/B3_crown_compactness_roughness.R`](R/B3_crown_compactness_roughness.R).

The variation 3D crown radii was computed as the CV of the area-weighted distances from the crown centroid to the crown alphashape surface triangle centroids.
The CV of the 3D radius was strongly correlated with crown slenderness (Spearman’s ρ = 0.78), as very slender or stout crowns inherently exhibit greater radius variance. To isolate radius variation from slenderness, we derived a relative 3D radius variation metric using back transformed residuals from a log-log model with the crown slenderness ratio.

**Implementation / review note.** The relative 3D-radius variation is a downstream statistical calculation, not computed by `global_radii_metrics()`. That function also returns unweighted statistics; check the intended output column before analysis.

### Local surface roughness

**Draft text** - source: [`R/B3_crown_compactness_roughness.R`](R/B3_crown_compactness_roughness.R).

The local surface roughness was computed as the root mean square (RMS) angular deviation between each surface triangle normal and neighbouring triangle normals within a radius of 3 m, reflecting primary branch-scale crown plasticity.
To examine the scale dependence of local surface roughness, we calculated the metric using neighbourhood radii of 0.5, 1, 2, 3 and 5 m (Figure 1). We selected a radius of 3 m for the primary analysis to characterize branch-scale crown structure while retaining a local measure.

**Implementation / review note.** The crown master calls `local_surface_roughness(..., radius = c(0.5, 1, 2, 3, 5))`; the draft identifies 3 m as the primary analysis radius.

### Crown sinuosity

**Draft text** - source: [`R/B5_sinuosity.R`](R/B5_sinuosity.R).

Crown sinuosity was computed following Martin-Ducup et al. (2016). First, a symmetry axis is defined as the line connecting the crown base centre and the crown centroid. From the symmetry axis, the zenith angle was extracted to describe the crown lean magnitude. The crown was then divided into 10-cm slices along the axis. Crown sinuosity was computed as the cumulative distance of the convex hull centres of all slices to the symmetry axis, normalized by crown length. Since crown sinuosity scaled linearly with the crown lateral extent (Spearman’s ρ = 0.81)  we scaled it by the maximum crown radius to remove this size effect.

**Implementation / review note.** The draft specifies 10-cm slices, whereas the current crown master explicitly passes `sinuosity_slice_width = 0.5` m. Reconcile this before interpreting equivalence.

### Additional crown outputs

The current crown workflow also calls [`compute_crown_pca()`](R/B4_shape_orientation.R) for PCA-based shape and orientation measures. The manuscript-derived passages collected here do not include a separate draft description for these outputs; their definitions should be reviewed before final documentation.

## Stem metrics and crown displacement

### Stem section and circle fitting: manuscript wording

**Alternative draft text** - source: [`R/C1_stem_quality_fit.R`](R/C1_stem_quality_fit.R).

To compute the stem-related metrics, first the stem needed to be defined. The section of the stem was defined from the stem base to the manually annotated stem height for broadleaved trees and the manually annotated crown base height for conifers. We used a custom function to fit stem circles to height slices of tree point clouds to fit stem circles to 0.3 m thick slices along the stem section  (StemInventory-branch in the CspStandSegmetnation R-package, Larysch et al. (2025). The circle fits were filtered to remove implausible estimates near the stem base using two criteria. First, radii in the lowest 10% of stem slices were compared with a reference section between 10% and 30% of stem height and removed if they were smaller than the lower outlier threshold defined by the reference distribution (Q1 − 1.5 × IQR) and below 75% of the maximum radius in the basal 10% of slices. Second, abrupt lateral shifts between consecutive circle centres were detected from centre-to-centre distances and removed if they exceeded a threshold of median distance plus three times the median absolute deviation. This lateral-shift filter was applied only to the lowest three circles. Circles flagged by either criterion were excluded from further analyses.

**Implementation / review note.** This longer passage overlaps the individual drafts below and is retained as an alternative. The caller passes `iqr_mult = 0.7`, while this passage specifies 1.5; the filter's own default is 1.5. See [`R/C2_stem_metrics.R`](R/C2_stem_metrics.R).

### Stem circle fitting

**Draft text** - source: [`R/C1_stem_quality_fit.R`](R/C1_stem_quality_fit.R).

Stem-related metrics were derived from circles fitted to stem cross-sections in 0.3 m height slices using the StemInventory-branch of the CspStandSegmentation  (Larysch et al., 2025).
The stem section extended from the stem base to the manually annotated stem height in broadleaved trees and to the manually annotated crown base height in conifers.
We used a CNN trained to fit stem circles to height slices of tree point clouds to fit stem circles to 0.3 m thick slices along the stem section  (StemInventory-branch in the CspStandSegmetnation R-package, Larysch et al., 2022).
JF: maybe we describe this: "with a custom AI based circle fitting model"

**Implementation / review note.** The JF comment above is part of the copied draft discussion, not a verified final description. Citation years and wording differ between the draft passages and need review.

### Filtering stem circle fits

**Draft text** - source: [`R/C2_stem_metrics.R`](R/C2_stem_metrics.R).

The circle fits were filtered to remove implausible estimates near the stem base using two criteria. First, radii in the lowest 10% of stem slices were compared with a reference section between 10% and 30% of stem height and removed if they were smaller than the lower outlier threshold defined by the reference distribution (Q1 − 1.5 × IQR) and below 75% of the maximum radius in the basal 10% of slices. Second, abrupt lateral shifts between consecutive circle centres were detected from centre-to-centre distances and removed if they exceeded a threshold of median distance plus three times the median absolute deviation. This lateral-shift filter was applied only to the lowest three circles. Circles flagged by either criterion were excluded from further analyses.

**Implementation / review note.** The current caller passes `iqr_mult = 0.7`, not the draft's 1.5; the filter function itself defaults to 1.5.

### Stem lean

**Draft text** - source: [`R/C2_stem_metrics.R`](R/C2_stem_metrics.R).

To derive stem lean metrics, the cleaned circle fits were used to define a stem axis.
Specifically, the X and Y coordinates of the lowest and highest three circle centres
were averaged to obtain robust stem base and top positions, respectively, while the
corresponding Z coordinates were taken as the lowest (zero) and highest circle heights.
The vector connecting the base and top defined the stem axis. Stem lean magnitude was
quantified as the zenith angle of this vector relative to the vertical, and stem lean
direction as its azimuth (0–360°, clockwise from north).

**Implementation / review note.** For direction vector $(dx,dy,dz)$, the code uses `acos(dz / sqrt(dx^2 + dy^2 + dz^2))` for zenith and `(atan2(dx, dy) * 180 / pi) %% 360` for azimuth; zenith is also converted to degrees. The axis function uses `z0_original` for the base height (default 0).

### Stem bend

**Draft text** - source: [`R/C2_stem_metrics.R`](R/C2_stem_metrics.R).

Stem bend was derived by comparing the fitted circle centres with the straight stem axis connecting the base and top circle centres. For each circle centre, the orthogonal distance to the stem axis and the azimuth of the horizontal offset were calculated. Stem bend magnitude was defined as the median orthogonal distance.

### Stem position at crown-centroid height

**Draft text** - source: [`R/C2_stem_metrics.R`](R/C2_stem_metrics.R).

The stem position at crown-centroid height was determined by fitting a straight stem axis to the upper 10% of stem circles, with a minimum of three circles, and extracting the XY-coordinates at the crown-centroid height.

### Crown centroid displacement

**Draft text** - source: [`R/C3_crown_displacement.R`](R/C3_crown_displacement.R).

Crown centroid displacement was defined as the horizontal distance between the stem base and the 3D crown centroid. The direction of this displacement was also recorded as the azimuth vector of the dispalacement. The total displacement was further decomposed into a stem lean component, from the stem base to the stem position at crown centroid height, and a lateral branch growth and crown lean component, from the stem position at crown centroid height to the crown centroid. The components projected shares of the total displacement were expressed as percentages.
Crown-centroid displacement was defined as the horizontal distance between the stem base and the crown centroid and the azimuth vector of this displacement was also recorded as the displacement direction, expressed in degrees clockwise from north. The total horizontal displacement was then decomposed into a stem lean component, from the stem base to the stem position at crown-centroid height, and a lateral branch growth and crown lean component, from the stem position at crown-centroid height to the crown centroid.

**Implementation / review note.** Both overlapping descriptions are retained as copied. The displacement implementation is in [`R/C3_crown_displacement.R`](R/C3_crown_displacement.R).

## Neighborhood identification and drivers

### Proximity and structural neighbors

**Draft text** - source: [`R/X_find_neighbors.R`](R/X_find_neighbors.R).

Structural neighbours were identified for all sample trees in datasets with manually segmented neighbouring trees. First, proximity neighbours were obtained by a radial search on a 20-cm voxelized representation of the plot point cloud and trees with at least one point within 5-15 m of the focal tree stem base, depending on stand density, were retained as candidate neighbours. Candidate pairs were then checked for vertical crown overlap using the manually annotated crown base heights and the tree tops. Pairs were retained only if the vertical overlap exceeded 5 m. The overlapping crown region was subdivided into 0.5-m vertical slices, and slices containing fewer than five points per tree were ignored. For each slice, the horizontal centroids of the two slice point clouds defined a local axis. The outer crown contour of each tree was approximated by a 2D convex hull of the slice points, boundary points were sampled along the hull and their positions were projected onto the local axis. A slice pair was considered to have unobstructed contact when the minimum separation between the projected crown boundaries was smaller than 3 m and no points from other trees occurred within a 2-m corridor around the axis. Trees were classified as structural neighbours if at least ten slice pairs met these criteria.

**Implementation / review note.** The active wrapper in [`R/Ez_Neighborhood_helper.R`](R/Ez_Neighborhood_helper.R) uses 0.5-m slices, a 3-m threshold and 10 unobstructed slices; lower-level function defaults differ. Its proximity helper defaults to a 15-m radius and 0.2-m voxels, but actual prepared inputs and configured radii must be checked. The implementation treats `corridor_width = 2` as a total width (`perp_dist <= corridor_width / 2`) and flags obstruction when **more than five** other-tree points fall in the corridor, rather than whenever any are present. These details require reconciliation with the draft.

```r
# Excerpt from run_structural_neighbor_identification():
slice_thickness = 0.5
distance_threshold = 3
min_unobstructed_slices = 10
```

These are arguments within a call, not a standalone command.

### Competition and terrain drivers: current code map

No separate manuscript-derived draft passage for these drivers was identified in the inspected repository comments. The following is an added implementation guide, not copied manuscript text:

- **Radial inventory competition:** [`compute_hegyi_rad_index()`](R/E2_competition_indices.R) calculates Hegyi and basal-area indices for a selected search radius; `compute_hegyi_rad_multi()` calls it for 1, 1.5 and 2 times the crown radius and for 10 m. For focal tree $i$ and neighbors $j$ within the selected radius, the Hegyi scalar is $\sum_j (DBH_j/DBH_i)/d_{ij}$. A minimum radius of 2.5 m is used by the index function, and an edge check can return missing values. No neighbors also yields missing values, not zero. See [`R/E2_competition_indices.R`](R/E2_competition_indices.R).
- **3D competition:** [`compute_3D_competition()`](R/Ez_Neighborhood_helper.R) calls `TreeCompR::compete_pc(forest_df, tree_df, comp_method = "both")`; consult that package and the workflow before describing the resulting measures scientifically.
- **Structural-neighbor competition:** [`compute_structural_competition_indices()`](R/Ez_Neighborhood_helper.R) uses structural neighbor and complementarity data. The contact-zone scalar sums `contact_area / median_distance_ashape` over neighbors; the structural Hegyi scalar sums `(neighbor_DBH / focal_DBH) / distance_stem`. Non-finite pairwise contributions are set to zero in the respective functions. Directional vectors point from the neighbor toward the focal stem in the inspected calculations; see [`R/E2_competition_indices.R`](R/E2_competition_indices.R).
- **Terrain:** the combined workflow calls [`compute_slope_aspect_dtm()`](R/Ez_Neighborhood_helper.R) with `dtm_resolution = 10`; inspect the helper and input preparation for interpretation. Structural neighbors and complementarity are run for `neighbors_explicit` datasets, whereas radial/3D competition and terrain also apply to `neighbors_implicit` datasets. See [`Scripts/B_Metrics_Computation.R`](Scripts/B_Metrics_Computation.R).

## Crown complementarity

### Pairwise crown surfaces

**Draft text** - source: [`R/D1_complementarity.R`](R/D1_complementarity.R).

Crown complementarity was quantified for structural neighbour pairs following van der Zee et al. (2021).
For each tree pair, crown points above crown base height were voxelized at 5 cm resolution, and a pair-specific bounding box around the potential contact zone was defined from reciprocal nearest-neighbour points between the two voxelized crowns (search distance: 3 m). Tree-specific alphashapes were then computed for the crown points within this bounding box (alpha = 1). Surface triangle centroids and unit normals were extracted from the resulting crown surfaces.

**Implementation / review note.** The combined workflow calls `compute_crown_complementarity(..., dist_filter = 3, voxres = 0.05, alpha = 1)` for explicit neighbors. See [`Scripts/B_Metrics_Computation.R`](Scripts/B_Metrics_Computation.R).

### Facing triangles and complementarity

**Draft text** - source: [`R/D1_complementarity.R`](R/D1_complementarity.R).

Crown complementarity was quantified for automatically identified structural neighbouring tree pairs with sufficient crown contact following van der Zee et al. (2021). This analysis was only conducted where the neighbours of sample trees were manually segmented and tree neighbouring pairs with structural crown contact. Facing triangles of the crown alphashapes (alpha = 1) were identified by reciprocal nearest-neighbour matching. Complementarity was expressed as the cosine similarity of unit surface normals of paired facing triangles averaged for each tree pair, ranging from minus one for fully opposed normals to one for perfectly aligned normals. Similarity values below zero therefore reflect overlapping crowns and values above zero non-overlapping crowns with shape similarity increasing towards one. Additionally, we recorded the average distance between paired facing triangles.
Facing triangles were identified by reciprocal nearest-neighbour matching of triangle centroids, and complementarity was calculated as the cosine similarity of paired unit normals, ranging from −1 to 1. For each tree pair, complementarity was summarized by the mean similarity; the mean inter-triangle distance was also recorded.

**Implementation / review note.** Both overlapping draft descriptions are retained. Check normal orientation, matching and interpretation against [`R/D1_complementarity.R`](R/D1_complementarity.R) before treating the sign convention as verified.

