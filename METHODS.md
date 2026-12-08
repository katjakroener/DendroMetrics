# Metrics and neighborhood methods

This working methods text describes the metrics and neighbourhood workflow. Some settings in earlier analyses may differ from those described here.

## Contents

- [Preparation and annotations](#preparation-and-annotations)
- [Crown metrics](#crown-metrics)
- [Stem metrics and crown displacement](#stem-metrics-and-crown-displacement)
- [Crown complementarity](#crown-complementarity)
- [Neighborhood identification and drivers](#neighborhood-identification-and-drivers)

## Preparation and annotations

### Crown base and stem height annotations

Crown base height, secondary crown base height, stem height, and the height of the lowest dead branch (for conifers) were manually annotated for sample trees and their proximity neighbours. The primary crown base height was defined as the lowest point of the primary live crown and used to extract crown points for the computation of crown-related space exploration metrics. Similarly, the secondary crown base height was defined as the lowest point of the secondary live crown. For trees with a secondary crown of relevant size, the secondary crown base height was used to extract crown points. Stem height was defined for broadleaved trees as the height of the first stem bifurcation, or, alternatively, as the height at which the diameter of the primary branches reached approximately one third of the stem diameter or the stem diameter fell below approximately 7 cm. For conifers, the latter criterion was generally applicable, but stem height was not used in subsequent analyses because within-crown point cloud quality was insufficient in most cases. The height of the lowest dead branch was recorded to delineate the dead-branch zone in conifers.

## Crown metrics

### Crown ratios

Crown ratios were calculated using manually annotated crown base heights, tree heights and maximum crown radii. Maximum horizontal crown radius was defined as the greatest horizontal distance of crown points above the crown base from the mean XY position of points in a ±0.2 m band around crown-base height. The band was centred on the minimum point-cloud height plus crown base height, with strict bounds and complete, unique XYZ points. Crown length was the vertical distance from the crown base to the tree top. Crown depth ratio was crown length divided by tree height, and crown slenderness ratio was crown length divided by maximum horizontal crown radius, using the values rounded to two decimal places. Top heaviness was the height of the point with maximum horizontal crown radius divided by the point-cloud tree-top height, following Pretzsch et al. (2022; https://doi.org/10.1007/s00468-022-02297-x). The sun crown ratio was the proportion of crown length above the height of the maximum horizontal crown radius.

### Crown centroid

The crown centroid was calculated as the mean of the 3D coordinates of the downsampled crown points.

### Crown volume asymmetry

Crown volume asymmetry was quantified by partitioning the crown points into eight cardinal sectors, with the stem base and the stem position at crown centroid height as the origin, and into ten equal-thickness layers along tree height and crown length.
For each partitioning scheme, partition volumes were derived from sector or layer alphashapes (alpha = 1) and summarized by their coefficient of variation (CV).

For the five CVs corresponding to the original downstream analysis, missing sector or layer volumes were replaced with zero before calculating the unrounded sample CV. Two additional, rounded CVs use different missing-value handling.

### Crown alpha shapes, volume and complexity

3D crown alpha shapes (alpha = 1) were fit using the alphashape3d R package (Lafarge and Pateiro-Lopez, 2023; package DOI: https://doi.org/10.32614/CRAN.package.alphashape3d) to extract the crown volume and crown surface area required for the computation of the crown volume, complexity, and complementarity metrics.
Crown volume, derived from the crown alphashape, was strongly correlated with DBH (Spearman’s ρ = 0.75), reflecting allometric scaling. To isolate species-specific variation of crown volume from tree size, we derived a relative crown volume metric using back transformed residuals from a species-pooled log-log model with DBH.
The crown complexity index was computed as the ratio of the crown alpha shape surface area to the surface area of a sphere with the same volume as the crown alpha shape.

The complexity index was calculated from volume and surface area rounded to two decimal places. Crown compactness was calculated separately as crown volume divided by crown surface area. Relative crown volume was calculated downstream rather than by the individual-tree function.

### Variation in 3D crown radii

Variation in 3D crown radii was computed as the area-weighted CV of distances from the crown centroid to the centroids of triangles stored in the crown alpha-shape object, including non-boundary triangles.
The CV of the 3D radius was strongly correlated with crown slenderness (Spearman’s ρ = 0.78), as very slender or stout crowns inherently exhibit greater radius variance. To isolate radius variation from slenderness, we derived a relative 3D radius variation metric using back transformed residuals from a log-log model with the crown slenderness ratio.

Relative 3D-radius variation was calculated downstream; the individual-tree function returns weighted and unweighted statistics.

### Local surface roughness

Local surface roughness was computed as the root mean square (RMS) of the angles between surface triangle normals and the mean direction of neighbouring surface normals within a radius of 3 m, reflecting primary branch-scale crown plasticity. Neighbours were selected by triangle-centroid distance; the mean direction was calculated from the unweighted mean of their unit normals. At least two neighbours per triangle and three valid angles were required.
To examine the scale dependence of local surface roughness, we calculated the metric using neighbourhood radii of 0.5, 1, 2, 3 and 5 m (Figure 1). We selected a radius of 3 m for the primary analysis to characterize branch-scale crown structure while retaining a local measure.

### Crown sinuosity

Crown sinuosity was computed following Martin-Ducup et al. (2016; https://doi.org/10.1016/j.foreco.2016.04.047). A symmetry axis connected the crown centroid to the mean XY position of input points in an inclusive ±0.2 m band around crown base height, placed at crown base height. The axis zenith angle described crown lean magnitude; azimuth was measured clockwise from north where +Y is north and +X is east. The crown was divided into 0.5 m slices along the axis. Sinuosity was the sum of horizontal distances from each eligible slice's 3D convex-hull vertex mean to its orthogonal projection onto the axis, each rounded to 0.01 m, divided by the vertical extent of crown points. Since crown sinuosity scaled linearly with crown lateral extent (Spearman’s ρ = 0.81), it was scaled by maximum crown radius in a downstream analysis.

### Crown shape and orientation

Crown points at or above crown base height were centred and subjected to principal component analysis. For eigenvalues ordered from largest to smallest ($\lambda_1$, $\lambda_2$, $\lambda_3$), anisotropy was $(\lambda_1-\lambda_3)/\lambda_1$, linearity was $(\lambda_1-\lambda_2)/\lambda_1$, and planarity was $(\lambda_2-\lambda_3)/\lambda_1$. The first eigenvector, oriented upwards, described the main crown axis. Its zenith was measured from vertical and its azimuth clockwise from north where +Y is north and +X is east.

## Stem metrics and crown displacement

### Stem section and circle fitting: manuscript wording

**Alternative draft text** - source: [`R/C1_stem_quality_fit.R`](R/C1_stem_quality_fit.R).

To compute the stem-related metrics, first the stem needed to be defined. The section of the stem was defined from the stem base to the manually annotated stem height for broadleaved trees and the manually annotated crown base height for conifers. We used a custom function to fit stem circles to height slices of tree point clouds to fit stem circles to 0.3 m thick slices along the stem section  (StemInventory-branch in the CspStandSegmetnation R-package, Larysch et al. (2025). The circle fits were filtered to remove implausible estimates near the stem base using two criteria. First, radii in the lowest 10% of stem slices were compared with a reference section between 10% and 30% of stem height and removed if they were smaller than the lower outlier threshold defined by the reference distribution (Q1 − 1.5 × IQR) and below 75% of the maximum radius in the basal 10% of slices. Second, abrupt lateral shifts between consecutive circle centres were detected from centre-to-centre distances and removed if they exceeded a threshold of median distance plus three times the median absolute deviation. This lateral-shift filter was applied only to the lowest three circles. Circles flagged by either criterion were excluded from further analyses.

**Implementation / review note.** This longer passage overlaps the individual drafts below and is retained as an alternative. The authors chose the current caller's `iqr_mult = 0.7`, rather than 1.5 in this historical passage. The filter function itself defaults to 1.5. See [`R/C2_stem_metrics.R`](R/C2_stem_metrics.R).

### Stem circle fitting

**Draft text** - source: [`R/C1_stem_quality_fit.R`](R/C1_stem_quality_fit.R).

Stem-related metrics were derived from circles fitted to stem cross-sections in 0.3 m height slices using the StemInventory-branch of the CspStandSegmentation  (Larysch et al., 2025).
The stem section extended from the stem base to the manually annotated stem height in broadleaved trees and to the manually annotated crown base height in conifers.
We used a CNN trained to fit stem circles to height slices of tree point clouds to fit stem circles to 0.3 m thick slices along the stem section  (StemInventory-branch in the CspStandSegmetnation R-package, Larysch et al., 2022).
JF: maybe we describe this: "with a custom AI based circle fitting model"

**Implementation / review note.** The JF comment above is part of the copied draft discussion. The author selected Larysch et al. (2025) for the function description; the historical wording above is retained unchanged. The active workflow uses crown base height for conifers unless their original stem height is lower; an earlier annotated bifurcation can further limit the fitting height.

### Filtering stem circle fits

**Draft text** - source: [`R/C2_stem_metrics.R`](R/C2_stem_metrics.R).

The circle fits were filtered to remove implausible estimates near the stem base using two criteria. First, radii in the lowest 10% of stem slices were compared with a reference section between 10% and 30% of stem height and removed if they were smaller than the lower outlier threshold defined by the reference distribution (Q1 − 1.5 × IQR) and below 75% of the maximum radius in the basal 10% of slices. Second, abrupt lateral shifts between consecutive circle centres were detected from centre-to-centre distances and removed if they exceeded a threshold of median distance plus three times the median absolute deviation. This lateral-shift filter was applied only to the lowest three circles. Circles flagged by either criterion were excluded from further analyses.

**Implementation / review note.** The authors chose the current caller's `iqr_mult = 0.7`, not the draft's 1.5. The corrected threshold for the current workflow is `Q1 − 0.7 × IQR`; the filter function itself defaults to 1.5. Historical run settings remain to be verified.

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

**Implementation / review note.** Both overlapping draft descriptions are retained. The authors chose to retain the implementation. The code reverses one normal in each pair before computing cosine similarity, then averages the two directional means equally. It selects unique nearest triangles in each direction and searches again, rather than retaining only mutually nearest pairs. A short corrected definition is: “Mean cosine similarity between paired surface triangle normals of neighbouring crowns, with one normal reversed and pairing based on two directional nearest-neighbour searches (following van der Zee et al., 2021).” Treat the sign as a measure of normal alignment, not a validated general classifier of crown overlap; see [`R/D1_complementarity.R`](R/D1_complementarity.R) and [METHODS_REVIEW.md](METHODS_REVIEW.md).

## Neighborhood identification and drivers

### Proximity and structural neighbors

**Draft text** - source: [`R/X_find_neighbors.R`](R/X_find_neighbors.R).

Structural neighbours were identified for all sample trees in datasets with manually segmented neighbouring trees. First, proximity neighbours were obtained by a radial search on a 20-cm voxelized representation of the plot point cloud and trees with at least one point within 5-15 m of the focal tree stem base, depending on stand density, were retained as candidate neighbours. Candidate pairs were then checked for vertical crown overlap using the manually annotated crown base heights and the tree tops. Pairs were retained only if the vertical overlap exceeded 5 m. The overlapping crown region was subdivided into 0.5-m vertical slices, and slices containing fewer than five points per tree were ignored. For each slice, the horizontal centroids of the two slice point clouds defined a local axis. The outer crown contour of each tree was approximated by a 2D convex hull of the slice points, boundary points were sampled along the hull and their positions were projected onto the local axis. A slice pair was considered to have unobstructed contact when the minimum separation between the projected crown boundaries was smaller than 3 m and no points from other trees occurred within a 2-m corridor around the axis. Trees were classified as structural neighbours if at least ten slice pairs met these criteria.

**Implementation / review note.** The active wrapper in [`R/Ez_Neighborhood_helper.R`](R/Ez_Neighborhood_helper.R) uses 0.5-m slices, a 3-m threshold and 10 unobstructed slices; lower-level function defaults differ. Its proximity helper defaults to a 15-m radius and 0.2-m voxels, but actual prepared inputs and configured radii must be checked. The chosen current-workflow rule treats `corridor_width = 2` as a total width (`perp_dist <= corridor_width / 2`) along the segment between slice centroids. A slice is blocked when **more than five** other-tree points lie within that corridor; up to five are allowed, contrary to the preserved draft. Historical configurations and outputs still need review.

The voxel-based proximity search selects a square range of XY voxel indices,
not an exact circular radius. The code's 3 m structural comparison uses the
minimum **signed** projected difference between sampled hull points (`<= 3`),
not an explicitly computed absolute separation. Negative differences can pass
the threshold; its geometric interpretation requires review.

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
