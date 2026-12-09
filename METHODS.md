# Metrics and neighborhood methods

This methods text describes the current metrics and neighbourhood workflow.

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

Crown volume asymmetry was quantified by partitioning the crown points into eight cardinal sectors about the stem base, crown centroid, and stem position at crown-centroid height, and into ten equal-thickness layers along tree height and crown length.
For each partitioning scheme, partition volumes were derived from sector or layer alphashapes (alpha = 1) and summarized by their coefficient of variation (CV).

For five sector and layer CVs, missing volumes were replaced with zero before calculating the unrounded sample CV. Two additional, rounded CVs use different missing-value handling.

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

### Stem circle fitting

Stem-related metrics were derived from circles fitted to 0.3 m height slices of the stem point cloud using a CNN-based model in the [StemInventory branch of CspStandSegmentation](https://github.com/JulFrey/CspStandSegmentation/tree/StemInventory) (Larysch et al., 2025; https://doi.org/10.1007/s10342-025-01796-z). In the current workflow, the stem section extends from the stem base to the annotated stem height for broadleaved trees. For conifers it extends to crown base height unless the original stem height is lower; a lower annotated bifurcation can also limit the fitting height.

### Filtering stem circle fits

The circle fits were filtered to remove implausible estimates near the stem base using two criteria. First, radii in the lowest 10% of stem slices were compared with a reference section between 10% and 30% of stem height and removed if they were smaller than the lower outlier threshold defined by the reference distribution (Q1 − 0.7 × IQR in the current workflow) and below 75% of the maximum radius in the basal 10% of slices. Second, abrupt lateral shifts between consecutive circle centres were detected from centre-to-centre distances and removed if they exceeded a threshold of median distance plus three times the median absolute deviation. This lateral-shift filter was applied only to the lowest three circles. Circles flagged by either criterion were excluded from further analyses.

### Stem lean

To derive stem lean metrics, the cleaned circle fits were used to define a stem axis.
Specifically, the X and Y coordinates of the lowest and highest three circle centres
were averaged to obtain robust stem base and top positions, respectively, while the
corresponding Z coordinates were taken as the lowest (zero) and highest circle heights.
The vector connecting the base and top defined the stem axis. Stem lean magnitude was
quantified as the zenith angle of this vector relative to the vertical, and stem lean
direction as its azimuth (0–360°, clockwise from north).

### Stem bend

Stem bend was derived by comparing the fitted circle centres with the straight stem axis connecting the base and top circle centres. For each circle centre, the orthogonal distance to the stem axis and the azimuth of the horizontal offset were calculated. Stem bend magnitude was defined as the median orthogonal distance.

### Stem position at crown-centroid height

The stem position at crown-centroid height was determined by fitting a straight stem axis to the upper 10% of stem circles, with a minimum of three circles, and extracting the XY-coordinates at the crown-centroid height.

### Crown centroid displacement

Crown-centroid displacement was defined as the horizontal distance between the stem base and the crown centroid; its direction was recorded as azimuth in degrees clockwise from north. Total displacement was decomposed into a stem lean component, from the stem base to the stem position at crown-centroid height, and a lateral branch growth and crown lean component, from that stem position to the crown centroid. The components' projected shares of total displacement were expressed as percentages.

## Crown complementarity

### Pairwise crown surfaces

Crown complementarity was quantified for structural neighbour pairs following van der Zee et al. (2021; https://doi.org/10.1093/aob/mcab035). For each tree pair, crown points above crown base height were voxelized at 5 cm resolution, and a pair-specific bounding box around the potential contact zone was defined using nearest-neighbour searches in both directions between the two voxelized crowns (search distance: 3 m). Tree-specific alpha shapes were computed for the crown points within this bounding box (alpha = 1). Surface triangle centroids and unit normals were extracted from the resulting crown surfaces.

### Facing triangles and complementarity

Complementarity was calculated as the mean cosine similarity between paired surface triangle normals of neighbouring crowns, with one normal reversed. Triangle pairing used two directional nearest-neighbour searches: unique triangles selected in each direction were paired with their nearest triangles on the other crown, without requiring mutually nearest pairs. The two directional mean similarities were averaged equally. Mean inter-triangle distance was also recorded. The cosine similarity describes normal alignment; its sign is not treated as a general classifier of crown overlap.

## Neighborhood identification and drivers

### Proximity and structural neighbors

Structural neighbours were identified for sample trees in datasets with manually segmented neighbouring trees. Proximity candidates were selected using a square range of XY voxel indices around the focal stem base in a 20-cm voxelized plot, rather than an exact circular radius. Candidate pairs were checked for vertical crown overlap using crown base heights and tree tops; pairs with at most 5 m overlap were excluded. The overlapping region was divided into 0.5-m vertical slices, and slices with fewer than five points per tree were ignored. The horizontal slice centroids defined an axis from the focal tree to its neighbour. Boundary points sampled from each slice's 2D convex hull were retained within a 2-m-wide corridor between the centroids and projected onto this axis. For each slice, the smallest neighbour projection minus the largest focal projection was compared with a 3-m threshold; a value at or below 3 m passed. Negative values indicate overlap of the projected ranges along the axis, not necessarily overlap in two dimensions. A slice was blocked if more than five points from other trees lay within the corridor. Trees were classified as structural neighbours if at least ten slices passed both criteria.

### Competition and terrain drivers

- **Radial inventory competition:** [`compute_hegyi_rad_index()`](R/E2_competition_indices.R) calculates Hegyi and basal-area indices for a selected search radius; `compute_hegyi_rad_multi()` calls it for 1, 1.5 and 2 times the crown radius and for 10 m. For focal tree $i$ and neighbors $j$ within the selected radius, the Hegyi scalar is $\sum_j (DBH_j/DBH_i)/d_{ij}$. A minimum radius of 2.5 m is used by the index function, and an edge check can return missing values. No neighbors also yields missing values, not zero. See [`R/E2_competition_indices.R`](R/E2_competition_indices.R).
- **3D competition:** Point-cloud competition indices were calculated with `TreeCompR::compete_pc()` using `comp_method = "both"`.
- **Structural-neighbor competition:** The contact-zone scalar sums `contact_area / median_distance_ashape` over neighbors; the structural Hegyi scalar sums `(neighbor_DBH / focal_DBH) / distance_stem`. Non-finite pairwise contributions are set to zero. Directional vectors point from the neighbor toward the focal stem.
- **Terrain:** Slope and aspect, in degrees, were extracted at sample-tree inventory positions from a digital terrain model. When a DTM is generated from the plot cloud, the workflow uses a 10 m resolution; when an existing DTM is read, its own resolution applies. Structural neighbors and complementarity are calculated for explicit-neighbor datasets, whereas radial and 3D competition and terrain also apply to implicit-neighbor datasets.
