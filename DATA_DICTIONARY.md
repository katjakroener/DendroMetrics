# Output data dictionary

This dictionary covers the main `<plot>_all_individual_tree_metrics.csv` and
`All_external_drivers.csv` outputs, checked against the SB_1 and SB_2 example
headers and the current implementation. Intermediate tables are not covered.
For calculation details, see [METHODS.md](METHODS.md); for the sequence and
output locations, see [the workflow guide](WORKFLOW.md).

Each row below describes one column or a family of columns: replace the
bracketed item with each listed value to obtain the exact column names. Input
tree tables can carry additional columns not listed here. Columns available
depend on dataset type, inputs and successful calculations. `NA` means missing
or unavailable, not necessarily zero.

Distances, heights and coordinates assume metre-based input; areas and volumes
are therefore in m² and m³. Coordinates are generally in each tree's local
normalized system; offsets locate that system in the original coordinates.
Azimuths are degrees clockwise from north (+Y), with +X east. Ratios and CVs
are dimensionless unless otherwise stated.

## Tree identifiers, inputs and geometry

These columns occur in the individual-tree table; some are also copied into the
driver table. The driver table uses `TreeID` for the short ID instead of the long
ID used in the individual-tree table.

| Column | Description | Unit |
|---|---|---|
| `TreeID` | Individual-tree table: full tree/file identifier. Driver table: short inventory tree ID. | ID |
| `TreeID_short` | Short tree ID used in sample and inventory tables. | ID |
| `TreeID_long` | Full tree/file identifier retained in the driver table. | ID |
| `SampleTree` | Whether the tree is designated a sample tree. | TRUE/FALSE |
| `ExcludeTree` | Whether the tree is marked for exclusion during preparation. | TRUE/FALSE |
| `Species` | Species code associated with the tree. | code |
| `cbh` | Crown base height used in the analysis; may be the secondary crown base when selected during preparation. | m |
| `cbh_notanalysis` | Original primary crown base height before any secondary-crown substitution. | m |
| `scbh` | Manually annotated secondary crown base height. | m |
| `sh_notanalysis` | Original annotated stem height, before the conifer adjustment used for stem analysis. | m |
| `sh` | Stem height used to delimit stem analysis: normally annotated height; for specified conifers the lower of annotated height and `cbh`. | m |
| `dbzh` | Annotated height of the lowest dead branch, used to delineate the dead-branch zone in conifers. | m |
| `offset_x`, `offset_y`, `offset_z` | Original minimum X, Y and Z subtracted when normalizing the tree point cloud. Add to local coordinates to recover original coordinates. | m |
| `stem_base_x`, `stem_base_y`, `stem_base_z` | Estimated stem base coordinates in the local tree system. | m |
| `DBH` | Diameter at breast height estimated from a circle fit to the 1.2–1.4 m stem slice; driver-table DBH is the corrected inventory value. | m |
| `tree_height` | Height range of the normalized individual-tree point cloud. | m |
| `distance_to_hull` | Distance from the sample-tree inventory position to the plot hull boundary; present for eligible plot datasets. | m |

## Crown metrics

| Column | Description | Unit |
|---|---|---|
| `hd_ratio` | Tree height divided by DBH. | ratio |
| `crown_length` | Vertical distance from the analysis crown base to the tree top. | m |
| `crown_depth_ratio` | Crown length divided by tree height. | ratio |
| `crown_slenderness_ratio` | Reported crown length divided by reported maximum crown radius. | ratio |
| `top_heaviness` | Z of the point of maximum horizontal crown radius divided by the point-cloud top Z. | ratio |
| `crown_max_radius` | Maximum horizontal distance from the crown-base-band centre to a crown point. | m |
| `sun_crown_ratio` | Crown length above the point of maximum horizontal radius divided by crown length. | ratio |
| `crown_proj_area` | Area of the concave hull of crown points projected onto XY. | m² |
| `crown_centre_3D_X`, `crown_centre_3D_Y`, `crown_centre_3D_Z` | Mean X, Y and Z of downsampled crown points, in local coordinates. | m |
| `crown_volume` | Volume of the 3D crown alpha shape. | m³ |
| `crown_surface_area` | Surface area of the 3D crown alpha shape. | m² |
| `crown_compactness` | Crown volume divided by crown surface area. | m |
| `crown_complexity_index` | Crown surface area divided by the surface area of a sphere of equal volume. | ratio |
| `mean_radius` | Mean 3D distance from crown centroid to alpha-shape triangle centres. | m |
| `sd_radius` | Standard deviation of those distances. | m |
| `var_radius` | Variance of those distances. | m² |
| `cv_radius` | Unweighted standard deviation divided by mean of those distances. | CV |
| `cv_radius_weighted` | Area-weighted standard deviation divided by area-weighted mean of those distances. | CV |
| `p90_p10_radius` | 90th percentile minus 10th percentile of those distances. | m |
| `rms_local_[r]` | RMS angle between each surface normal and the mean of neighbouring normals within radius `r`; `r` = 0.5, 1, 2, 3, 5 m. | degrees |
| `mean_neighbors_[r]` | Mean number of neighbouring surface triangles for triangles with at least two neighbours; same values of `r`. | count |
| `crown_anisotropy` | PCA crown-point anisotropy: (λ1 − λ3) / λ1. | ratio |
| `crown_linearity` | PCA crown-point linearity: (λ1 − λ2) / λ1. | ratio |
| `crown_planarity` | PCA crown-point planarity: (λ2 − λ3) / λ1. | ratio |
| `crown_main_axis_X`, `crown_main_axis_Y`, `crown_main_axis_Z` | X, Y and Z components of the upward-oriented first PCA eigenvector. | unit vector |
| `crown_lean_zenith` | Angle of the PCA crown main axis from vertical. | degrees |
| `crown_lean_azimuth` | Azimuth of the PCA crown main axis. | degrees |
| `main_axis_zenith` | Angle from vertical of the crown sinuosity axis, from crown-base-band centre to crown centroid. | degrees |
| `main_axis_azimuth` | Azimuth of the crown sinuosity axis. | degrees |
| `sinuosity` | Sum of slice-centre horizontal deviations from the sinuosity axis divided by crown-point vertical extent. | ratio |

Radius statistics use all triangles stored in the alpha-shape object, including
non-boundary triangles. PCA eigenvalues are ordered λ1 ≥ λ2 ≥ λ3.

## Crown partition volumes and variation

For `[direction]`, substitute `N`, `NE`, `E`, `SE`, `S`, `SW`, `W`, or `NW`.
For `[n]`, substitute an integer 1–10, from bottom to top. Sector and layer
volumes are computed from separate alpha shapes; they need not sum to total
`crown_volume`. Partitions with too few points can be assigned zero.

| Column | Description | Unit |
|---|---|---|
| `crown_vol_[direction]` | Crown volume in the directional sector centred on the stem base. | m³ |
| `crown_vol_centroid_[direction]` | Crown volume in the sector centred on the crown centroid. | m³ |
| `crown_vol_shcc_[direction]` | Crown volume in the sector centred on the predicted stem position at crown-centroid height. | m³ |
| `crown_vol_th_layer_[n]` | Crown volume in layer `n` of ten equal tree-height intervals. | m³ |
| `crown_vol_ch_layer_[n]` | Crown volume in layer `n` of ten equal intervals over the observed crown-point height range. | m³ |
| `crown_vol_centroid_cv` | Rounded CV of available centroid-centred sector volumes; missing values omitted. | CV |
| `crown_vol_shcc_cv` | Rounded CV of available stem-at-centroid-height sector volumes; missing values omitted. | CV |
| `crown_vol_cardinal_sb_cv` | CV of the eight stem-base-centred sector volumes. | CV |
| `crown_vol_cardinal_shcc_cv` | CV of the eight stem-at-centroid-height sector volumes. | CV |
| `crown_vol_cardinal_cc_cv` | CV of the eight crown-centroid-centred sector volumes. | CV |
| `crown_vol_th_cv` | CV of the ten tree-height layer volumes. | CV |
| `crown_vol_ch_cv` | CV of the ten crown-height layer volumes. | CV |

The last five CVs replace missing partition values with zero, which can also
hide unavailable data; they are not rounded further. CVs may be undefined when
the mean partition volume is zero.

## Stem and crown displacement metrics

| Column | Description | Unit |
|---|---|---|
| `stem_range_z_min` | Original minimum fitted-circle height defining the analysed stem range. | m |
| `stem_range_z_max` | Maximum height of retained fitted stem circles. | m |
| `lean_zenith` | Angle of the fitted global stem axis from vertical. | degrees |
| `lean_azimuth` | Azimuth of the fitted global stem axis. | degrees |
| `stem_x_at_hcc`, `stem_y_at_hcc` | Predicted local stem X and Y at crown-centroid height, from the upper stem axis. | m |
| `bend_median` | Median orthogonal distance of fitted circle centres from the global stem axis. | m |
| `bend_rms` | Root mean square of these orthogonal distances. | m |
| `bend_direction_mean` | Circular mean azimuth of the circle-centre offsets from the axis. | degrees |
| `bend_direction_consistency` | Circular resultant length of bend directions; 0 indicates dispersed directions, 1 perfect alignment. | 0–1 |
| `max_bend_z` | Height of the fitted circle with the greatest orthogonal distance from the stem axis. | m |
| `displacement_total` | Horizontal distance from stem base to crown centroid. | m |
| `crown_displ_direction` | Azimuth from stem base to crown centroid. | degrees |
| `angle_diff_stem_crown` | Smallest angular difference between stem lean and crown displacement azimuths. | degrees |
| `stem_magnitude` | Horizontal distance from stem base to predicted stem position at crown-centroid height. | m |
| `branch_magnitude` | Horizontal distance from that predicted stem position to the crown centroid. | m |
| `contribution_stem` | Stem component projected onto total displacement, expressed as a share of total displacement. | % |
| `contribution_branch` | Branch/crown component projected onto total displacement, expressed as a share of total displacement. | % |

Projected shares can be negative or exceed 100%. For zero total displacement,
the shares are undefined and any computed direction is not meaningful.

## External drivers

Plot datasets can produce radial, point-cloud and terrain drivers; structural
drivers are computed for explicit-neighbour datasets. In the example, SB_1 has
drivers and sample-only SB_2 does not. Common tree fields are defined above.

### Radial competition

For `[radius]`, substitute `1CR`, `1.5CR`, `2CR`, or `10m`: respectively 1,
1.5 or 2 times maximum crown radius, or a fixed 10 m. A minimum search radius
of 2.5 m applies. `H` is Hegyi, and `BA` is neighbour basal area. With distance
`d` between stems, pairwise Hegyi strength is `(neighbour DBH / focal DBH) / d`;
pairwise directional BA strength is `π × (neighbour DBH / 2)² / d`.

| Column | Description | Unit |
|---|---|---|
| `CI_H_rad_[radius]` | Sum of pairwise Hegyi strengths within the search radius. | m⁻¹ |
| `CI_H_rad_vec_mag_[radius]` | Magnitude of the summed Hegyi-weighted direction vectors. | m⁻¹ |
| `CI_H_rad_azimuth_[radius]` | Azimuth of the summed Hegyi vector. | degrees |
| `CI_H_rad_dom_[radius]` | Largest pairwise Hegyi strength. | m⁻¹ |
| `CI_H_rad_dom_azimuth_[radius]` | Direction from the dominant Hegyi neighbour toward the focal tree. | degrees |
| `CI_BA_rad_[radius]` | Sum of neighbour basal areas, without distance weighting. | m² |
| `CI_BA_rad_ha_[radius]` | Sum of neighbour basal areas divided by the search-circle area in hectares. | m²/ha |
| `CI_BA_rad_vec_mag_[radius]` | Magnitude of the summed distance-weighted BA direction vectors. | m |
| `CI_BA_rad_azimuth_[radius]` | Azimuth of the summed distance-weighted BA vector. | degrees |
| `CI_BA_rad_dom_[radius]` | Largest pairwise distance-weighted BA strength. | m |
| `CI_BA_rad_dom_azimuth_[radius]` | Direction from the dominant BA neighbour toward the focal tree. | degrees |

Vectors point from neighbours toward the focal tree, not towards the
competitors. An edge check or absence of neighbours can yield `NA`; a reported
azimuth for a zero vector should not be interpreted as a meaningful direction.

### Point-cloud competition (TreeCompR)

The workflow calls `TreeCompR::compete_pc()` with both methods and package
defaults. The installed example version is
[TreeCompR b37d518](https://github.com/juliarieder/TreeCompR/blob/b37d51896f57fd7076a5596b0e3de5ece03434f0/R/compete_pointcloud.R).

| Column | Description | Unit |
|---|---|---|
| `Height` | Target-tree height estimated by TreeCompR. | m |
| `Type` | TreeCompR search-centre position type; default is crown centre. | text |
| `CI_cone` | Number of non-target 0.1 m voxels inside the search cone. | count |
| `height_cone` | Fraction of target height at which the search cone opens; default 0.6. | fraction |
| `CI_cyl` | Number of non-target 0.1 m voxels inside the search cylinder. | count |
| `rad_cyl` | Search-cylinder radius; default 5. | m |

### Structural-neighbour competition and terrain

Contact-zone pair strength is contact area divided by median alpha-shape
distance. Structural Hegyi and BA use the same pairwise formulas as the radial
indices, restricted to structural neighbours. Non-finite pairwise contributions
are set to zero. Vectors and dominant azimuths point from neighbour to focal.

| Column | Description | Unit |
|---|---|---|
| `CI_CZ_struct` | Sum of contact-zone pair strengths. | m |
| `Cx_total_CZ_struct`, `Cy_total_CZ_struct` | X and Y components of the summed contact-zone vector. | m |
| `CI_CZ_struct_vec_mag` | Magnitude of the summed contact-zone vector. | m |
| `CI_CZ_struct_azimuth` | Azimuth of the summed contact-zone vector. | degrees |
| `CI_CZ_struct_dom` | Largest contact-zone pair strength. | m |
| `CI_CZ_struct_dom_azimuth` | Direction from the dominant contact-zone neighbour toward the focal tree. | degrees |
| `CI_CZ_struct_norm` | Contact-zone scalar divided by focal crown surface area. | m⁻¹ |
| `CI_H_struct` | Sum of structural-neighbour Hegyi strengths. | m⁻¹ |
| `Cx_total_H_struct`, `Cy_total_H_struct` | X and Y components of the summed structural Hegyi vector. | m⁻¹ |
| `CI_H_struct_vec_mag` | Magnitude of the summed structural Hegyi vector. | m⁻¹ |
| `CI_H_struct_azimuth` | Azimuth of the summed structural Hegyi vector. | degrees |
| `CI_H_struct_dom` | Largest structural-neighbour Hegyi strength. | m⁻¹ |
| `CI_H_struct_dom_azimuth` | Direction from the dominant Hegyi neighbour toward the focal tree. | degrees |
| `CI_BA_struct` | Sum of structural-neighbour basal areas, without distance weighting. | m² |
| `CI_BA_struct_vec_mag` | Magnitude of the summed distance-weighted structural BA vector. | m |
| `CI_BA_struct_azimuth` | Azimuth of the summed distance-weighted structural BA vector. | degrees |
| `CI_BA_struct_dom` | Largest distance-weighted structural-neighbour BA strength. | m |
| `CI_BA_struct_dom_azimuth` | Direction from the dominant BA neighbour toward the focal tree. | degrees |
| `slope` | DTM slope at the sample-tree inventory position. | degrees |
| `aspect` | DTM aspect at the sample-tree inventory position. | degrees |
