# Spatial pattern of c-fos labeled cells in the retina

c-fos is a protein that neurons make after they have been active. This analysis measures c-fos brightness in 2,757 retinal cells and asks whether the brightest 10% sit closer together than expected by chance.

## Data

One fluorescence image of a retina stained for c-fos, 762 by 762 µm, and a mask that marks the outline of every cell. Both are in [`data`](data). The images are courtesy of Dr. Marie Suver and are shared here with permission.

| File | Contents |
| --- | --- |
| `cfosRetina.tif` | Fluorescence image, 918 by 918 pixels, 16-bit |
| `cfosRetina_cp_masks.png` | Cell mask. Each pixel holds the number of the cell it belongs to, or 0 for background. |

![c-fos image and cell mask](figures/image_and_mask.png)

## Analysis

`cfos_analysis.m` does the following:

1. Measures the center and mean brightness of each cell.
2. Selects the brightest 10% (276 cells) and finds the distance from each one to its nearest neighbor in that group.
3. Draws 5,000 random samples of 276 cells from the same image and measures them the same way.
4. Subtracts the local background from the image and repeats the comparison, to check whether uneven staining explains the result.

## Results

**A small share of cells is much brighter than the rest.** Brightness has a long right tail.

![Distribution of cell brightness](figures/cell_brightness.png)

**The brightest cells are slightly closer together than chance.** Their mean nearest-neighbor distance is 21.5 µm, against 24.1 µm for random samples of the same size. Fewer than 1 in 1,000 random samples were as tightly spaced.

![Brightest cells compared with random samples](figures/spatial_comparison.png)

**Background explains part of this.** After subtracting the local background, the distance rises to between 22.4 and 23.2 µm, and about 1% to 10% of random samples are as tightly spaced. The exact values depend on how wide an area is used to estimate the background. The clustering is therefore weak evidence that active cells group together, not a firm result.

## Limits

- This is one image from one retina.
- Light from a bright cell can spill into its neighbors and make them look brighter, which would also produce clustering.

## Running the code

You need MATLAB R2020a or later. No toolboxes are required. Download the repository, open `cfos_analysis.m`, and click **Run**. The data files are included, and the figures are saved to the `figures` folder.
