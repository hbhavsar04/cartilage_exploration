# Cartilage exploration
## Background
Opercle project goal: reveal uncharacterized heterogeneity in gene expression that might region specific opercle morphogeneisis.
Previously, I have built a 3D gene expression atlas of about 30 genes in the 3 dpf zebrafish opercle.
These genes were chosen because they were osteoblastic marker genes in the zscape atlas data. 
I used col27a1a as the reference channel and carried over the registration onto an averaged template.
* The template was built using SyGN (ANTs build template function).
* Reasonable defaults were chosen as a first pass (v3) and more optimized parameters are being chosen emprically
After registration to the template, I used spatially aware (BANKSY) and unaware (Seurat) clustering to group alike voxels.
I also used Tangram to impute expression of further genes to map onto the atlas. 
I used this imputation to nominate genes that are good candidates to potentially stregthen the tangram imputation and identivy further gene expression clusters.

One of the main weaknessess of this approach is that, at 3dpf, the osteoblast cluster contains reletively few cells and the cells that are present are reletively low depth.
Therefore, I wondered whether this technique would work even better for looking at other skeleton tissues such as the cartilage of the hyomandibular or hyosymplectic. 
There are a few reasons I think this might be the case:
* there may be better single cell data availible for this tissue since it is alrger at 3 dpf
    * I can check this by looking in the zscape data
* the hyosymplectic contains a lot of different structures and areas that could contain heterogeneous gene expression
    * including the foramen, muscle attachment sites, a joint region, etc.

## Overall plan
Before deciding whether this is a good direction to pursue,  I want to know whether there is better single cell data for chondrocytic cells that might make up the hyomandibular.
Next, I want to get a sense for the state of the literature to decide how this project might fit and if it's worth doing.
### Single cell exploration
Basic question: how many chondrocytes are there in the zscape and Fabian (sox10+ sorted cells)?
#### Implementation
Scripts in `analysis/zscape_fabian_counts/` (run from the repo root, in order); outputs in `results/`.
* `01_zscape_counts.R`: counts from the zscape `cell_type_sub` labels (cartilage = jaw chondrocyte + chondrocranium; osteoblast = osteoblast + mineralized tissue, bone), plus a per-cell marker gate as a check, plus depth per cell type.
* `02_fabian_counts.R`: the Fabian objects have no labels, so clusters were called cartilage or osteoblast by hand from marker detection (the calls and reasons are in the script header).
* `03_summary_figure.R`: `results/cartilage_vs_osteoblast_counts.pdf`

Result (cartilage vs osteoblast):

| dataset | stage | cartilage | osteoblast |
|---|---|---|---|
| zscape | 48 hpf | 551 | 93 |
| zscape | 72 hpf | 1869 | 187 |
| zscape | 96 hpf | 165 | 14 |
| Fabian scRNA | 3 dpf | 865 | 0 (no OB cluster) |
| Fabian scRNA | 5 dpf | 951 | 242 |
| Fabian snATAC | 3 dpf | 843 | 508 |
| Fabian snATAC | 5 dpf | 181 | 405 |

* Cartilage cells outnumber osteoblasts about 10x in zscape at 72 hpf and about 4x in Fabian scRNA-seq at 5 dpf. snATAC-seq is the exception at 5 dpf.
* Depth per cell is not better for cartilage in zscape (median ~340-410 UMI, similar to osteoblasts at ~360). The gain there is in cell number, not depth. Fabian cells are ~10x deeper (median ~3,200-3,700 UMI).
* zscape 96 hpf has few cells overall (11.7k), so 72 hpf is the useful stage there.

### Cartilage vs osteoblast subclustering / heterogeneity
Questions:
* Are chondrocytes heterogeneous?
* Are they more heterogeneous than osteoblasts?
* Do they give a better basis for inferring spatially restricted genes?

#### Implementation
Scripts in `analysis/cart_ob_subclustering/` (run from the repo root, in order). Outputs are in `results/`, with one folder per subset. Intermediate Seurat objects go in `results/objects/`, which is gitignored.
* `helpers.R`: the pipeline (SCTransform v2 → PCA → SNN on 15 PCs → Leiden at res 0.1–2.0) and the metrics.
  * A cluster counts as **supported** if it has ≥5 markers vs the rest of the subset (presto AUC ≥ 0.7, padj < 0.05, detected in ≥20% of the cluster). Ribosomal, mito and heat-shock genes don't count as markers.
* `01_build_subsets.R`: six subsets.

  | id | source | cells |
  |---|---|---|
  | `zs72_cart` | zscape 72 hpf, jaw chondrocyte + chondrocranium | 1869 |
  | `zs72_jaw` | zscape 72 hpf, jaw chondrocyte only | 1379 |
  | `zs72_ob` | zscape 72 hpf, osteoblasts | 187 |
  | `fab5_cart` | Fabian 5 dpf, cartilage | 951 |
  | `fab5_ob` | Fabian 5 dpf, osteoblasts | 242 |
  | `fab3_cart` | Fabian 3 dpf, cartilage only | 865 |

  Group calls are the same as in `zscape_fabian_counts`.
* `02_subcluster.R`: for each subset, writes clustree, UMAPs at each resolution (plus original label, batch, UMI and cycling score), markers per resolution, cluster sizes with QC (% mito/ribo), batch composition, and `subcluster_summary.csv`.
* `03_matched_comparison.R`: the fair comparison. Within each dataset, cartilage is subsampled to the same n as the osteoblasts (90% of the OB count: 168 cells for zscape, 217 for Fabian) **and** matched to the OB UMI distribution. 50 subsamples per group are run through the same pipeline. Per subsample it records:
  * supported clusters per resolution
  * cluster stability (ARI on re-clustered 80% subsets)
  * genes above Poisson noise
  * PCs above a gene-permutation null
  * dispersion
  * co-varying module genes
* `04_spatial_markers.R`: known regional genes (dorsal hyoid/HM, ventral, joint, perichondrium, maturation), checked for detection and for whether they mark a subcluster. Also finds co-varying gene modules in each subset (`gene_modules.csv`).
* `05_summary_figure.R`: `results/cart_ob_heterogeneity_summary.pdf`

#### Results
* **Yes, cartilage is heterogeneous, but the main axes are tissue/state, not region.** Across both datasets, the reproducible subclusters are:
  * chondrocranium vs jaw (zscape)
  * mature chondrocytes (`matn1`, `col9a*`, `epyc`, `cnmd`)
  * perichondrium/early chondroblasts (`col8a2`, `itga9`, `loxl4`, `f13a1b`, `hapln1a`; this is Fabian 3 dpf cl15 again)

  The rest are technical. Ribosomal/heat-shock and mito-high clusters appear in Fabian 3 dpf, where res-0.5 cl2 is 96% one bio.rep. There is a muscle-gene cluster in zscape jaw (res-0.5 cl4: `ttn`, `myhz1`), probably doublets or ambient RNA. The zscape chondrocranium also carries an odd `qkib`/`slc4a4a`/`cx43` program that should be checked. Look at `cluster_sizes.csv` (QC columns) and the markers before reading anything into higher resolutions.
* **More heterogeneous than osteoblasts? Only in zscape, and mostly because of the chondrocranium/jaw split.**

  | matched comparison (median of 50) | zscape cart | zscape jaw only | zscape OB | Fabian cart | Fabian OB |
  |---|---|---|---|---|---|
  | supported clusters, res 1.0 | 3 | 2 | 1 | 3 | 4 |
  | stability ARI, res 1.0 | 0.90 | 0.71 | 0.71 | 0.70 | 0.70 |
  | genes above Poisson noise | 1580 | 1410 | 1350 | 2560 | 2590 |
  | PCs above permutation null | 5 | 4 | 5 | 8 | 8 |
  | co-varying module genes | 132 | 24 | 10 | 86 | 122 |

  * In zscape, jaw cartilage alone is only modestly more structured than osteoblasts: 2 vs 1 supported clusters and more module genes, with the same stability and effective dimension.
  * In the deeper Fabian data at matched n, osteoblasts are **as or more** heterogeneous than cartilage. The OB subclusters are mature OB (`spp1`, `col10a1a`, `phex`), a `foxp4`/`hhip`/`pdgfra` progenitor-like group and a `tnmd`/`wif1` group.
  * So the advantage of cartilage is cell number, not more structure per cell.
  * The Wilcoxon p-values in `matched_global_summary.csv` are descriptive only. Subsamples overlap, especially for OB, where each subsample is 90% of the same cells.
* **Spatially restricted genes:**
  * zscape is too shallow. Known regional genes (`hand2`, `dlx5a`, `jag1b`, `hey1`, `emx2`, `nkx3-2`, `barx1`, `gdf5`) are each detected in ≤4% of cartilage cells.
  * In Fabian they are detected in 5–60% of cells (`hey1` 61% at 3 dpf, `nkx3.2` 37%, `dlx5a` 22–25%, `hand2` 15–20%, `barx1` 12–18%, `emx2` 11%). But none marks a subcluster well (best AUC ≤ 0.72). Regional identity is a minor signal next to maturation state, so unsupervised subclustering will not hand us spatial domains directly.
  * One module may be regional: Fabian 3 dpf M4 (`sfrp2`, `sfrp5`, `foxf2a`, `fgfrl1a`).
  * Bottom line: Fabian cartilage (~900 deep cells per stage) is the better substrate for imputation than zscape. Spatial genes will need a supervised route (seed genes / a cartilage HCR atlas + Tangram), not clustering alone.

#### Other ways to assess heterogeneity (next steps)
1. **Gene-module / gene-program analysis** (Hotspot, NMF/cNMF, or WGCNA-style), instead of discrete clusters. Score known regional genes against modules. Spatial domains show up as co-varying programs more often than as clusters.
2. **Supervised regional scoring**: seed with known dorsal/ventral/joint genes (`hey1`/`jag1b`/`pou3f3b` vs `hand2`/`dlx5a` vs `nkx3.2`/`barx1`/`gdf5`). Rank genes by correlation with each seed score to nominate HCR candidates.
3. **Cross-dataset reproducibility** (MetaNeighbor AUROC or label transfer zscape ↔ Fabian 3 ↔ 5 dpf). Structure seen in more than one dataset is believable.
4. **Ground-truth benchmark**: rerun the opercle Tangram pipeline with Fabian 5 dpf OB in place of zscape OB, and check how many of the ~30 HCR genes are recovered in leave-one-gene-out. That gives a baseline to compare a cartilage atlas against.
5. **Continuous variation**: pseudotime from perichondrium to chondrocyte to mature/hypertrophic, to separate maturation from regional identity. Then regress maturation out and recluster.
6. **Technical cleanup before going deeper**: doublet removal (scDblFinder), ambient RNA (SoupX/decontX) and mito/ribo filtering. These drive several of the current subclusters.
7. **snATAC (Fabian)**: regulon/TF-accessibility heterogeneity (chromVAR). Regional TFs like `hand2`/`dlx` may be clearer in accessibility than in sparse RNA.

### literature search


## repo organization
### literature
I will select relevant pdfs and upload them to a shared volume.


#### Syncing and converting PDFs
Run `uv run lit/sync_lit.py` whenever new PDFs are added to the shared volume
(`/Volumes/kwongroup/Hayden Bhavsar/pdf_share/cartilage`; the volume must be mounted). The script:
1. copies any PDFs not yet in `lit/pdfs/`
2. converts each PDF that doesn't have a Markdown version yet into `lit/text/<name>.md` using [GROBID](https://github.com/grobidOrg/grobid), and keeps the raw TEI XML in `lit/text/tei/`

GROBID 0.9.1 is installed natively at `~/tools/grobid` (override with `GROBID_HOME`) and runs on Homebrew's `openjdk@21`.
If GROBID isn't already running, the script starts it, then stops it when the run is done (startup takes about 30 s).
Options: `--force` reconverts everything, `--source PATH` uses a different folder, and `--grobid-url URL` points to another server.
`lit/pdfs/` and `lit/text/` are gitignored.
