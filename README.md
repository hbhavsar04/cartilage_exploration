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
