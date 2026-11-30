# MAPK Base-Editing Screens — Analysis Code

Every analysis figure for the MAPK manuscript, produced by one notebook:
**`MAPK_Master_Analysis.ipynb`**.

A second notebook, **`MAPK_Interactive_Analysis.ipynb`**, runs the same
analysis and renders every figure as interactive Plotly HTML, then assembles
them into a static website for GitHub Pages. It is not needed for the
manuscript.

Two further notebooks cover the work either side of the screens.
**`MAPK_Library_Design.ipynb`** designs the tiling ABE/CBE sgRNA library the
screens were run with — the step upstream of `TableS1-ScreenData.xlsx`.
**`MAPK_Other_Figures.ipynb`** draws the manuscript figures that are not
screen figures: competitive growth, CellTiter-Glo viability, dose response,
BaF3 growth and a published KRAS DMS meta-analysis. Both are structured like
`MAPK_Master_Analysis.ipynb` — environment, imports, shared configuration,
then one section per analysis — and both read a single root workbook,
`TableS6-LibraryDesign.xlsx` and `TableS7-OtherFiguresData.xlsx`, writing to
`Outputs/`.

This consolidates eleven separate Colab notebooks. Plotting primitives come from
[`be_scan`](https://github.com/liaulab/be-scan); everything specific to this
manuscript lives in `code/`.

---

## Quick start

### Google Colab

Open `MAPK_Master_Analysis.ipynb` and run section 0. It installs the pinned
dependency set and `be_scan` into the runtime, so the environment is built from
scratch on every run and no persistent Colab environment or conda environment
is needed.

Section 0 needs the repository present. Either set `REPO_URL` in that cell to
clone it, or mount Drive and point `REPO_DIR` at the copy there.

Then run the notebook top to bottom. Sections 4 onward are independent of one
another and can be run selectively once sections 0–3 have run.

### Locally

```bash
conda env create -f environment.yml
conda activate mapk-analysis
jupyter lab MAPK_Master_Analysis.ipynb
```

Skip section 0 when running locally; the conda environment already provides
everything.

---

## Repository layout

```
MAPK_Master_Analysis.ipynb        print figures (SVG)  -> Outputs/
MAPK_Interactive_Analysis.ipynb   interactive figures  -> docs/
MAPK_Library_Design.ipynb         the sgRNA library     -> Outputs/12-Library-Design/
MAPK_Other_Figures.ipynb          non-screen figures    -> Outputs/13-Other-Figures/
code/                        analysis code not in be_scan
  config.py                  genes, colors, domains, conditions, cutoffs, paths
  data.py                    loading and reshaping TableS1
  build_inputs.py            builds the three Excel inputs from Inputs/
  analysis.py                the analysis itself, shared by both notebooks
  figure_options.py          option dataclasses, in be_scan's style
  structures.py              ligand-to-residue distances, pocket assignment
  charts.py                  bar / histogram / pie / heatmap figures
  boxplot.py                 control boxplot with its significance bracket
  lollipop.py                split lollipop with a pocket-distance panel
  trajectory.py              GMM clustering with an MST pseudotime trajectory
  dms.py                     deep mutational scanning reference data
  sankey.py                  inhibitor-to-gene validated-hit Sankey
  interactive.py             Plotly twin of every figure above
  website.py                 static site generator for docs/
  library_design.py          the seven-step sgRNA library design pipeline
  other_figures.py           loading and reshaping for the non-screen figures
  other_charts.py            the five figure types those figures are drawn with
TableS1-ScreenData.xlsx      all screen data (10 tabs) + the edit-site key
TableS6-LibraryDesign.xlsx   everything the library design reads
TableS7-OtherFiguresData.xlsx  one tidy tab per non-screen experiment
Inputs-cBioPortal.xlsx       patient mutations, one sheet per gene
Inputs-PocketDistances.xlsx  residue-to-ligand distances, one sheet per structure
Inputs-DMS.xlsx              all three DMS datasets, one sheet
Inputs/                      the raw files the three workbooks were built from
  Pocket-Structures/         co-crystal and AlphaFold mmCIF files
  Pocket-Distances/          distances measured from them, one CSV per structure
  cBioPortal/                per-gene patient mutation tables
  DMS-Data/                  published deep mutational scanning datasets
  guide-edit-site.csv        retired: now the edit-site sheet of TableS1
Outputs/                     print figures, SVG + summary CSVs
docs/                        the interactive site (GitHub Pages root)
  index.html                 the whole site: sidebar, figure cards, embedded figure list
  figures/                   every interactive plot, one HTML each, plus manifest.json
requirements.txt             Colab dependency set
environment.yml              conda environment for local use
errors.md                    bugs and inconsistencies found in the originals
Methods_Computational.md     draft Methods text for everything the code does
Notebooks/                   the eleven original notebooks, kept for reference
library_design_JW/           provenance for TableS6, and the notebook it came from
  inputs/                    gene list, MANE summary, design scripts and designs,
                             BEhive and FlashFry scores, exon FASTA, ClinVar
Other_figures_JW/            the notebook TableS7 came from, and its figures
```

---

## Data sources

### Screen data — `TableS1-ScreenData.xlsx`

| Tab | Guides | Contents |
|---|---:|---|
| `GOF-ABE` / `GOF-CBE` | 15,656 / 15,614 | Primary multi-nodal resistance screen: DMSO, SHP2i, KRASi, panRAFi, trametinib, ERKi |
| `LOF-ABE` / `LOF-CBE` | 14,484 / 14,439 | Hyperactivation screen (dox vs untreated). No MAPK1/MAPK3 |
| `LOF-ERK-ABE` / `LOF-ERK-CBE` | 358 / 369 | Earlier hyperactivation screen including ERK. MAPK1 only |
| `MEKi-ABE` / `MEKi-CBE` | 7,775 / 7,789 | Focused MEK-inhibitor panel, 9 drugs. RAF/KSR/MEK genes only |
| `Validation-ABE` / `Validation-CBE` | 872 / 731 | Focused validation library, includes 110 splice-targeting guides |
| `edit-site` | 15,364 | Guide-level editing-window position. Used **only** to order rows before fitting the GMM, never as a plot axis |

Guide counts are after deduplication (see *Cleaning*, below).

All Z-score columns follow the pattern `{treatment}-{reference}-Z`. Each tab
also carries a Day-0 read count (`Day 0`, `Day0`, or `Day0-ABE`/`Day0-CBE`)
used by the trajectory sections to drop under-represented guides.

Each screen tab also carries one `_LFC` column per sequenced sample: the Day-0
library and three replicates of every condition. These are log2 normalized
read counts, not fold changes; the replicate correlations (§15) subtract the
Day-0 column from each replicate. Their names are not uniform across tabs, so
`config.REPLICATE_CONDITIONS` spells each one out.

### Reference data — workbooks in the root

`MAPK_Master_Analysis.ipynb` reads four spreadsheets and nothing else.
Everything it needs besides TableS1 is in three workbooks beside it:

| Workbook | Sheets | Contents |
|---|---|---|
| `TableS3-cBioPortal-Annotations.xlsx` | `Transcripts` + 22 | Patient mutation tables, one sheet per gene, in pathway order. The `Transcripts` sheet gives each gene's ENST accession, source file and mutation count |
| `TableS5-PocketDistances-Annotations.xlsx` | `Structures` + 18 | Minimum heavy-atom distance from the inhibitor to every residue, one sheet per structure. The `Structures` sheet gives each structure's gene, ligand, chains, condition and resolved sequence |
| `TableS4-DMS-Annotations.xlsx` | `DMS` | All three DMS datasets stacked as Gene / Variant / Score / Dataset |

Two cBioPortal exports were downloaded across a pair of transcripts and are
named for both (`BRAF_ENST00000646891_ENST00000288602`,
`KSR1_ENST00000644974_ENST00000319524`). The first accession is the one
recorded as canonical; both accessions are kept in the `All transcripts`
column. The transcript is in the filename only — it is not a column of the
export, so nothing is filtered by it.

### Where they came from — `Inputs/`

The raw files stay in place as provenance. `python -m code.build_inputs`
rebuilds all three workbooks from them; run it when a raw input changes.

- **`Pocket-Structures/`** — five co-crystals (7JVM, 6UT0, 5C9C, 7JUR, 6RQ4)
  and twelve AlphaFold models with the matching inhibitor aligned into the
  pocket, covering every paralog. A sixth co-crystal, 9O0R (a second
  KRAS/adagrasib structure), is measured into the workbook but used by no
  figure.
- **`Pocket-Distances/`** — one CSV per structure, written by the build step.
- **`cBioPortal/`** — per-gene patient mutation tables for all 22 genes.
- **`DMS-Data/`** — PTPN11 (Jiang, *Nat Commun* 2025), KRAS (integrated
  dataset, HCC827 G12D LFC), MAPK1/ERK2 (Brenan, *Cell Rep* 2016). The three
  arrive in three different shapes — a long table, a wide table and a
  position × amino-acid matrix — and `build_inputs.py` is the only place those
  shapes are understood.
- **`guide-edit-site.csv`** — retired. The editing-window position is now the
  `edit-site` sheet of TableS1, so the GMM's ordering key ships with the data
  it orders; the CSV is kept as provenance. Used **only** to order rows before
  fitting the GMM, never as a plot axis. See `errors.md` §1 for why this
  matters, and for what moving it did and did not change.

Consolidating them means a reviewer downloads three files rather than sixty,
and takes the eighteen-structure Biopython parse off the path of a run: the
distances are measured once, by the build step, not on every execution.

### Library design — `TableS6-LibraryDesign.xlsx`

Everything `MAPK_Library_Design.ipynb` reads, in seven sheets:

| Sheet | Contents |
|---|---|
| `BaseEditors` | The two editors and their design parameters — PAM, editing window, sgRNA length, edit type, intron buffer — with the number of guides each design run produced |
| `Transcripts` | The 22 target genes mapped to their MANE Select transcript and RefSeq accession |
| `SpG-ABE8e` / `SpG-BE3.9` | One design table per base editor, 22,621 guides each, as the design script emitted them |
| `BEhive` | Predicted editing efficiency for every designed guide, with the 50 bp context it was scored from |
| `FlashFry` | Off-target metrics for every scored guide, including the Hsu2013 specificity score the library keeps |
| `Exons` | The UCSC exon sequences BEhive reads a guide's genomic context out of |

Built by `python -m code.build_inputs` from `library_design_JW/inputs/`, which
stays in place as provenance. ClinVar's `variant_summary.txt` is deliberately
not in the workbook: it is 3.9 GB, it is read only when step 2 regenerates
designs, and the designs it annotated are in the workbook already.

xlsx stores a float64 to sixteen significant digits rather than seventeen, so
the BEhive and Hsu2013 scores agree with the raw score files to about 5e-16
relative rather than bit for bit. Every guide, ID, gene, annotation and count
is exact.

### Other figures — `TableS7-OtherFiguresData.xlsx`

One tidy tab per experiment plus two key tabs, read by
`MAPK_Other_Figures.ipynb`. Its own `README` tab lists every tab with its
contents and caveats. Nothing builds it: the reshaping — flattening 384-well
plates, melting Prism-style wide sheets, parsing FCS Express filenames — was
done once when the workbook was assembled, which is why the notebook holds
only assay-specific work.

| Tab | Assay |
|---|---|
| `CG_A549`, `CG_A375`, `CG_KRAS_Y4`, `CG_MEKi` | competitive growth |
| `CG_sgRNA_key`, `CG_drug_key` | display labels for the above |
| `CTG_AZ628_synergy`, `CTG_AZ628_BE_clone`, `CTG_clone_d4` | 384-well CellTiter-Glo |
| `BaF3_JW311`, `BaF3_JW296` | BaF3 IL3-independent growth |
| `DR_5node`, `DR_MEKi`, `Kinase_CRAF` | dose–response |
| `KRAS_DMS` | published DMS scores |

---

## Cleaning applied to every screen

1. Drop the Excel index column and blank spacer columns.
2. Drop **both** copies of any `(Gene, sgRNA_seq)` pair appearing twice — the
   duplicates carry conflicting annotations, so neither can be trusted. This
   removes 8 rows per GOF/LOF tab and 6 per MEKi tab.
3. Add editor-agnostic columns so no downstream figure branches on the editor:

   | column | ABE | CBE |
   |---|---|---|
   | `pos` | `AtoG_pos` | `CtoT_pos` |
   | `muttype` | `AtoG_muttype` | `CtoT_muttype` |
   | `mutations` | `AtoG_mutations` | `CtoT_mutations` |

Additional filters are applied only where the original analysis applied them,
principally the Day-0 read floor (>100) and control removal before clustering.

---

## Figures produced

1,074 files: 987 SVG, 86 CSV, 1 HTML.

The interactive notebook produces 246 HTML figures in `docs/figures/`, listed
in `docs/figures/manifest.json`. It covers every section below except §4, the
per-condition scatterplots, §6, GOF versus validation, and §15, the replicate
correlations, which are QC — all print-only. Its section numbers differ from
the print notebook's; the hyperactivation-versus-dropout hit counts (§16
below) are its §11 and the site's `hit-counts.html` page.

The GMM section carries the clustered heatmaps as well as the trajectory
projections: the full validation heatmap, one heatmap per trajectory branch,
and the MEKi heatmap, each with the gene bars the print figure has. Hovering a
cell gives the guide's gene, cluster and pseudotime.

The boxplot section is the one place the site carries every condition rather
than a combined panel: a boxplot summarises a distribution, so there is
nothing to overlay. All 64 print panels are on the site.

| § | Figures | Output directory | Replaces |
|---|---|---|---|
| 4 | 361 per-condition scatterplots: GOF (22 genes × 11 conditions), MEKi (7 × 18), LOF (20 × 1), LOF-ERK (MAPK1), plus enlarged MAPK1 panels | `01-Scatterplots/` | `260108-…-Scatterplots` |
| 5 | 51 all-conditions-overlaid scatterplots, colored by condition: GOF, MEKi, LOF | `02-Scatterplots-Combined/` | `260206-…-ScatterplotsCombined` |
| 6 | 2 hit-recovery barplots + 2 GOF-vs-validation correlation scatterplots, with legends | `03-GOF-vs-Validation/` | `260109-…-GOFvsValidation` |
| 7 | Co-crystal pocket analysis: 4 bar variants, 5 distance histograms, 5 boxplots, 20 pie charts, 5 distance tables | `04-Pocket-Hits-PDB/` | `260109-…-Pocket_Hits-PDB` |
| 8 | AlphaFold pocket analysis over 12 structures: 4 bars, 12 histograms, 12 boxplots, 48 pie charts, 8 family-pooled pies, 12 distance tables | `05-Pocket-Hits-AlphaFold/` | `260115-…-Pocket_Hits-AlphaFold` |
| 9 | 10 splice-guide validation heatmaps: ABE and CBE under two normalizations plus pooled, each drawn across the whole pathway and across ARAF/BRAF/CRAF alone, with colorbars | `06-Splice-Validation-Heatmaps/` | `260312-…-Heatmap-ValidationSplice` |
| 10 | Interactive Sankey of validated hits, inhibitor to gene | `07-Sankey/` | `260507-…-Sankey-HitsConnection-v2` |
| 11 | GMM trajectories for the validation screen (k=14) and MEKi screen (k=10): cluster and pseudotime scatters, per-cluster and per-branch panels, clustered heatmaps, legends | `08-GMM-Trajectory/` | `260607-…-PCA-Trajectory-v3` |
| 12 | LOF hyperactivation vs DMS: 3 lollipops, 10 quartile boxplots, 4 correlation scatterplots, 2 hit boxplots. Editor is marker shape, not colour; a guide's several edits are averaged. See `errors.md` §24 | `09-LOF-vs-DMS/` | `260622-…-Comparing-LOF-…-DMS` |
| 13 | 17 split lollipops (5 co-crystal + 12 AlphaFold) with pocket-distance panel and cBioPortal counts | `10-cBioPortal-Lollipops/` | `260727-…-Lollipop-cBioPortal` |
| 14 | 64 boxplots: 62 per-gene — GOF (11 conditions × 2 editors), MEKi (19 × 2), LOF (1 × 2) — plus the two Figure 1 controls-versus-essential panels, each bracketed with its p-value | `11-Boxplots/` | `260823-…-Boxplots` |
| 15 | 104 replicate correlation scatterplots (print-only QC): replicate 1 against replicates 2 and 3, as log2 fold change against Day 0, for every condition and editor of the GOF (6 conditions), LOF (2), MEKi (10), validation (6) and LOF-ERK (2) screens, plus two color legends (`category-legend`, the categories the screens contain, and `category-legend-full-palette`, all nine). Every guide on the sheet is drawn and each condition's axes span all three replicates. Colored by mutation type with `MUTTYPE_PAL`, defined in the notebook cell: Missense, Silent, No Mutation, Nonsense, Splice (acceptor and donor pooled), UTR, Intron, Essential, NT Control. The screened library was filtered at design to exclude nonsense, splice-site and intron-only guides, so those classes are empty in TableS1 apart from the validation library's 110 splice guides; counts per screen are in `00-Summaries/replicate-category-counts.csv` | `14-Replicate-Correlations/` | — |
| 16 | 2 hyperactivation-versus-dropout hit-count barplots, with legends: the LOF library alone, and with the ERK-focused LOF-ERK screen's MAPK1 hits added to the hyperactivation panel | `15-Hyperactivation-vs-Dropout/` | `260213-…-Comparing-LOF-ThermoMPNN` (Hits Barplot) |
| — | Quantitative summaries: hit recovery rates, Pearson correlations, replicate correlations, hit counts, pocket classification, cluster composition, DMS statistics | `00-Summaries/` | — |

Figures are SVG with live text (`svg.fonttype: none`), transparent background,
6 pt Arial, 0.5 pt spines, so they drop straight into Illustrator. Legends are
written as separate files for manual placement.

Re-running the notebook rewrites every file, and `Outputs/` is byte-comparable
between runs: `svg.hashsalt` is fixed in `code/figure_options.py`, the jitter
in the DMS panels is seeded, and the Sankey's plotly div id is pinned. Without
those three, every axis-bearing SVG, every jitter panel and the Sankey differed
on every run, and a real change could not be told from noise. Strip the
`<dc:date>` metadata line, which is a real timestamp, before diffing. See
`errors.md` §23.

---

## Reproduction check

Every section was checked against the numbers stored in the original
notebooks' outputs. All of the following match:

| Check | Result |
|---|---|
| Screen data rebuilt from TableS1 vs `Merged_LOF_data.csv` (31,270 rows, 13 numeric columns) | max abs diff 9.8e-14, 0 NaN mismatches, `pos`/`muttype`/`mutations` 100% identical |
| Pocket residue counts, all 17 structures | exact |
| Pocket hit classification (ABE/CBE × in/out/unresolved), all 17 structures | exact |
| GOF-vs-validation hit recovery rates, 12 values | exact |
| GOF-vs-validation Pearson correlations, 12 values | exact to 6 dp |
| DMS dataset means and standard deviations, 3 datasets | exact to 16 dp |
| Consolidated workbooks vs the raw inputs they replaced: cBioPortal counts (22 genes), distance tables (18 structures), DMS lookups (22,801 variants) | every frame and dict identical |
| All 82 summary and data CSVs, before and after the consolidation | byte-identical |
| Two consecutive full runs of `MAPK_Master_Analysis.ipynb`, all 961 files | byte-identical |
| Sankey on-target / upstream / downstream totals, 5 inhibitors | exact |
| Validation GMM trajectory | BIC 11533.0 vs 11532.96, PC1 49.3%, PC2 20.2%, all 14 cluster sizes identical |
| MEKi GMM trajectory | BIC 3586.4 vs 3586.39, PC1 52.0%, PC2 19.5% |

Domain shading differs by design from seven of the originals that drew it —
the revised boundaries are now used everywhere. See `errors.md` §2.

The two control boxes in the per-gene boxplots are grey rather than the
recycled gene colors the original drew; see `errors.md` §19.

The control panel is bracketed with a significance label, which the original
did not carry. See *Controls versus essential*, below.

---

## Scoring a guide against DMS

A guide can make several coding edits, so its DMS score has to be reduced to
one number. `config.DMS_AGGREGATE` selects how; it is `'mean'`, and
`dms.AGGREGATORS` also holds `'min'`, the previous behaviour, so reverting is a
one-word change.

This matters more than it looks: **585 of the 1,604 scored guides (36.5%)** make
more than one scorable edit, up to six. The mean strengthens both panels that
carry signal:

| Panel | n | r (min) | p (min) | r (mean) | p (mean) |
|---|---:|---:|---:|---:|---:|
| All genes | 1065 | 0.0968 | 1.6e-03 | 0.0889 | 3.7e-03 |
| PTPN11 | 842 | 0.0009 | 0.98 | −0.0247 | 0.47 |
| KRAS | 223 | 0.2627 | 7.2e-05 | 0.3042 | 3.7e-06 |
| ERK2 | 404 | 0.3710 | 1.3e-14 | 0.4546 | 5.4e-22 |

Silent edits are skipped and unmeasured variants score nothing, so a guide with
no scorable edit is `None` rather than 0 — "not measured" stays distinguishable
from "measured as zero". One consequence worth knowing: **every point in these
panels is missense**, but by construction rather than by an explicit filter.
Nothing tests `muttype`; missense-only falls out of skipping silent edits and
requiring a match in the published dataset.

The correlation p-values are `scipy.stats.pearsonr` defaults — the two-sided
test of H0: ρ = 0, equivalent to Student's t on n−2 df. Not a moderated t; there
is no variance shrinkage anywhere in this repository. The test assumes
independent observations, but the points are guides rather than variants (905
distinct mutation strings over 686 residues, ABE and CBE pooled), so n is
inflated and p is anti-conservative. See `errors.md` §24.

---

## Controls versus essential

The control panel makes one claim — the library separates a real depletion
phenotype from background — and each editor's non-targeting guides are tested
against its essential-splice-site guides to support it. The test is a
two-sided Mann-Whitney U: the essential guides are strongly left-skewed in
every screen and the two groups differ in size by roughly a factor of two, so
a rank-based test is the honest one. The label over each bracket follows the
usual convention (`****` p < 1e-4 down to `*` p < 0.05, otherwise `ns`).

Two panels are drawn, one per screen that has a Day-0 dropout column:

| Panel | ABE | CBE |
|---|---|---|
| GOF, `DMSO-Day0-Z` | p = 4.8e-06 (`****`) | p = 5.9e-03 (`**`) |
| LOF, `UT-Day0-Z` | p = 6.9e-10 (`****`) | p = 4.5e-10 (`****`) |

`00-Summaries/boxplot-control-pvalues.csv` reports the test for **every**
screen, editor and condition, not only the panels that are drawn — 64 rows,
42 of them significant at p < 0.05, with group sizes, medians, U and the exact
p-value. Three things in it are worth knowing:

- In the Day-0 comparisons the essential guides are clearly depleted relative
  to the non-targeting controls, which is what the panels are for.
- In the drug-versus-DMSO comparisons they often are not, and several are `ns`.
  That is expected: those columns are normalized to DMSO, which divides out
  the dropout the essential guides show. They are not a control on library
  quality and should not be read as one.
- The LOF screen makes that contrast cleanly on one set of guides. `Dox-UT-Z`,
  a hyperactivation readout, is `ns` in both editors; `UT-Day0-Z`, the dropout
  readout on the same guides, is the strongest result in the table.

`UT-Day0-Z` is deliberately not in `LOF_SCREEN_COLUMNS` — that list drives the
per-gene panels and the section 4 scatterplots, neither of which the original
notebooks drew for it. It reaches the summary table through
`analysis.control_pvalue_conditions()`, which unions a screen's conditions with
the column its control panel is drawn from, so a drawn bracket always has a row
behind it.

---

## The interactive site

`MAPK_Interactive_Analysis.ipynb` writes 246 interactive figures into
**`docs/figures/`** — a plot output folder entirely separate from `Outputs/`,
which holds the print SVGs — and then builds **`docs/index.html`**, the one
page that shows them.

The page is laid out like the lab's other screen data pages
([liaulab/2026_PRC2](https://github.com/liaulab/2026_PRC2)): a header with a
light/dark toggle, a sidebar listing each analysis with its figure count, and
the chosen analysis's figures as cards in a responsive grid. The ☰ button
retracts the sidebar so the figures get the whole window. Both choices are
remembered per browser. The address carries the analysis
(`index.html#boxplots`), so one can be linked to directly. **It opens by
double-clicking `docs/index.html`** — the figure list is embedded in the page
rather than fetched, so no server is needed.

**The site carries the combined-condition scatterplots, not the per-condition
ones.** One panel per gene with every condition on the same axes beats eleven
separate panels when the reader can click a condition in the legend to isolate
it, which is the thing the print figure can only approximate by shuffling the
draw order. The print notebook still produces all 396 per-condition panels for
the manuscript; they are simply not on the website. Web panels are drawn at
about twice print size, at exactly the print aspect ratio. They are split
across three sidebar entries — GOF, LOF and MEKi — one per screen, laid out
three panels to a row under one shared color key. The key is static; the
*Open* link on a panel shows it on its own with a legend that hides or
isolates a condition when clicked. Points are drawn at twice their scaled
print size (`SCATTER_WEB_POINT_SCALE` in the notebook), as are the lollipop
heads (`LOLLIPOP_WEB_POINT_SCALE`); the cBioPortal lollipops sit two to a
row, a gene's co-crystal panel beside its AlphaFold one.

The plots live inside `docs/` rather than beside `Outputs/` because GitHub
Pages only serves files underneath the folder it publishes from, and that can
only be the repository root, `/docs`, or a `gh-pages` branch. Anything the
pages link to therefore has to sit under `docs/`.

### Publishing to GitHub Pages

No build step: `docs/` is already the finished site, and `.nojekyll` is written
so GitHub serves the files as they are.

```bash
git init
git add -A                       # .gitignore keeps Outputs/ and the big inputs out
git commit -m "MAPK analysis and interactive site"
git remote add origin https://github.com/<owner>/<repo>.git
git push -u origin main
```

Then on GitHub: **Settings → Pages → Source: Deploy from a branch → branch
`main`, folder `/docs` → Save**. The site appears at
`https://<owner>.github.io/<repo>/` a minute or two later. Every later `git
push` republishes it.

Three things to know before the first push:

- **`TableS1-ScreenData.xlsx` is a symlink** into the shared Drive. Git commits
  the link, not the data, so it breaks for everyone else. Replace it with the
  real file (`cp -L`) before committing, or leave it out and document where the
  data lives.
- **Only `docs/` has to be published.** The published site is about 76 MB; the full
  working folder is around 470 MB, most of it `Outputs/` and the raw DMS
  inputs. `.gitignore` excludes those by default — drop the relevant lines if
  you want the whole thing on GitHub, but expect a slow first push. The three
  input workbooks are 2.1 MB together and are **not** ignored: without them the
  analysis will not run. `Inputs-DMS.xlsx` alone stands in for the 61 MB of raw
  DMS files.
- **Git and Google Drive do not mix well.** Drive's file streaming can corrupt
  or lock `.git`. Copy the folder somewhere local first and run git there.

If the repository is private, Pages needs a paid plan; a public repository
publishes for free.

What the interactive version adds over the print figures: hover any point for
its guide ID, mutation class and amino-acid edit; click legend entries to
isolate a condition or mutation type; drag to zoom; export any panel as SVG
from its toolbar.

Design notes:

- **One page, generated from the manifest.** `code/website.py` writes
  `index.html` from `docs/figures/manifest.json`; the sections and figures are
  not hand-listed, so a figure the notebook adds appears on the site without
  editing the generator. Only the sidebar order, labels and descriptions live
  in `website.SECTIONS`. Within an analysis, the manifest's groups (a gene, a
  structure, a screen) become headed blocks of cards.
- **Figures fill their card.** `interactive.save` writes every figure
  auto-sized instead of at a fixed pixel size, and records the size it was
  designed at in the manifest. The card takes those proportions, so a figure
  fills it exactly at any column width; a wide figure (a 22-gene boxplot, a
  lollipop) spans two columns or the row.
- **Shared legends.** Where every figure in a block carries the same legend,
  it is drawn once as a color-key bar above the block and those figures are
  loaded with `#nolegend`, which their own page script reads to drop the
  inline copy. Opened on its own (the *Open* link on each card) a figure keeps
  its legend. The scatterplot sections use the union of their panels'
  legends, since a gene with no hit in some condition does not list it.
  Blocks that mix figure types, or whose legend tells entries apart by marker
  shape rather than color, keep their inline legends.
- **Figures per row** is as many as fit by default, with wide figures
  spanning two columns or the row; a section can instead fix the count
  (`'columns'` in `website.SECTIONS`: three for the scatterplots, two for the
  lollipops), dropping to fewer only on a narrow window.
- **Figures load lazily and unload once scrolled well away**, so an analysis
  with sixty figures costs nothing to open or to scroll through. plotly.js is
  cached once across all of them.
- **No WebGL on the site.** be_scan draws interactive scatterplots with
  `Scattergl`, but a browser keeps only about sixteen WebGL contexts alive per
  page and each such plot takes two, so with a whole analysis on screen most
  panels kept their axes and lost their points. `interactive.save` rewrites
  those traces as SVG `Scatter`. The largest panels (MEKi, about 30,000
  points) are slower to pan than they were, and all of them draw.
- plotly.js is loaded from a CDN rather than embedded, which is the difference
  between ~40 MB and ~3.7 GB of figures.
- Figure cards stay white in dark mode: the plots inside them are drawn with
  black axes and text on a transparent background.
- Total site: about 76 MB across 246 figures, roughly half of it the 51
  gene panels, each carrying its gene's full guide set across every condition.

---

## Style conventions

`code/` follows `be_scan.figure_plot`'s conventions so the two read as one
codebase:

- Data is passed positionally; appearance lives in frozen option dataclasses
  (`AxisLabelOpts`, `BarStyleOpts`, `DomainOpts`, `LegendOpts`, `OutputOpts`
  and friends), each with an ALL-CAPS module-level default.
- `code/figure_options.py` defines the classes for the figure types this
  manuscript adds and re-exports be_scan's, so one import covers both.
- Frames go through `load_frame`, limits through `apply_axis_limits`, text
  through `arial_font6`, and saving through `finish_figure`, which honours
  `output.save` and `output.show`.
- Legends are written to their own files, keyed off `legend.path`.
- Every interactive function mirrors its static twin's signature with one
  extra argument, `scale`, exactly as be_scan's own interactive functions do.
  Swapping `charts.stacked_bar_chart` for `interactive.stacked_bar_chart`
  changes nothing else at the call site.

be_scan's own figures are used directly wherever they fit, static and
interactive: `scatterplot_figure`, `correlation_scatterplot_figure`,
`boxplot_figure`, `jitterbox_kdeplot_figure`, `lollipop_figure` and their
`interactive_*` counterparts. Only figure types be_scan does not provide are
implemented here — and where the gap is a single feature rather than a whole
figure, the be_scan version is wrapped rather than reimplemented:
`boxplot.control_boxplot_figure` calls `boxplot_figure` with saving suppressed,
adds the bracket, then saves. Every per-gene boxplot still goes through
be_scan untouched.

Which test to run and how to render its p-value are analysis decisions, so
they live in `analysis.py` and `config.py`; `boxplot.py` only knows where to
put the bar, and takes the finished labels as data. The interactive twin,
`interactive.add_pvalue_brackets`, takes the identical `comparisons` list, so
the web panel and the print panel cannot disagree.

---

## Where the shared variables live

Everything that was copy-pasted across the eleven notebooks is now defined once
in `code/config.py`. Change it there and every dependent figure follows.

| What | Name |
|---|---|
| Gene order and colors | `GENES`, `GENE_COLORS`, `COLOR_MAP` |
| Protein lengths | `XMAX_DICT` |
| Domain boundaries | `DOMAINS_LIST` |
| Mutation-type palette | `MUT_PAL` |
| Condition lists | `GOF_SCREEN_COLUMNS`, `MEKI_SCREEN_COLUMNS`, `LOF_SCREEN_COLUMNS`, `VALID_*_SCREEN_COLUMNS` |
| Hit cutoffs | `GOF_HIT_CUTOFF`, `VALID_HIT_CUTOFF`, `POCKET_DISTANCE_CUTOFF` |
| Per-gene axis ranges | `SCATTER_RANGES_*`, `COMBINED_RANGES_*`, `LOLLIPOP_*_SCORES` |
| Structures | `PDB_STRUCTURES`, `AF_STRUCTURES`, `*_PARALOGS` |
| Trajectory settings | `TRAJECTORY_VALID_*`, `TRAJECTORY_MEKI_*` |
| Boxplot genes, limits and palettes | `BOXPLOT_*` |
| DMS genes, files and per-guide aggregation | `DMS_GENES`, `DMS_SCORE_COLUMNS`, `DMS_AGGREGATE` |
| Control test and significance labels | `BOXPLOT_CONTROL_TEST`, `BOXPLOT_CONTROL_PAIRS`, `PVALUE_STARS` |
| Splice heatmap gene sets and sizes | `SPLICE_HEATMAP_*` |
| Input workbooks | `CBIOPORTAL_XLSX`, `POCKET_DISTANCES_XLSX`, `DMS_XLSX` |
| Output paths | `OUT_*` |
