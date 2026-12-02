<p align="center">
  <img src="assets/banner.png" alt="GoNebula" width="640">
</p>

<p align="center">
  <b>GO over-representation analysis of gene lists against a custom background, for any species.</b><br>
  One YAML file describes the experiment; GoNebula does the rest: annotation propagation, enrichment,
  redundancy reduction, sensitivity analysis, Excel reports, dotplots and cross-group heatmaps.
</p>

---

## Why GoNebula

- **Any organism.** Works from a plain gene-to-GO table (e.g. eggNOG-mapper, InterProScan, Blast2GO,
  BioMart export). No OrgDb package needed, including for semantic similarity.
- **Any design.** Groups (tissues, time points, genotypes...) each with their own background; gene lists
  from long tables, Excel sheets, wide tables or plain text; optional Up / Down / All split.
  Nothing is hard-coded.
- **The right universe.** The background is the set of genes you could detect (e.g. genes kept for the DE
  test), restricted to annotated genes, not the whole genome.
- **Readable results.** Redundant terms are clustered (rrvgo algorithm) and one representative per
  cluster is highlighted in tables and plots.
- **Robustness check.** Optional topGO `weight01` run on the same lists, merged term by term.
- **Reproducible.** Config and session info are saved with every run; outputs are deterministic.

## Quick start

```bash
git clone https://github.com/BenoitBe/GoNebula.git && cd GoNebula
Rscript install.R                     # R >= 4.3, Bioconductor
Rscript gonebula.R example/config.yaml
```

The example uses a small synthetic data set (two tissues, planted *response to heat* and
*photosynthesis* signals) and runs in about one minute. Results go to `example/results/`.

For your own data, copy [`config/template.yaml`](config/template.yaml), edit the paths, and run:

```bash
Rscript gonebula.R my_config.yaml                 # all groups + comparison
Rscript gonebula.R my_config.yaml --groups=leaf   # a subset
Rscript gonebula.R my_config.yaml --no-compare
```

## Inputs

| Input | Format |
|---|---|
| **gene2GO** | tab-separated (comma for `.csv`). *Wide* `gene<TAB>GO:1,GO:2` or *long* `gene<TAB>GO:1`, auto-detected. Direct annotations are enough. |
| **Background** (one per group) | `.xlsx`, `.csv`, `.tsv` or `.txt`; column chosen with `gene_col` (first column by default). |
| **Gene lists** | see list types below. |
| **Labels** (optional) | any two-column table (ID, label): orthologs, symbols... shown as `ID(label)` in the outputs. |

List types (`lists:` entries, shared by all groups or defined per group):

| `type` | Layout | Lists produced |
|---|---|---|
| `table` | long table, one row per gene | one per value of `list_col`; split into Up / Down / All if `direction_col` is set |
| `sheets` | Excel workbook | one per sheet |
| `columns` | wide table | one per column |
| `file` | one ID per line (or a table + `gene_col`) | one list, named by `name` |

Paths are relative to the config file, accept globs (`*`) and the `{group}` placeholder, so one list
definition can serve every group:

```yaml
id_strip_regex: '\.[0-9]+$'          # Gene0001.1 -> Gene0001, applied to every input
annotation:
  gene2go: data/gene2go.tsv
groups:
  - {name: leaf, background: {file: "data/background_{group}.csv", gene_col: gene_id}}
  - {name: root, background: {file: "data/background_{group}.csv", gene_col: gene_id}}
lists:
  - {family: Heat, type: table, file: "data/DEGs_{group}.csv",
     gene_col: gene_id, list_col: condition, direction_col: regulation}
  - {family: Patterns, type: sheets, file: "data/patterns_{group}.xlsx", gene_col: gene_id}
```

All parameters and their defaults are documented in [`config/template.yaml`](config/template.yaml).

## Method

| Step | Default |
|---|---|
| Annotation | GO ids absent from GO.db (obsolete) dropped; annotations propagated to all ancestors (true-path rule) |
| Universe | background genes with at least one GO term; per ontology, those annotated in that ontology |
| Test | one-sided hypergeometric test (model of `clusterProfiler::enricher`), BP / MF / CC separately |
| Term size | 10 to 500 annotated universe genes |
| Multiple testing | Benjamini-Hochberg, FDR < 0.05 |
| Lists | Up and Down tested separately (All = union, complementary); lists with < 10 annotated genes not tested |
| Redundancy | rrvgo algorithm: semantic similarity (`Rel`, information content from *your* annotation via GOSemSim), complete-linkage clustering cut at 0.7; representative = lowest FDR in its cluster |
| Sensitivity | topGO `weight01` + Fisher, `nodeSize` 10 (optional) |

Each Excel workbook has a `README` sheet that states these settings and the package versions, so it can
travel on its own.

## Outputs

```
<output_dir>/
├── <group>/
│   ├── GO_<group>_<family>.xlsx          README, QC_lists, one sheet per list (significant terms)
│   ├── Dotplot_<group>_<family>_<dir>.png/.pdf
│   ├── GO_<group>_all_tested_terms_long.csv   every tested term, for re-analysis
│   ├── GO_<group>_topGO_all_terms_long.csv    if topGO is enabled
│   ├── GO_<group>_QC_lists.csv           list sizes, annotation coverage, tested or skipped
│   └── GO_<group>_summary.csv            significant / representative terms per list x ontology
├── cross_group/
│   ├── GO_cross_group_shared_terms.xlsx  terms significant in >= 2 groups for the same list
│   └── Heatmap_shared_<family>_<ont>.png/.pdf
├── gonebula_config_used.yaml
└── session_info.txt
```

Main columns: `GeneRatio` (k/n), `BgRatio` (M/N), `FoldEnrichment`, `pvalue`, `p.adjust`, `cluster`,
`is_representative`, `parent` / `parent_term` (cluster representative), `topGO_p`, `Genes`.

## Validation

The hypergeometric test is implemented directly (no clusterProfiler dependency), following the
`clusterProfiler::enricher` model. On a real data set (*Brassica napus*, 4 tissues, ~30 lists each,
~78,000 annotated genes) GoNebula reproduces clusterProfiler 4.10.0 / topGO 2.54.0 results exactly:
same tested terms, same p-values and FDR, same significant and representative terms.

Unit tests and an end-to-end test on the example data:

```bash
Rscript tests/testthat.R
```

## Requirements

R >= 4.3 with `yaml`, `openxlsx`, `ggplot2` (CRAN) and `GO.db`, `AnnotationDbi`, `GOSemSim`, `topGO`
(Bioconductor; `topGO` only for the sensitivity analysis). `install.R` installs them. Validated with
R 4.3, Bioconductor 3.18 (GO.db 3.18.0, GOSemSim 2.28, topGO 2.54.0). To pin your environment, run
`Rscript -e 'renv::init(bioconductor = "3.18")'` once, then commit `renv.lock`.

Results depend on the GO release (GO.db version): report it, it is written in every output.

## Roadmap

- Python port (goatools / scipy / pandas) reading the same YAML config.
- Gene set enrichment (GSEA) from ranked lists.

## Citation

If you use GoNebula, please cite the repository and the methods it builds on: the hypergeometric model
of clusterProfiler (Wu et al. 2021, *The Innovation*), GOSemSim (Yu 2020, *Methods Mol Biol*), rrvgo
(Sayols 2023, *microPublication Biology*) and topGO (Alexa & Rahnenführer).

## License

[MIT](LICENSE)
