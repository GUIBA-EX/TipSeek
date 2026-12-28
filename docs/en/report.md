# Offline HTML report

[中文](../zh/report.md) · [Workflows](index.md)

Use the root of one completed analysis or standalone SCO run. Open the new HTML file in a modern browser with JavaScript enabled. It includes the data, styles and charts. No server, Python or external assets are required.

```bash
bash examples/01_UCE/run.sh demo
cli/tipseek report -i demo/uce -o uce.html
```

For a completed Exon run or its separate [SCO](workflows/sco.md) replay, use `-i exon_out` or `-i sco_standard` respectively. Choose a new filename in an existing directory. TipSeek refuses to overwrite files and rejects a non-success state in `workflow_status.tsv`. Without that file, confirm that analysis finished before generating a report.

## Read the charts

- UCE recovery divides total accepted loci by the sum of reference targets across samples. Left and right overview values are medians of available sample medians. Use `--flank-stats` during extraction to see individual sides and length thresholds.
- Gene reports the fraction of families with a single candidate. This alone does not establish orthology.
- Exon groups models by sample. The completion rate uses selected models as the denominator. The Exon SCO tab summarizes the projection from that run. Open a separate replay directory to see Standard or Sensitive results.
- SCO divides the sum of observed bases by the sum of reference lengths. Missing and conflicting positions are reported separately. This is a length-weighted fraction, not the percentage of complete families.
- Rate charts exclude zero denominators. Bins include the lower bound and exclude the upper bound, except the final bin includes 100%. A dash indicates an unavailable value.
- Other tabs summarize available mitochondrial status, marker hits, ITS2 source calls, RAD joint status, population mapping and repeat signal. With `--workflow-profile`, stage times and peak RSS appear when their tables exist. Stage times can overlap. Process and sampled tree RSS measure different scopes.

Search and sorting affect the table only. Print or save the current tab and visible table page as PDF through the browser. Share the HTML to retain all searchable records. Reports embed sample identifiers, the input directory name and selected summary fields. Review these before sharing. Large tables can produce large files.

## Compare samples

A run with multiple samples and locus-level records shows a heatmap. Rows are samples and columns are loci. Bars above the matrix show the fraction of selected samples passing at each locus. Bars at right show the fraction of retained loci passing per sample. Unrecorded cells never count as passes. Gray indicates an unavailable value. A measured zero uses the bottom of the numeric scale. The matrix covers only listed loci, which may be fewer than the reference targets. Duplicate sample–locus keys disable the affected matrix.

| Tab | Pass rule and source |
|---|---|
| UCE | Accepted in each sample's `uce_assembly_summary.csv`. Switch to contig length or read count |
| Flanks | Both sides measured and positive. Choose left, right or shorter side in reference orientation |
| Gene | One or more classified candidates in `gene/samples/*/family_calls.tsv`. Uncertain and absent calls remain distinct |
| Exon | Selected model with measurable protein coverage in `gene_models.tsv`. The highest selected coverage wins within a family, with the first row breaking ties. All metrics use that same model |
| SCO and Exon SCO | Positive reference length, at least one observed nucleotide and all cutoffs met |
| RAD, Profile and TE | Respectively, both arms recovered, positive hit count or positive RPM |

- Search samples or loci, change ordering and cell size, and use the sliders to pan. Click for cell details. Drag to restrict the matrix and recalculate denominators. **Clear selection** removes that restriction. Expand **Sample ranking** for counts or **Sample distributions** for numerical box plots with minimum and maximum whiskers.
- **Shared loci** shows the Jaccard similarity of passing sets on jointly scored loci. It divides intersection size by union size, with NA for an empty union. Compare samples with the same target panel. This measures recovery patterns, not relatedness.
- **Matrix TSV** exports the complete filtered metric or similarity matrix. **Loci TSV** exports retained loci and counts. **PNG** captures the visible heatmap. Text fields beginning with spreadsheet formula characters receive a leading apostrophe.
- **Flank retention** uses records with both sides measured. Choose one sample or pool samples over thresholds from 0 to 500 bp. Count individual sides or sample–locus pairs with either or both sides meeting each threshold.

## Explore and compare SCO runs

**Matrix explorer** also works with multiple families in one sample. It starts with all listed families. Tightening the observed fraction, observed length or conflict cutoff requires at least one passing sample per retained family. The minimum occupancy filter applies next. Both fractions use reference length. Totals and matrix exports include all measurements at retained loci for selected samples, including cells below threshold. Filters leave the overview, record table and input files unchanged.

Use Standard as the primary run and attach a Sensitive comparison.

```bash
cli/tipseek report -i sco_standard --compare sco_sensitive -o comparison.html
```

Both directories require their respective mode manifests. Use the same panel. TipSeek matches sample, family, protein reference ID and positive reference length. It does not compare reference sequence content. The comparison summarizes all matched pairs independently of filters and reports excluded counts. **Paired TSV** gives Sensitive minus Standard observed nucleotides per pair. Longer recovery alone does not establish higher accuracy.
