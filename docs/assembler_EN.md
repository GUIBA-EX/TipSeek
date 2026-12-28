# 2. Assembler

[中文版本](assembler_ZH.md) · [project overview](../README.md) · [command-line guide](../manual/EN_US/command_line.md) · [Quick start](en/workflows/uce.md)

Assembly turns recruited locus reads into contigs. Choose the workflow by biological target, not by sequencer or library label.

See the [integrated schematic](assets/tipseek-vs-geneminer2-innovations.png) for the relationship to GeneMiner2 and the exon, UCE, and mito/population additions. This chapter covers the assembly boundary for gene, exon, and UCE; mitochondrial and population workflows have dedicated guides.

| Mode | Appropriate target | Result |
|---|---|---|
| `gene` (default) | Nuclear gene families and other reference-guided markers | Per-sample candidate contigs and cohort family summaries |
| `exon` | Gene families requiring exon/intron structure | Gene candidates plus validated CDS, exons, introns, and supercontigs |
| `uce` | UCEs from genome-skimming or target-capture data | UCE cores plus read-supported flanks |

Use `cli/tipseek uce -f samples.tsv -r probes -o out` to extract UCEs and flanks. This runs `filter assemble --assembly-mode uce`. To also combine loci and build a tree, use `--assembly-mode uce` without stage names.

The three modes share an evidence-first principle, but they are not presets of one algorithm. `gene` and `exon` use the GeneMiner2-derived candidate-assembly core, with structural annotation added only in `exon`; default `uce` uses dedicated fused recruitment, UCE graph assembly, and reversible rescue.

## Gene assembly

The gene assembler extends the highest-weight edge first and keeps alternatives for bounded backtracking. It retains up to three candidates per side before combining and scoring them. `gene` builds family summaries from those candidates; `exon` derives proteins from coding nucleotide baits by default, then adds miniprot annotation and structural validation. External `.faa` references are optional. Use `--reuse-reference-cache` to reuse the validated reference k-mer cache. Candidate resolution is documented in the [gene workflow guide](gene_EN.md); exon-model QC and N-padding are documented in the [exon annotation guide](exon_EN.md).

During graph construction, each read contributes at most one count to each destination k-mer. The assembler merges incoming edges from both orientations and records the first read that contributed each node. It breaks seed ties by first read and then by numeric k-mer value, preserving the original order. When tracing is enabled, it reconstructs the full node ranks before depth filtering. Loci whose read count or directed edge bound reaches the 32-bit limit use the original sorted-edge path with native-width ranks. Each sample still uses one assembly process.

Set `TIPSEEK_ASSEMBLER_PROFILE=1` to print cumulative stage times in seconds. The traversal time excludes support scoring. For optional profile-guided builds, see the [assembler training guide](development/pgo.md#gene-and-exon-assembly).

## UCE read routes: `ucefilter` and main + re

The default UCE route is:

```text
raw paired FASTQ → ucefilter → filtered/ → uce-rust → contig
```

`ucefilter` is the UCE-specific fused read stage. In one scan of the original FASTQ it performs broad recruitment, complete paired-fragment retention, orientation and maximum-exact-match evidence, and per-locus depth/position selection. It therefore replaces the generic `MainFilter → filtered_pe/ → refilter → filtered/` (**main + re**) route for default UCE. Use `filter assemble`; a separate `refilter` stage is neither needed nor valid afterwards.

Only `--legacy-uce-filter` restores the main + re compatibility route, chiefly for historical comparison or diagnosis. There `filtered_pe/` is broad recruitment and `filtered/` is the assembly input. Default `ucefilter` writes `filtered/` directly and does not create `filtered_pe/`.

UCE mode enables one rescue round by default after primary assembly has accepted contigs; `--no-uce-rescue-reads` disables it and `--uce-rescue-rounds 2` requests the second round. Rescue borrows the core baiting-and-iterative-mapping idea from MITObim and uses a fixed k=21. Round 1 recruits with original references plus accepted contigs; round 2 uses terminal windows only for loci still growing. The previous contig must remain intact, and each added side independently requires at least 30 bp, 85% breadth, a maximum 30-bp gap, two independent fragments, and one fragment bridging the frozen-core boundary; unsupported sides or loci revert individually. Before a round is finally accepted, its pre- and post-rescue sequences are also compared. A newly introduced exact inverted repeat of at least 150 bp restores that locus from the round backup with status `reverted_inverted_repeat`; `--uce-rescue-inverted-repeat-min-bp 0` disables this guard. The experimental `--uce-rescue-reverse-reuse-reference-scale` changes only the reference bonus for a node whose reverse complement is already present in either assembly arm; its default `1.0` disables scaling and never changes read depth. Rescue is constrained extension of a primary result, never reference gap filling.

## UCE selection, assembly, and QC

UCE mode uses the fused Rust `ucefilter` by default. Rolling-k-mer recruitment, run-k orientation verification, maximum-exact-match evidence, and adaptive per-locus selection are completed during one scan of the original reads, followed by direct output to `filtered/`. Weak evidence is first removed with the existing dynamic exact-match threshold. Reservoir reduction is bypassed when a locus has fewer than 512 candidates, estimated depth at most 160x, or exact seeds spanning fewer than 48 of 64 reference bins. A saturated locus retains at least 60% of its eligible core with reference-position diversity. Reads crossing bait or contig edges are stratified by overhang length so that a small set at each length preserves the overlap ladder from core to flank. It creates neither GM2 nor per-locus duplicated candidate FASTQ; each complete PE fragment is stored once and selected atomically. TipSeek follows the original GeneMiner2 resource-budget scheduler: `-p` is shared between ready filter, refilter, and assembly jobs; completed samples immediately enter the next stage queue. With `-p 1`, stages run serially. With larger values, assembly/refilter jobs receive a bounded 2--6-thread share and each recruitment job reserves 1--2 budget threads. The fragment-bank limit is internal and automatic: it uses the lower of Linux `MemAvailable` and the process cgroup's unused memory, reserves half for the system and other workflow buffers, divides the remainder across possible concurrent UCEFilter jobs, and caps each sample at 4 GiB. It falls back to 512 MiB when memory accounting is unavailable. The `backbone` strategy makes one bounded look-ahead decision at each bubble, commits the winning branch, and does not backtrack. See "UCE read routes" above for `--uce-rescue-reads`.

CPU parallelism defaults to `-p auto`: TipSeek counts physical cores allowed by affinity/cpuset, then applies cgroup or scheduler limits; an explicit integer overrides detection. The scheduler keeps the original 1--2-unit recruitment reservation separate from UCEFilter's supported single compute worker.

`--uce-alignment-shadow` is an opt-in evidence mode. After adaptive selection it deterministically samples at most 64 fragments per locus, locates a reference window with maximum-exact-match seeds, and runs local affine-gap alignment. Raw per-mate evidence and per-locus summaries are written to `alignment_shadow.tsv` and `alignment_shadow_summary.tsv`. Initial bait, whole-contig rescue, and terminal rescue evidence are preserved by round. Short-bait terminals are design boundaries; only assembly-contig terminals are suitable for extension assessment.

Inspect `uce_assembly_summary.csv`, `uce_rescue_summary.csv`, `uce_rescue_rounds.csv`, `contigs_all_low/`, and downstream alignments; per-side length, breadth, gap, fragment, and bridge evidence is retained in the round audit. Important guardrails include unique-read density, supported breadth, largest unsupported gap, k-mer depth CV, and max/median depth ratio. Use `--uce-path-strategy search` only for sensitivity comparison with legacy branch enumeration.

File definitions are in the [output guide](../manual/EN_US/output.md); options are in the [command-line guide](../manual/EN_US/command_line.md).
