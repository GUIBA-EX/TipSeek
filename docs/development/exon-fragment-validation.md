# Exon fragment validation

The local v1.6.11 build was checked on Linux x86-64. The baseline was the same working branch immediately before independent fragment recovery, including long-intron scaffold output.

## Reproducible checks

Run from the repository root with the two annotation backends available on PATH.

```sh
cargo test --workspace --locked
cargo run --locked -p xtask -- build
python3 scripts/validate_exon_fragments.py --backend miniprot
python3 scripts/validate_exon_fragments.py --backend exonerate-rs
```

Each backend reproduced all six expected SCO sequences. A 390 bp synthetic coding target contained a 30 bp middle fragment separated from its neighbours by 120,000 and 120,001 unknown bases. Miniprot recovered 360 called bases before the change and 390 after. Exonerate-rs recovered 180 and 390. Removing the middle fragment left 30 Ns in both outputs. Other controls covered a short isolated hit, three contigs, an unrelated candidate and a repeated peptide. These fixtures test extraction from existing candidates, not raw-read recruitment.

Additional tests cover strand orientation, offset reading frames, conflicting bases, overlapping placements, rejected stops, low complexity, unchanged original calls during local supplementation, gapped protein input and cohort replay.

## HX50 paired comparison

The reference panel contained 7,006 families. Both backends had saved candidates and cached annotation inputs for 6,935. The comparison reused the same sample contigs, saved alignments and fixed protein backbone per family on both sides. It ran `gene_workflow recover-sco` with 12 workers. No read recruitment, assembly or alignment was repeated for this comparison. The other 71 families had no paired result.

| Metric | Miniprot before | Miniprot after | exonerate-rs before | exonerate-rs after |
|---|---:|---:|---:|---:|
| Called bases | 8,076,968 | 8,323,286 | 8,185,916 | 8,371,587 |
| Families with any called base | 6,784 | 6,837 | 6,827 | 6,860 |
| At least 50% called | 4,424 | 4,596 | 4,523 | 4,652 |
| At least 80% called | 1,643 | 1,716 | 1,663 | 1,741 |
| No Ns | 8 | 8 | 4 | 4 |

All 4,703 Miniprot and 3,321 exonerate-rs supplementary fragments were checked against the source candidate DNA and strand. Local evidence contributed 246,218 and 185,163 called bases. Repeated-peptide exclusion also changed which model evidence remained. The net gains were 246,318 and 185,671 bases. Six and five families respectively lost coverage. The update masked 232 and 196 previously called bases. No called nucleotide changed directly to a different nucleotide.

Of positions newly called by both backends, 146,830 agreed and one differed. New calls compared with existing calls from the other backend agreed at 70,936 of 71,702 positions for Miniprot and 37,412 of 37,478 positions for exonerate-rs. Both methods share the same candidates and local search. Agreement measures consistency and cannot establish orthology, splice accuracy or physical linkage. The coverage figures describe one sample and do not measure accuracy.

## HX50 comparison after adding overlap and gap recovery

This second comparison starts from the **after** columns above. It uses the same two sets of cached alignments and the same family-specific protein coordinates. All 7,006 families contribute to the family-level rates, including 71 without candidate DNA. Counts of called bases exclude Ns.

| Metric | Miniprot before | Miniprot after | exonerate-rs before | exonerate-rs after |
|---|---:|---:|---:|---:|
| Called bases | 8,323,286 | 8,332,452 | 8,371,587 | 8,379,701 |
| Families with any called base | 6,837 | 6,837 | 6,860 | 6,860 |
| At least 50% called | 4,596 | 4,602 | 4,652 | 4,658 |
| At least 80% called | 1,716 | 1,722 | 1,741 | 1,748 |
| At least 95% called | 391 | 394 | 372 | 373 |
| No Ns | 8 | 8 | 4 | 4 |
| Median seconds | 26.50 | 26.48 | 28.28 | 28.29 |
| Median maximum RSS (MiB) | 1,090 | 1,115 | 1,172 | 1,149 |

Each configuration ran three times with 12 threads on an AMD Ryzen 9 9950X. GNU time measured the complete `recover-sco` invocation, including output. Recruitment, assembly and backend annotation were cached. The three repetitions gave identical sequences, mask intervals, fragment files and recovery summaries. The difference in elapsed time was smaller than the run-to-run variation. Isolated single-thread six-frame search on 1,415,392 candidates took 6.302 s before and 4.328 s after (medians of three). All 1,763,663 raw hit coordinates and strands matched.

Overlap recovery added 9,099 and 8,110 called bases. Short gaps added 67 and 4. Neither backend changed or lost previously called bases. Conflicts at previously missing positions left 59 and 22 additional positions masked. Of new calls with a pre-existing call from the other backend, 4,093 of 4,118 and 4,027 of 4,037 agreed. The 35 discrepancies involve 16 families. Both backends agreed at all 3,891 positions newly called by both. Across jointly called positions, agreement was 8,088,418 of 8,092,436 before and 8,100,429 of 8,104,482 after.

Each new base was covered by a candidate-derived 31-mer found at least three times across the cleaned HX50 reads, counting either strand. The reads came from the same sample used to build candidates. Exact matches do not establish locus identity. In a separate local recovery test, we masked one 1–9 codon interval in each of 6,771 families with consistent calls and flanking codons. The previous search restored none of the 101,226 masked bases. The updated search restored 47,459, all matching the withheld sequence. This test kept candidate DNA available and omitted the model source-exclusion list. It measures reconstruction of selected known intervals, without an independent truth genome.

## HX50 candidate overlaps and reference projection

The P0 overlap and short-gap build above served as the baseline. We replayed each backend with the same cached models, candidates and fixed family references. Counts at 80% use all 7,006 families, including 71 without candidates. N represents missing or conflicting evidence.

| Backend | Change | Additional bases | Families improved | At least 80% called | New disagreements with other baseline |
|---|---|---:|---:|---:|---:|
| Miniprot | P0 | 0 | 0 | 1,722 | 0 |
| Miniprot | Joint only | 5,366 | 356 | 1,729 | 47 |
| Miniprot | Projection only | 667 | 46 | 1,723 | 0 |
| Miniprot | Both | 6,033 | 398 | 1,730 | 47 |
| exonerate-rs | P0 | 0 | 0 | 1,748 | 0 |
| exonerate-rs | Joint only | 6,206 | 224 | 1,754 | 1 |
| exonerate-rs | Projection only | 732 | 52 | 1,749 | 0 |
| exonerate-rs | Both | 6,938 | 272 | 1,755 | 1 |

All P0 calls were retained. New calls compared with the other backend's existing calls agreed at 3,132 of 3,179 positions for Miniprot and 4,256 of 4,257 for exonerate-rs. Jointly called sites agreed at 8,100,429 of 8,104,482 positions before and 8,110,267 of 8,114,368 after. Disagreement increased by 48 positions across 16 families. Agreement measures consistency on shared data. No independent HX50 truth assembly was available.

Synthetic controls used the first uninterrupted 20-codon sequence shared by both P0 outputs in each of 6,693 eligible families. We split the known sequence across candidates with a seven-codon overlap and separately introduced three adjacent substitutions in a second reference. The new code reconstructed the full target in 6,047 and 6,475 cases respectively. P0 completed none of these deliberately selected cases. Every added base matched the known input. Missing and duplicate overlap controls gained no calls. These tests isolate the two recovery rules and cannot estimate genome-wide orthology or splice accuracy.

## P1 multi-reference recovery, short coding intervals and divergence

The baseline includes joint recovery and the pairwise projection bridge. On the same 7,006-family HX50 panel, the baseline sequences, fragment tables and masks reproduced the preceding run. The new passes left all previously called bases unchanged. Results use the same reference per family in both backends.

| Backend | Multi-reference nt | Short fragment nt | Improved families | Any calls before → after | ≥80% before → after |
|---|---:|---:|---:|---:|---:|
| Miniprot | 2,913 | 6,320 | 690 | 6,837 → 6,841 | 1,730 → 1,737 |
| exonerate-rs | 2,908 | 4,073 | 627 | 6,860 → 6,865 | 1,755 → 1,756 |

We used HX50 to refine the filter. Requiring matching sample codons on both sides of a missing interval reduced newly discordant multi-reference calls from 405 to 3. Short fragments contributed another 51 differences. Across the two backends agreement changed from 8,110,267 / 8,114,368 to 8,120,060 / 8,124,215. This is an internal consistency check on the development sample.

The screen flagged candidate divergence in 947 and 1,184 families respectively, including 759 in common. Only two of the 16 families with discrepancies in the preceding comparison received a flag in either backend. None of the preceding 48 discrepancies coincided with a flagged amino acid difference. These candidate-pair flags do not adjudicate individual calls.

Among 6,693 synthetic controls derived from HX50, 5,889 recovered the intended multi-reference codon and 6,068 recovered a short fragment. All added bases matched the input. No calls were added when the third supporting row or the splice dinucleotides were removed. The candidate screen flagged four introduced amino acid substitutions in all 6,693 pairs and flagged no single-substitution controls. These targeted tests do not estimate paralogue detection sensitivity on naturally occurring data.

## P2 read rescue on HX50

We replayed the same cached candidates with P1 and P2. The panel contained 7,006 families and 14,280,132 reference nucleotides. For the 71 families without cached candidates, we assigned P1 zero called bases and gave P2 the corresponding nucleotide references. Both backends recovered 39 nt in one of these 71 families. All previously called bases were unchanged. The rescue pass searched pre-assembly family pools, which contained 2,718,354 read-pair assignments across 6,986 families.

| Backend | Added nt by local assembly | Added nt from short-only paths | Improved families | With calls, P1 → P2 | ≥80% called, P1 → P2 | Wall s, P1 → P2 | Peak RSS MiB, P1 → P2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| miniprot | 76,419 | 12,480 | 2,311 | 6,841 → 6,847 | 1,737 → 1,776 | 29.12 → 31.77 | 1,118.8 → 1,139.7 |
| exonerate-rs | 94,836 | 10,857 | 2,315 | 6,865 → 6,868 | 1,756 → 1,812 | 30.03 → 32.60 | 1,190.0 → 1,207.7 |

Time and peak RSS are medians of three serial recover-sco runs per configuration on a Ryzen 9 9950X with 12 threads. They exclude initial filtering, assembly, annotation and subsequent validation. Each configuration reproduced its output files byte for byte across runs.

Of the new calls covered by the other backend in P1, 20,573 / 20,906 and 39,687 / 39,796 agreed, respectively. Across all jointly called sites, agreement changed from 8,120,060 / 8,124,215 to 8,244,952 / 8,249,549. The 442 additional differences involved 141 families. Each had at least three occurrences of the selected 18-mer in the same cleaned library. This evidence cannot resolve copy identity.

In a separate masking test we hid one 6–15 codon interval in each of 6,800 families with a suitable stretch of P1 agreement. Rescue restored 146,631 / 214,131 masked bases, of which 146,625 matched the original calls. These controls reuse the sample and reference. Agreement in previously resolved regions does not establish accuracy in natural gaps or calibrate the candidate scores.

## P3-A and P3-B on HX50

We compared P2, grouping and path selection with read validation (p3a), and the full mode including adaptive and substitution-tolerant recruitment (p3). All configurations used the same 7,006 families and 14,280,132 reference positions. The timing covers cached recovery with 12 threads. Values below are medians from three runs per backend and version. The single p3a run per backend served as an ablation.

| Backend | Added nt | Families improved | ≥80% P2 → P3 | Wall s P2 → P3 | Peak RSS MiB P2 → P3 |
|---|---:|---:|---:|---:|
| miniprot | 40,791 | 1,791 | 1,776 → 1,807 | 31.87 → 34.28 | 1,141.6 → 1,149.2 |
| exonerate-rs | 39,474 | 1,712 | 1,812 → 1,837 | 32.75 → 35.37 | 1,212.0 → 1,219.0 |

Both p3a FASTA sets matched P2 exactly. The path comparison identified competing candidates in 904 and 992 families. Rival reads, insufficient support and the final requirement that the observed 18 nt footprint survive in the output prevented all substitutions at unresolved conflicts. All added bases came from read recovery. No previously called base was lost or changed.

Across jointly called sites, agreement changed from 8,244,952 / 8,249,549 to 8,288,771 / 8,293,616. P3 introduced 248 differences across 79 families. On the same 214,131 masked bases as in the P2 experiment, P3 restored 161,640 bases. Eight differed from the original sequence, compared with six among 146,631 restored by P2.

We used 500 HX50 fragments to construct two-candidate controls with four substitutions over 20 codons. With the target protein and actual family reads, P3 fully recovered 469 designated targets, partially recovered 22 and abstained in 9. If both the reference and the only supporting reads favored the competing copy, all 500 decisions were wrong by construction. The existing 80% protein identity threshold can also exclude a divergent target before grouping. These controls cannot establish orthology in natural samples. HX50 informed development and requires independent validation.

## HX50 multi-reference checks and whole-library rescue (2026-12-17)

Each replay used the same frozen backend inputs, 7,006 families, 14,280,132 reference bases and 12 threads. P3-C checks other protein sources and reuses family reads. P3-D includes P3-C and scans all 24,709,326 cleaned read pairs per replay. Wall time includes recruitment and output from cached alignments. The table gives medians from three runs. Within each configuration all files matched byte for byte. Both P3 FASTA and recovery tables matched the previous archive.

| Backend | Mode | Called nt | ≥80% | ≥90% | Wall s | Peak RSS MiB |
|---|---|---:|---:|---:|---:|---:|
| miniprot | P3 | 8,477,408 | 1,807 | 818 | 33.75 | 1,154.1 |
| miniprot | P3-C | 8,526,623 | 1,829 | 828 | 36.79 | 1,151.5 |
| miniprot | P3-D | 8,845,871 | 2,042 | 892 | 60.78 | 1,198.3 |
| exonerate-rs | P3 | 8,538,787 | 1,837 | 807 | 34.78 | 1,191.7 |
| exonerate-rs | P3-C | 8,581,441 | 1,855 | 815 | 37.86 | 1,220.3 |
| exonerate-rs | P3-D | 8,885,503 | 2,064 | 878 | 61.49 | 1,313.0 |

P3-D increased the number of called bases in 4,032 and 3,926 families without changing existing calls. Both backends added the same 336,774 bases at positions missing in both P3 outputs. They shared reads and recovery logic. Joint agreement fell from 8,288,771/8,293,616 to 8,647,204/8,653,825. Of 1,776 new disagreements, 1,540 followed library recruitment. In the subset of library additions already called by the opposite P3-C backend, only 5,742/6,960 and 1,429/1,751 agreed.

For the same 214,131 masked positions from 6,800 families, P3, P3-C and P3-D recovered 161,640, 168,126 and 169,191 bases. Respectively 8, 12 and 13 differed from the original calls. These intervals were selected for prior agreement. Neither assessment estimates genome-wide accuracy.

No competing-copy proposal passed final validation in HX50. In 500 constructed 20-codon pairs differing at four codons, a misleading primary reference and four target-like secondary references yielded 469 fully correct P3-C calls with observed reads, 22 partial calls and 9 abstentions. P3 abstained in all 500. With misleading secondary references but correct primary and synthetic target reads, P3-C abstained in all 500 where P3 succeeded. When every source favored the decoy, both methods failed in all 500. At six substitutions the 80% identity filter can remove the target before voting. Improving recovery does not establish orthology. Keep these modes opt-in.

## v1.6.13 SCO algorithm freeze

The public `tipseek sco` command defaults to Standard. Sensitive is opt-in. The old component aliases below are retained for existing scripts and regression testing. Invoking the component without a mode still uses its historical default. Neither the automatic Exon stage nor the model thresholds change when selecting a public preset.

| Public mode | Frozen component mode | miniprot files matched | exonerate-rs files matched |
|---|---|---:|---:|
| Standard | `p3` | 47,536 | 46,652 |
| Sensitive | `p3d` (includes `p3c`) | 54,543 | 53,659 |

The release candidate reproduced all 202,390 pre-existing files from the four HX50 replays byte for byte. Each run covered 7,006 families with the same panel and backbone manifest. We independently compared the concatenated FASTAs in sorted family order and each recovery table against the archived benchmark. The only new file in each replay is `manifest/sco_mode.tsv`. Its columns give the preset, panel use and full-library use. These checks test reproducibility on the development sample. No independent biological validation is implied.

To repeat the comparison with existing caches, set the variables below to the family-read root, candidate directory, backend-specific annotation cache, original panel, fixed backbone TSV and paired library TSV. The output names must be unused.

```bash
for mode in standard sensitive; do
  extra=()
  if [[ $mode == sensitive ]]; then extra=(--library "$library"); fi
  cli/tipseek sco --run "$run" --annotation "$annotation" --input "$gene" \
    --panel "$panel" --backbone "$backbone" --mode "$mode" -p 12 \
    -o "test_$mode" "${extra[@]}"
  diff -qr -x sco_mode.tsv "$baseline/$mode" "test_$mode"
done
```

The distributable test uses a synthetic annotation fixture and checks default Standard, explicit Sensitive, both legacy aliases, relative library paths, protected output directories and missing input errors. It requires no HX50 files.
