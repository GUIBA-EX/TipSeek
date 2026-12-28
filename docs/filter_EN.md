# MainFilter: read recruitment

[中文](filter_ZH.md) · [output guide](../manual/EN_US/output.md) · [command-line guide](../manual/EN_US/command_line.md) · [Quick start](en/index.md)

MainFilter is TipSeek's general read-recruitment layer. It scans reads with reference k-mers and assigns matching reads (or complete paired fragments) to loci for `refilter` and assembly. It is not an aligner and does not itself decide contig validity, marker abundance, or population structure. Default UCE does not use this two-stage route; it uses fused `ucefilter` instead; see [Assembler](assembler_EN.md).

## Place in the workflow

```text
FASTQ/FASTA + one reference FASTA per locus
                ↓
            MainFilter
                ↓
  filtered_pe/ (broad first-pass recruitment)
                ↓
 refilter (disambiguation and depth/size limits)
                ↓
       filtered/ → assembler
```

In `gene`, `exon`, and `--legacy-uce-filter` routes, a hit in either mate retains the complete paired fragment. A core-mapping mate can therefore retain informative flank sequence from its partner. Default UCE applies the paired-fragment rule inside one `ucefilter` scan. Profiling uses the first recruitment only and does not run `refilter`.

## Optional storage for paired reads

Gene and Exon default to GM2. Select `--read-storage tsr` for paired FASTQ samples to reduce intermediate storage. Both modes use the same sample scheduling and process allocation.

```bash
tipseek --assembly-mode gene --read-storage tsr -f samples.tsv -r refs -o run -p 4
tipseek export-fastq --sample run/1_Hx50 -o export/Hx50
```

The first command runs the Gene workflow. The optional second command exports selected FASTQ files. Replace the sample directory with your own and choose a new or empty export directory. For separate `filter`, `refilter` and `assemble` invocations, pass `--read-storage tsr` at each stage.

- Each sample has a family-indexed `filtered_pe/reads.tsr` containing the original assignments and a `filtered/reads.keep` bitmap with the Refilter decisions. Linked mates use one bit per pair. Independently selected mates use two bits per pair.
- **Keep both files for assembly and export.** Retain the sample directory name, reference family set and relative paths. Avoid `--cleanup-intermediates` if you plan to export later. Choose a new run directory when changing the input or storage format.
- Refilter and assembly read sequences only. Export decodes the quality columns and reconstructs GM2-style names `read_N/1` and `read_N/2` from family-local ordinals. Original FASTQ headers and plus lines are omitted.
- The default Gene and Exon workflows write GM2 and filtered FASTQ. Without a bitmap the assembler reads the existing FASTA/FASTQ files. Mixed formats, corrupt bitmaps and mismatched stores cause errors.
- [Exon annotation and SCO recovery](exon_EN.md) detect TSR or paired GM2 or FASTQ per sample. They use all first-pass assignments without the bitmap. Sensitive also scans the original library.
- Direct component use starts with `MainFilterNew -m 5 -subdir filtered_pe --read-storage tsr`. Optional settings are `--tsr-quality zstd|lz4|raw` and `--tsr-share-min N` (defaults Zstd 1, 9 families and a shared budget of 12 MiB, with threshold 0 disabling sharing). Use `main_refilter_new --write-keep` to save the bitmap or omit this flag to write FASTQ. Export with `-qd filtered_pe --export-keep filtered/reads.keep -o export`. See the [TSR format](development/tsr-v1.md).

## Inputs and references

- The sample table is tab-separated: `sample<TAB>R1<TAB>R2`; omit R2 for single-end data. Each non-comment row must have exactly two or three columns, normalized sample names must be unique, and every listed read file must exist.
- Input may be FASTA, FASTQ, or gzipped FASTQ. Formats must be consistent within one run.
- `gene`, `exon`, and `uce` use a reference directory with one `.fa`/`.fasta` per locus. The file stem is the unique locus name.
- Profiling instead accepts one marker-library FASTA file.

`-kf` is the shared reference/read k-mer length and `-s` is the sampling step along reads. The terminal window is always checked so that a read end is not skipped by the step. Windows containing N or another non-ACGTU character are not matched.

## Matching and assignment

MainFilter uses a canonical representation of each k-mer and its reverse complement, so one lookup covers both strands. `-gr` is retained only for compatibility. A read may recruit to more than one locus in the broad first pass; `refilter` handles that ambiguity later.

With a memory-mapped dictionary, `-s 4` and k from 16 to 32, MainFilter advances four bases at a time on reads up to 256 bp and queries the index in batches. It preserves probe order, including the terminal window, and the paired-read span rule. On x86-64 it automatically uses AVX2 encoding when available. Other CPUs use scalar encoding. Longer reads, reads with ambiguous bases and other step sizes retain the original scan.

For paired FASTQ with GM2 or TSR output and no fallback k, each worker batches up to eight pairs under these conditions. The number of k-mer queries determines when to end a batch. MainFilter checks each pair independently and writes pairs in input order. A pair that cannot be encoded in a batch is processed individually.

`ref_reads_count_dict.txt` records reads recruited to each locus in the first pass. It is neither final assembly coverage nor a gene/allele copy-number estimate.

At `-kf 21 -s 4`, CPUs with AVX-512 VBMI, BW and DQ compute eight forward and reverse-complement windows together and select the smaller key for each. Paired batches write permuted keys and positions directly into the query buffer. The AVX2 and scalar paths remain available. All paths use the same v7 dictionary.

## Compressed input

MainFilter, UCE and SCO Sensitive library recruitment share a gzip reader. Native Linux builds look for `/usr/include/isa-l/igzip_lib.h`. For other locations, set `TIPSEEK_ISAL_INCLUDE` to the directory containing `isa-l/` before building. At runtime the reader tries `libisal.so.2`, zlib-ng and system zlib in that order. Set `TIPSEEK_DISABLE_ISAL=1` to skip ISA-L. The MainFilter log names the selected backend. ISA-L supports concatenated members and stops on truncation or a checksum error. Decompression runs in the existing worker.

Developers can use the [optional PGO build](development/pgo.md) to train selected binaries.

## Cache

Use `--reuse-reference-cache` to reuse a dictionary across runs. For a single gene or exon sample, the filter process prepares the dictionary itself. For multiple samples, TipSeek prepares one dictionary before starting the sample processes. The meaning of `-p` is unchanged.

For `-kf` values from 16 to 32, MainFilter maps a compact v7 dictionary read-only. The operating system can share file pages among sample processes. Each process can count these pages in its RSS. Do not edit or truncate the dictionary during a run. TipSeek rebuilds v6 and older dictionaries on first use and checks reference names and sequences, k, strand policy, format and file integrity on load. Use separate cache directories when switching between versions to avoid repeated rebuilds. Longer k-mers retain the previous dictionary format.

The scan step does not alter the reference dictionary; it only changes which read positions are probed. Share a cache directory only among jobs using the same reference and `-kf`.

<a id="mainfilter-index"></a>

### MainFilter index construction and diagnostics

MainFilter partitions permuted k-mers into 4,096 shards. If the remaining key bits and reference ID fit in 48 bits, each temporary entry uses six bytes. Sorting uses a shared scratch buffer, one shard at a time. Larger entries use the existing 64-bit or 128-bit representation. MainFilter builds the bucket directory in groups of six and buffers the encoded blocks until the records and hit lists have been written. The v7 file layout and lookup rules are unchanged.

Add `--workflow-profile` to `gene` or `exon` for `performance/mainfilter.tsv`. When running `MainFilterNew` directly, set `TIPSEEK_MAINFILTER_PROFILE=1` to send the same stage metrics to standard error. Timing is off by default.

| Stage | Measurement |
|---|---|
| `collect` | Read references, compute their identity and collect k-mer pairs |
| `sort_dedup` | Sort and deduplicate pairs within each shard |
| `layout` | Count multi-hit words and choose the directory layout |
| `encode_with_buckets` | Encode records and hit lists while constructing bucket entries |
| `directory_write` | Write the directory, footer and integrity digest |
| `load` | Map and validate a newly built index |
| `reuse_check_load` | Check an existing dictionary and its reference inputs, then load it if valid |

`process_peak_so_far_kib` gives the process high-water RSS in KiB up to each boundary on Linux and macOS. It is cumulative and can include earlier stages. Other systems report `NA`. The index rows exclude read filtering. An invalid cache can produce both a reuse check and a fresh build.

## Refilter and optional timings

For Gene and Exon, Refilter counts retained bases while writing the first pass. When depth and size are within limits, it moves the file to `filtered/` and falls back to copying if needed. High-depth or oversized families retain the adaptive k and subsampling rules. The default UCE workflow bypasses this stage.

Refilter builds forward and reverse reference keys together for k up to 64. For windows of up to 11 bases, an exact two-bit table records the strand flags for each key. The run-length pass uses a shorter window than the input `-kf` in typical runs. For example, Exon uses an 11-base window with `-kf 21`.

Set `TIPSEEK_REFILTER_PROFILE=1` before a run to print tab-separated `refilter_profile` lines to standard error. Each line gives a stage name and cumulative worker seconds. The stages cover reference loading, initial indexing, read decoding, orientation, temporary output, adaptive filtering, file publication and copy-only processing. Setup and cleanup are partly excluded. Concurrent worker times may overlap. Leave the variable unset for ordinary timing comparisons.

## Outputs and checks

- `ref_reads_count_dict.txt`: first-pass read count per locus.
- `filtered_pe/`: first-pass reads. Keep these files through assembly, export and any planned SCO recovery.
- `filtered/`: filtered reads or the TSR selection bitmap.
- `filtered/large_files/` stages intermediate reads. The standalone Refilter option `--keep-temporaries` retains these files.

Zero recruited reads do not by themselves demonstrate biological absence. Check reference divergence, `-kf`, `-s`, sequencing depth, and the count table. If many loci are simultaneously zero, first check the reference directory, sample-table paths, and input format.

## Rust MainFilter versus the historical implementation

The historical MainFilter baseline is maintained upstream and is not bundled in this Rust-only repository. The Rust implementation preserves command-line semantics, canonical bidirectional recruitment, and output format. Its purpose is to reduce CPU, allocation, and I/O overhead per read—not to obtain speed by increasing `-s`.

| Area | Typical historical cost | Rust MainFilter approach |
| --- | --- | --- |
| k-mer scan | Interpreter loops and string/object work | 2-bit rolling k-mers: `u64` for `k≤32`, `u128` for `33–64`, byte keys only above 64. |
| Strand matching | Separate forward/reverse work | One canonical key for both strands. |
| Multi-locus hits | Multiple container objects and indirection | Locus IDs packed into contiguous `packed_hits` slices. |
| Reused references | Repeated reference parsing/building | Binary dictionary cache validated by a content SHA-256; safely rebuilt on mismatch. |
| FASTA/FASTQ parsing | `String`, UTF-8 validation, and uppercase copies | Byte-level `read_until` with reusable line/record buffers; the DNA table accepts both cases. |
| gzip input | Small default buffers and more FFI/system calls | 1 MiB buffers with ISA-L, zlib-ng or system zlib, according to availability. |
| Per-locus output | Frequent open/close and global-flush jitter | Persistent file handles, per-locus buffers, high/low-water flushing, a bounded buffer pool, and large-buffer release. |
| Encoding and logging | Temporary objects and many small writes | Reused text/GM2 scratch buffers and buffered logging. |

Performance depends on reads, reference size, k, and the filesystem. In a real DK40 UCE test (`k=33`, 3,579 loci, 1 million read pairs), per-locus output decreased from 18.35 s to 3.72 s and peak memory from about 375 MiB to 186 MiB, with byte-identical output files and read counts. See the [performance notes](development/mainfilter-performance.md) for validation details.

## Practical rules

1. Validate reference choice and conservative `-kf`/`-s` values for recovery accuracy before considering speed.
2. Reuse the reference cache across samples; do not manually mix caches built from different references.
3. Treat MainFilter as broad recruitment, not an abundance or absence test.
4. Use normal filtering output for gene/UCE analyses. The internal scan-only mode produces no reads for assembly and is not a recommended analysis path.
