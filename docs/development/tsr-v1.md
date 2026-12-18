# TipSeek paired read storage v1

TSR stores MainFilter assignments for one paired FASTQ sample. Each event represents one occurrence in the input, even when another occurrence has identical sequence and quality. Family identifiers are zero-based positions in the ordered family directory. Family-local pair numbers start at 1 and include rejected pairs. Refilter reconstructs `read_N/1` and `read_N/2`. Headers and plus lines are omitted, following GM2.

## Layout

Integers use little-endian encoding. Lengths and offsets count bytes. Strings are a u32 length followed by UTF-8. The file contains these parts in order.

1. An eight-byte header `54 53 52 00 01 00 4c 45` identifies TSR, version 1, little endian.
2. Family blocks contain an ordered sequence column followed by a quality column. A block holds up to 128 assignments and 32 MiB uncompressed. Blocks for different families may interleave. The family directory fixes their order.
3. A shared sequence column and raw quality column store high-fanout events once per input occurrence. Each family retains its own ordered link. The columns plus two u32 offsets per shared pair are limited to 12 MiB in total.
4. The directory stores the sample directory name, the u64 start of the shared area, then a u32 size and u32 CRC-32 for each shared column. A u32 shared count precedes an array of (sequence offset, quality offset) u32 pairs relative to their respective columns. The next offset or end of column delimits each event.
5. The remainder of the directory stores a u32 family count, then a name, u64 pair count, u32 block count and the block entries for each family. Families with no hits have zero counts. A block entry has one absolute u64 file offset followed by seven u32 fields in order, giving the pair count, sequence bytes, decoded quality bytes, stored quality bytes, quality codec, sequence CRC-32 and stored quality CRC-32. The directory is limited to 128 MiB.
6. The 16-byte footer holds the u32 directory size, u32 directory CRC-32 and ASCII `TSR1_END`. CRC-32 uses the IEEE polynomial throughout.

## Pair encoding

A sequence column consists of these records in assignment order.

- Tag `0x80` followed by a u32 shared ID links to a complete pair in the shared pool. Links cannot nest. Only local records consume local quality bytes.
- Local and shared pairs start with a tag followed by the R1 and R2 lengths (two u16 values, both u32 if bit 2 is set), then the two encoded mates. Each length must be in 1 to 8,388,607 and each quality must match its mate length.
- A, C, G and T have codes 0, 1, 2 and 3, with the first base in the lowest two bits. Each mate starts on a byte boundary. Bits 0 and 1 of the tag select literal R1 and R2 respectively when packing would lose a character. Letters are uppercased and nonletters map to N, following GM2. Other tag bits are reserved.
- Quality bytes follow R1 then R2 with the GM2 seven-bit mask. Codec 0 stores raw bytes, 1 stores one Zstd frame and 2 stores a raw LZ4 block. The writer keeps raw bytes when compression would expand a block. Sequence-only readers skip all quality columns and their checks.

## Lifecycle

MainFilter writes an exclusive `reads.tsr.partial` beside the destination, flushes the file and validates the index and ranges before renaming. The writer tracks allocated family and shared buffer capacity, spilling the largest pending blocks at 64 MiB toward 32 MiB. These are buffer thresholds, not process RSS limits.

Refilter checks the sample directory name and exact reference name set. This identifies name mismatches only. Use a fresh run for different input reads or changed references with the same names. Sequence and quality checks run when their columns are read. A corrupt store never triggers a GM2 retry. If a hard interruption leaves a partial file, use a fresh output directory and rerun MainFilter. The shared directory and pool are loaded once per sample. The existing Refilter workers read individual blocks through a single file handle.

## Refilter selection file v1

The optional `filtered/reads.keep` refers to one `filtered_pe/reads.tsr`. It reuses the family order and pair counts from the TSR directory. All integers are little-endian.

1. The eight-byte magic and version are `54 53 4b 00 01 00 4c 45`. The following u32 is the CRC-32 of the source TSR directory, which includes sample and family names, offsets, counts and column checksums. This detects accidental mismatches. It does not authenticate files.
2. A u8 value of 1 selects linked pairs and 0 selects independent mates. Each family in directory order starts with a u8 presence flag. Zero denotes a family with no output file. One denotes a family with an output file, even when all decisions are zero.
3. Present families have a byte-aligned payload. Linked mode stores one bit per assignment, with the low bit first. Independent mode stores two bits, R1 then R2. A set bit retains a read. Trailing unused bits must be zero. A u32 CRC-32 over all preceding bytes closes the file.
4. Workers record orientation decisions in family-local masks. Adaptive filtering replays these original candidates for every k, preserving the grouping, count order and downsampling interval. Only the final masks are published, in TSR family order, through a same-directory atomic rename.
5. The Gene assembler reads selected sequences in family order. FASTQ export opens all columns and reconstructs the original family-local ordinals, including gaps left by discarded pairs. Quality corruption can therefore be discovered at export time. A sequence-only run does not check skipped quality columns.

## Exon and SCO evidence

Exon annotation, SCO Standard and SCO Sensitive read the full first-pass family assignments, including pairs discarded by Refilter. Each worker opens an independent family cursor. It reads sequence columns in assignment order and skips qualities and `reads.keep`. Sensitive additionally scans the original library specified by `--library`. The v1 file layout, scheduling and process allocation stay unchanged.

Workers share one read pool per evidence root. It opens each sample index once and caches decoded shared pairs when they fit within the remaining 32 MiB budget across samples. Otherwise the sample retains its packed shared pairs. This budget covers decoded shared bases only. Index entries, packed data and worker buffers also contribute to RSS. The pool is released when the command ends.

Without `reads.tsr`, the reader looks for paired family files in GM2 or FASTQ format, including gzip-compressed FASTQ. A partial, mixed or invalid store raises an error. Keep `filtered_pe/` for replay and preserve sample and family identifiers.
