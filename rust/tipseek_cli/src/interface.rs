//! User-facing workflow names expand to the exact arguments consumed by the
//! original dispatcher. Keep scheduling and analytical defaults in that parser.
use super::{auto_worker_budget, sco, FLAG_OPTIONS, VALUE_OPTIONS};
use std::io::{self, Write};

const WORKFLOWS: &[(&str, &[&str])] = &[
    ("gene", &["--assembly-mode", "gene"]),
    ("exon", &["--assembly-mode", "exon"]),
    // Bare --assembly-mode uce also runs downstream stages.
    ("uce", &["filter", "assemble", "--assembly-mode", "uce"]),
    ("profile", &["profiling"]),
    ("its2", &["profiling"]),
];

// Explicit opt-in avoids making every internal parameter a second public API.
fn aliases(topic: &str) -> &'static [(&'static str, &'static str, &'static str)] {
    match topic {
        "exon" => &[
            ("--proteins", "--gene-protein-reference", "DIR"),
            ("--backend", "--gene-exon-backend", "miniprot|exonerate-rs"),
            ("--flank", "--gene-flank", "BP"),
            ("--backbone-id", "--gene-sco-reference", "ID"),
        ],
        "uce" => &[
            ("--recruit-mode", "--uce-recruit-mode", "auto|fast"),
            ("--rescue-rounds", "--uce-rescue-rounds", "1|2"),
            ("--flank-stats", "--uce-flank-stats", ""),
        ],
        "profile" | "its2" => &[
            ("--copy-mode", "--profile-copy-mode", "host|symbiont"),
            ("--group-map", "--profile-group-map", "TSV"),
            ("--decoy", "--profile-decoy", "FASTA"),
        ],
        "mito" => &[("--flank", "--mito-flank", "BP")],
        "population" => &[
            ("--start-at", "--population-start-at", "STAGE"),
            ("--stop-after", "--population-stop-after", "STAGE"),
        ],
        "te" => &[("--stage", "--te-stage", "STAGE")],
        "rad" | "rad-validate" => &[("--probe", "--rad-probe", "DIR")],
        "gene-tree" | "gene-resolve" => &[("--input", "--gene-input", "DIR")],
        _ => &[],
    }
}

fn split(arg: &str) -> (&str, Option<&str>) {
    arg.split_once('=')
        .map_or((arg, None), |(k, v)| (k, Some(v)))
}

pub(super) fn normalize(args: Vec<String>) -> Result<Vec<String>, String> {
    let Some(topic) = args.first().map(String::as_str) else {
        return Ok(args);
    };
    let workflow = WORKFLOWS.iter().find(|(name, _)| *name == topic);
    let names = aliases(topic);
    // Legacy invocations (including chained stages) go directly to parse().
    if workflow.is_none() && (names.is_empty() || super::commands(&args).is_ok()) {
        return Ok(args);
    }
    let mut out: Vec<String> = match workflow {
        Some((_, prefix)) => prefix.iter().map(|s| s.to_string()).collect(),
        None => vec![topic.into()],
    };
    let mut seen = std::collections::BTreeMap::new();
    let mut iter = args[1..].iter();
    while let Some(arg) = iter.next() {
        let (name, inline) = split(arg);
        if workflow.is_some() && name == "--assembly-mode" {
            return Err(format!(
                "tipseek {topic} already selects a workflow. Omit --assembly-mode"
            ));
        }
        if !name.starts_with('-') {
            return Err(format!(
                "unexpected argument '{arg}' after {topic}. Use tipseek {topic} --help"
            ));
        }
        let pair = names.iter().find(|a| a.0 == name || a.1 == name);
        let key = pair.map_or(name, |a| a.1);
        if workflow.is_some() && !relevant(topic, key) {
            return Err(format!(
                "{name} is unavailable for {topic}. See tipseek {topic} --help-all"
            ));
        }
        if let Some(alias) = pair {
            if let Some(previous) = seen.insert(key, name) {
                return Err(format!(
                    "duplicate option {previous} / {name}. Specify {} once",
                    alias.0
                ));
            }
        }
        if FLAG_OPTIONS.contains(&key) {
            if inline.is_some() {
                return Err(format!("{name} does not take a value"));
            }
            out.push(key.into());
        } else if VALUE_OPTIONS.contains(&key) {
            let val = inline
                .or_else(|| iter.next().map(String::as_str))
                .filter(|s| !s.is_empty() && !s.starts_with('-'))
                .ok_or_else(|| format!("{name} requires a value"))?;
            // The original annotation-storage guard checks a separate option token.
            if inline.is_some() && key != "--annotation-storage" {
                out.push(format!("{key}={val}"));
            } else {
                out.extend([key.into(), val.into()]);
            }
        } else {
            return Err(format!(
                "unknown option '{name}'. See tipseek {topic} --help"
            ));
        }
    }
    if topic == "its2"
        && !matches!(
            super::value(&out, &["--profile-copy-mode"], "")?.as_str(),
            "host" | "symbiont"
        )
    {
        return Err("tipseek its2 requires --copy-mode host|symbiont".into());
    }
    Ok(out)
}

pub(super) const FASTQ_USAGE: &str =
    "Usage: tipseek export-fastq --sample SAMPLE_DIR -o OUTPUT_DIR";
const OVERVIEW: &str = "Usage: tipseek COMMAND [OPTIONS]
       tipseek [STAGE ...] -f SAMPLES -r REFERENCES -o OUTPUT [-p auto|INT]

Workflows
  gene         Recover gene family candidates (default)
  exon         Recover genes and annotate exon structures
  uce          Extract UCEs and flanks (filter assemble)
  sco          Reconstruct orthologs from a completed Exon run
  profile      Profile marker support (also: profiling)
  its2         Profile markers and recover host or symbiont copies
  mito         Assemble animal mitochondrial genomes
  population   Analyze a cohort of completed UCE assemblies
  te           Analyze repeats
  rad          Recover RAD loci

Stages     filter refilter assemble stats consensus trim combine tree
Tools      report gene-resolve gene-tree rad-probe rad-validate export-fastq export-annotation

Example    tipseek exon -f samples.tsv -r refs -o out -p auto
Help       tipseek help COMMAND | tipseek COMMAND --help | tipseek COMMAND --help-all
Reference  tipseek --help-all | tipseek --version [--verbose]
Legacy     --assembly-mode gene|exon|uce and existing stage chains are supported.";

fn guide(topic: &str) -> Option<&'static str> {
    Some(match topic {
        "gene" => {
            "-f SAMPLES -r FAMILIES -o DIR
  Recover candidates with filter, refilter and assembly, then classify families.
  --workflow-profile   Write timing, resource and storage reports under performance/
  -kf 31  -s 4    --read-storage gm2|tsr (default gm2, TSR needs paired reads)"
        }
        "exon" => {
            "-f SAMPLES -r FAMILIES -o DIR
  Recover gene candidates and annotate against translated nucleotide references.
  --workflow-profile   Write timing, resource and cache reports under performance/
  --proteins DIR     Override matching families with .faa files
  --backend NAME     miniprot (default) or exonerate-rs
  --flank BP         Flanking bases (default 0)
  --backbone-id ID   Select a unique SCO reference record
  -kf 21  -s 4    --read-storage gm2|tsr (paired TSR)    --annotation-storage files|tsa
  Defaults: GM2 reads and individual annotation files."
        }
        "uce" => {
            "-f PAIRED_SAMPLES -r PROBES -o DIR
  Equivalent to filter assemble --assembly-mode uce. Use distinct R1 and R2 files.
  For the legacy workflow including combine and tree, use --assembly-mode uce alone.
  -kf 23  -s 4    --recruit-mode auto|fast    --rescue-rounds 1|2
  --memory 6G     Example scheduling budget. Peak RSS can exceed it.
  --resume        Verify completed samples and retry pending samples
  --flank-stats   Report reference-oriented flanks
  --workflow-profile   Record stage times and resource usage"
        }
        "profile" => {
            "-f SAMPLES -r MARKERS.fasta -o DIR
  Run Themisto profiling. Requires themisto on PATH.
  --group-map TSV    --decoy FASTA    --reference-cache-dir DIR
  --copy-mode host|symbiont enables copy recovery with distinct R1 and R2 files."
        }
        "profiling" => {
            "-f SAMPLES -r MARKERS.fasta -o DIR
  Run Themisto profiling. Requires themisto on PATH.
  --profile-group-map TSV    --profile-decoy FASTA    --reference-cache-dir DIR
  --profile-copy-mode host|symbiont enables copy recovery with distinct R1 and R2 files."
        }
        "its2" => {
            "-f PAIRED_SAMPLES -r MARKERS.fasta -o DIR --copy-mode host|symbiont
  Run profiling with ITS2 copy recovery. Requires themisto on PATH and distinct R1 and R2.
  --group-map TSV    --decoy FASTA    --reference-cache-dir DIR"
        }
        "mito" => {
            "-f SAMPLES -r REFERENCE.gb -o DIR
  Assemble a mitochondrial genome. --flank BP sets bait flanks. --max-reads INT"
        }
        "population" => {
            "-f SAMPLES -o UCE_RUN [-r REFERENCES]
  Reuse a completed UCE run and the original reads.
  --engine pseudoref|panref|panrefv2 (panref engines require -r)
  --start-at STAGE    --stop-after STAGE"
        }
        "te" => {
            "-f MANIFEST -o DIR [--stage STAGE]
  Supply taxon_id, sample_id, read1 and optional read2."
        }
        "rad" => "--probe DIR -f SAMPLES -o DIR",
        "rad-probe" => "--ipyrad-loci FILE -o DIR",
        "rad-validate" => "--probe DIR --rad-recovery DIR -o DIR",
        "gene-resolve" => "--input EXON_DIR -o DIR",
        "gene-tree" => "--input RESOLVED_DIR -o DIR [--gene-species-mode MODE]",
        "filter" => {
            "-f SAMPLES -r REFERENCES -o DIR [-kf INT] [-s INT]
  For UCE recovery use filter assemble --assembly-mode uce with distinct R1 and R2."
        }
        "refilter" => "-f SAMPLES -r REFERENCES -o DIR [--read-storage gm2|tsr]",
        "assemble" => "-f SAMPLES -r REFERENCES -o DIR [-ka INT] [--assembly-mode gene|uce]",
        "stats" => {
            "-f SAMPLES -r REFERENCES -o DIR [--stats-count-input-reads] [--stats-no-heatmap]"
        }
        "consensus" => "-f SAMPLES -r REFERENCES -o DIR [-c THRESHOLD]",
        "trim" => "-f SAMPLES -r REFERENCES -o DIR [-ts SOURCE] [-tm MODE] [-tr RETENTION]",
        "combine" => "-f SAMPLES -r REFERENCES -o DIR [-cs SOURCE] [--msa-program PROGRAM]",
        "tree" => "-f SAMPLES -r REFERENCES -o DIR [-m METHOD] [--phylo-program PROGRAM]",
        _ => return None,
    })
}
const UCE_DETAILS: &str = "UCE recruitment:\n  \
--uce-recruit-mode fast|auto\n               \
Use the default automatic two-pass recruitment, or select fast to keep only\n               \
the initial pass. UCE defaults to k=23, step=4, and auto; Gene uses k=31 and Exon k=21. Both\n               \
use step=4 and fast unless the user explicitly overrides them.\n  \
--uce-fallback-kmer-size INT  Sensitive-pass recruitment k (default: 21).\n  \
--uce-fallback-step INT       Sensitive-pass read-scan step (default: 1).\n  \
--uce-fallback-verify-kmer-size INT\n               \
Independent exact-match verification k (default: 19). Auto mode checks\n               \
ambiguity against the complete probe panel and retains unique-locus reads.\n  \
--uce-fallback-min-alignment-overlap INT\n               \
Minimum local alignment overlap for a fallback read pair (default: 45 bp).\n  \
--uce-fallback-min-alignment-identity FLOAT\n               \
Minimum local alignment identity for a fallback read pair (default: 0.80).\n               \
Fallback-only assembled contigs must be at least 200 bp, align to the target\n               \
probe at >=80% coverage and >=80% identity, have no near-tied panel locus,\n               \
and pass the provisional-core inverted-repeat guard before rescue. Internal\n               \
read-chain gaps >=40 bp are reported for review rather than rejected alone.\n\n\
UCE rescue:\n  \
--uce-rescue-reads  Explicitly enable rescue after the initial UCE assembly\n               \
               (already enabled by default in UCE mode). In auto mode, only\n               \
               anchored provisional cores seed rescue.\n  \
--no-uce-rescue-reads  Disable the default UCE rescue stage.\n  \
--uce-rescue-rounds 1|2  Number of rescue rounds (default: 1).\n  \
--uce-rescue-reverse-reuse-reference-scale FLOAT\n               \
Scale only the reference bonus when a reverse-complement node is already\n               \
present in either rescue assembly arm (default: 1.0; range: 0-1; 1 disables).\n  \
--uce-rescue-inverted-repeat-min-bp INT\n               \
Reject a provisional fallback core or roll back a rescue round when it contains\n               \
or newly introduces an exact long inverted repeat (default: 150 bp; 0 disables).";

// Filter the parser's option inventory, so new flags cannot disappear from
// global help and a flag can never be displayed as taking a value.
fn relevant(topic: &str, key: &str) -> bool {
    if topic.is_empty() {
        return true;
    }
    let assembly = matches!(
        topic,
        "gene" | "exon" | "uce" | "filter" | "refilter" | "assemble"
    );
    match key {
        "-f" => !matches!(
            topic,
            "gene-tree" | "gene-resolve" | "rad-probe" | "rad-validate"
        ),
        "-r" => {
            assembly
                || matches!(
                    topic,
                    "profile"
                        | "profiling"
                        | "its2"
                        | "population"
                        | "mito"
                        | "stats"
                        | "consensus"
                        | "trim"
                        | "combine"
                        | "tree"
                )
        }
        "-p" | "-o" | "--log-format" => true,
        "--assembly-mode" => matches!(
            topic,
            "filter"
                | "refilter"
                | "assemble"
                | "population"
                | "stats"
                | "consensus"
                | "trim"
                | "combine"
                | "tree"
        ),
        "--annotation-storage" => topic == "exon",
        "--read-storage" => assembly && topic != "uce",
        "--memory" | "--legacy-uce-filter" | "--no-uce-rescue-reads" => {
            matches!(topic, "uce" | "filter" | "assemble")
        }
        "--engine" => topic == "population",
        "--no-mito-adaptive-stop" => topic == "mito",
        "--reference-cache-dir" | "--reuse-reference-cache" => {
            assembly || matches!(topic, "profile" | "its2" | "profiling" | "mito")
        }
        "-s"
        | "--step-size"
        | "--depth-low-water-mark"
        | "--depth-limit"
        | "--file-size-limit"
        | "--max-reads" => assembly || matches!(topic, "mito" | "profile" | "profiling" | "its2"),
        "--cleanup-intermediates" | "--cleanup-dry-run" => assembly || topic == "mito",
        "--min-depth" | "--max-depth" => false,
        "-c" | "--consensus-threshold" => topic == "consensus",
        "-ts" | "-tm" | "-tr" => topic == "trim",
        "-cs"
        | "-cd"
        | "-cn"
        | "--strict-combine-errors"
        | "--no-alignment"
        | "--no-trimal"
        | "--clean-difference"
        | "--clean-sequences"
        | "--msa-program"
        | "--msa-threads"
        | "--alignment-filter"
        | "--filter-processes"
        | "--alifilter-model" => topic == "combine",
        "-m" | "-b" | "--tree-method" | "--bootstrap" | "--phylo-program" => topic == "tree",
        "--gene-input" => matches!(topic, "gene-tree" | "gene-resolve"),
        "--gene-species-mode" | "--gene-aster" => topic == "gene-tree",
        "--gene-mafft"
        | "--gene-iqtree"
        | "--gene-min-taxa"
        | "--gene-min-aa-length"
        | "--gene-min-effective-codon-sites"
        | "--gene-outgroup"
        | "--gene-ufboot"
        | "--gene-taper"
        | "--gene-julia" => topic == "gene-resolve",
        _ if key.starts_with("--gene-") => topic == "exon",
        _ if key.starts_with("--profile-") => matches!(topic, "profile" | "its2" | "profiling"),
        _ if key.starts_with("--uce-") => matches!(topic, "uce" | "filter" | "assemble"),
        _ if key.starts_with("--rad-") || key.starts_with("--ipyrad-") => topic.starts_with("rad"),
        _ if [
            "--population-",
            "--mito-",
            "--te-",
            "--stats-",
            "--trim-",
            "--combine-",
        ]
        .iter()
        .any(|p| key.starts_with(p)) =>
        {
            key[2..].starts_with(topic)
        }
        _ => assembly,
    }
}

fn inventory(out: &mut impl Write, topic: &str) -> io::Result<()> {
    for (title, keys) in [
        ("Options taking a value", VALUE_OPTIONS),
        ("Switches", FLAG_OPTIONS),
    ] {
        let list = keys
            .iter()
            .filter(|k| relevant(topic, k))
            .copied()
            .collect::<Vec<_>>();
        if !list.is_empty() {
            writeln!(out, "\n{title}")?;
            for row in list.chunks(2) {
                match row {
                    [a, b] if a.len() + b.len() <= 74 => writeln!(out, "  {a:38}  {b}")?,
                    _ => writeln!(out, "  {}", row.join("\n  "))?,
                }
            }
        }
    }
    if !aliases(topic).is_empty() {
        writeln!(out, "\nShort forms and their original names")?;
        for (name, original, arg) in aliases(topic) {
            writeln!(out, "  {:38}  {original}", format!("{name} {arg}"))?;
        }
    }
    if matches!(topic, "" | "exon") {
        writeln!(out, "\nExon defaults\n  --gene-max-intron 50000    --gene-fragment-padding 100\n  --gene-min-model-coverage 0.20    --gene-complete-coverage 0.80\n  --gene-miniprot miniprot    --gene-reads-root OUTPUT")?;
    }
    if matches!(topic, "" | "uce") {
        writeln!(out, "\n{UCE_DETAILS}")?;
    }
    let (workers, source) = auto_worker_budget();
    writeln!(out, "\n-p auto uses physical cores within affinity, cgroup and scheduler limits.\nDetected auto budget: {workers} ({source})")?;
    Ok(())
}

pub(super) fn show_help(args: &[String]) -> Result<bool, String> {
    let first = args.first().map_or("", String::as_str);
    let all = args.iter().any(|s| s == "--help-all");
    if !args.is_empty()
        && first != "help"
        && !all
        && !args.iter().any(|s| matches!(s.as_str(), "-h" | "--help"))
    {
        return Ok(false);
    }
    let topic = match first {
        "help" => args.get(1).map_or("", String::as_str),
        s if s.starts_with('-') => "",
        s => s,
    };
    match render_help(&mut io::stdout().lock(), topic, all) {
        Ok(()) => Ok(true),
        Err(e) if e.kind() == io::ErrorKind::BrokenPipe => Ok(true),
        Err(e) => Err(e.to_string()),
    }
}

fn render_help(out: &mut impl Write, topic: &str, all: bool) -> io::Result<()> {
    match topic {
        "" | "--help" | "-h" | "--help-all" => {
            writeln!(out, "TipSeek {}\n{OVERVIEW}", env!("CARGO_PKG_VERSION"))?;
            if all {
                inventory(out, "")?;
                writeln!(out, "\nWorkflow shortcuts")?;
                for topic in WORKFLOWS
                    .iter()
                    .map(|entry| entry.0)
                    .chain(super::COMMANDS.iter().copied())
                {
                    for (short, original, metavar) in aliases(topic) {
                        writeln!(out, "  {topic} {short} {metavar}  ({original})")?;
                    }
                }
                writeln!(
                    out,
                    "\n{}\n{FASTQ_USAGE}\n{ANNOTATION_USAGE}\n{}",
                    sco::HELP,
                    super::report::HELP
                )?;
            }
        }
        "sco" if all => writeln!(out, "{}", sco::HELP)?,
        "sco" => writeln!(
            out,
            "Usage: tipseek sco --run DIR -o NEW_DIR [-p auto|INT] [--mode standard|sensitive]
  Replay a completed Exon run in Standard mode by default.
  --workflow-profile    Write performance reports
  --sensitive    Shortcut for --mode sensitive. Requires --panel DIR and --library TSV
  Use a fresh output directory outside the original run.
More options: tipseek sco --help-all"
        )?,
        "report" => writeln!(out, "{}", super::report::HELP)?,
        "export-fastq" => writeln!(out, "{FASTQ_USAGE}")?,
        "export-annotation" => writeln!(out, "{ANNOTATION_USAGE}")?,
        _ => {
            let usage = guide(topic).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown command '{topic}'. See tipseek --help"),
                )
            })?;
            writeln!(
                out,
                "Usage: tipseek {topic} {usage}\n  -p auto|INT    Shared CPU budget (default auto)"
            )?;
            if all {
                inventory(out, topic)?;
            } else {
                writeln!(out, "\nMore options: tipseek {topic} --help-all")?;
            }
        }
    }
    Ok(())
}

const ANNOTATION_USAGE: &str = "Usage: tipseek export-annotation --run DIR -o NEW_DIR [--sample NAME] [--family ID] [--type all|gff3|raw]";

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{commands, parse, COMMANDS};

    fn args(s: &str) -> Vec<String> {
        s.split_whitespace().map(str::to_string).collect()
    }

    #[test]
    fn workflows_reach_the_original_parser_with_identical_arguments() {
        for (new, old) in [
            ("gene", "--assembly-mode gene"),
            ("exon --proteins p --backend=miniprot --flank 10 --backbone-id id --annotation-storage tsa --read-storage tsr", "--assembly-mode exon --gene-protein-reference p --gene-exon-backend=miniprot --gene-flank 10 --gene-sco-reference id --annotation-storage tsa --read-storage tsr"),
            ("uce --recruit-mode fast --rescue-rounds=2 --flank-stats --memory 6G --resume", "filter assemble --assembly-mode uce --uce-recruit-mode fast --uce-rescue-rounds=2 --uce-flank-stats --memory 6G --resume"),
            ("profile --decoy decoys --group-map=g -s 3", "profiling --profile-decoy decoys --profile-group-map=g -s 3"),
            ("its2 --copy-mode host", "profiling --profile-copy-mode host"),
            ("its2 --profile-copy-mode=symbiont", "profiling --profile-copy-mode=symbiont"),
            ("mito --flank 30", "mito --mito-flank 30"),
            ("population --start-at a --stop-after b --assembly-mode uce", "population --population-start-at a --population-stop-after b --assembly-mode uce"),
        ] {
            for budget in ["auto", "4"] {
                let inputs = |s: &str| {
                    let mut a = args(s);
                    a.extend(["-f", "exon", "-r", "tree", "-o", "results with spaces", "-p", budget].map(String::from));
                    a
                };
                let normalized = normalize(inputs(new)).unwrap();
                assert_eq!(normalized, inputs(old), "{new}");
                let plan = parse(&normalized).unwrap();
                let previous = parse(&inputs(old)).unwrap();
                assert_eq!(plan.commands, previous.commands);
                assert_eq!(plan.workers, previous.workers);
                assert_eq!(plan.worker_source, previous.worker_source);
            }
        }
    }

    #[test]
    fn original_commands_pass_through_including_stage_chains_and_values() {
        for text in [
            "--assembly-mode uce",
            "filter assemble -f exon --assembly-mode uce",
            "consensus trim combine",
            "profiling -o its2",
            "-f gene -r profile -o uce",
            "mito -o --flank",
            "population --engine pseudoref",
        ] {
            assert_eq!(normalize(args(text)).unwrap(), args(text));
        }
        assert!(parse(&args("--assembly-mode uce"))
            .unwrap()
            .commands
            .contains(&"tree".into()));
        assert_eq!(
            parse(&normalize(args("uce")).unwrap()).unwrap().commands,
            ["filter", "assemble"]
        );
    }

    #[test]
    fn ambiguous_or_incomplete_shortcuts_fail_before_execution() {
        for text in [
            "exon --assembly-mode gene",
            "gene filter",
            "uce combine",
            "profile assemble",
            "exon --proteins",
            "exon --proteins -o out",
            "exon --backend=foo --gene-exon-backend miniprot",
            "mito --mito-flank 30 --flank 10",
            "gene --flank 1",
            "uce --flank-stats=true",
            "gene --profile-copy-mode host",
            "its2",
            "its2 --copy-mode=",
            "its2 --copy-mode guess",
            "profile --copy-mode host --copy-mode symbiont",
            "exon --annotation-storage=bad",
        ] {
            assert!(
                normalize(args(text)).and_then(|v| parse(&v)).is_err(),
                "{text}"
            );
        }
    }

    #[test]
    fn all_options_are_separate_words_in_full_help() {
        let mut buffer = Vec::new();
        render_help(&mut buffer, "", true).unwrap();
        let text = String::from_utf8(buffer).unwrap();
        for key in VALUE_OPTIONS.iter().chain(FLAG_OPTIONS) {
            assert!(text.split_whitespace().any(|word| word == *key), "{key}");
        }
    }

    #[test]
    fn help_and_aliases_track_the_parser() {
        for topic in COMMANDS
            .iter()
            .copied()
            .chain(WORKFLOWS.iter().map(|entry| entry.0))
        {
            assert!(
                guide(topic).is_some() && OVERVIEW.contains(topic),
                "{topic}"
            );
            for &(short, key, arg) in aliases(topic) {
                assert!(relevant(topic, key), "{topic} {key}");
                assert!(!VALUE_OPTIONS.contains(&short) && !FLAG_OPTIONS.contains(&short));
                let s = if arg.is_empty() {
                    short.to_string()
                } else {
                    format!("{short}=host")
                };
                let mut input = vec![topic.to_string(), s];
                if topic == "its2" && short != "--copy-mode" {
                    input.extend(args("--copy-mode host"));
                }
                let normalized = normalize(input).unwrap();
                assert!(commands(&normalized).is_ok(), "{topic} {short}");
                assert!(normalized.iter().any(|v| split(v).0 == key));
            }
        }
    }
}
