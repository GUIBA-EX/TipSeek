"use strict";
const $ = (id) => document.getElementById(id);
const fmt = (n) => (Number.isFinite(n) ? n.toLocaleString("en-US", { maximumFractionDigits: 2 }) : "—");
const percent = (n, d) => (d > 0 ? fmt((n * 100) / d) + "%" : "—");
const number = (x) => (x == null || x.trim() === "" || !Number.isFinite(Number(x)) ? null : Number(x));
function add(parent, tag, text) {
  const e = document.createElement(tag);
  if (text != null) e.textContent = text;
  parent.append(e);
  return e;
}
const titles = {
  uce: [
    "UCE",
    "Target recovery",
    "Sample|Accepted|Targets|Median bp|Left bp|Right bp|Rejected|Near ties",
    "sample_summary.tsv",
  ],
  flanks: ["Flanks", "Flank lengths", "Sample|Locus|Left bp|Right bp", "uce_flanks.tsv"],
  gene: ["Gene", "Gene families", "Family|State|One|Multiple|Uncertain|Absent", "gene/family_summary.tsv"],
  exon: [
    "Exon",
    "Exon annotation",
    "Sample|Models|Selected|Complete|CDS bp|Exons|Introns",
    "exon/models/gene_models.tsv",
  ],
  sco: [
    "SCO",
    "Ortholog recovery",
    "Sample|Family|Observed nt|Length nt|Missing nt|Conflict nt|Status",
    "manifest/sco_recovery.tsv",
  ],
  time: ["Time", "Execution time", "Source|Stage|Seconds", "performance/stages.tsv"],
  memory: ["Memory", "Memory use", "Process KiB|Tree KiB|Interval ms", "performance/memory.tsv"],
  population: [
    "Population",
    "Population mapping",
    "Sample|Status|Reads|Mapped|Breadth|Depth",
    "population/mapping/mapping_qc.tsv",
  ],
  mito: [
    "Mito",
    "Mitochondrial assembly",
    "Sample|Status|Longest bp|Ambiguous bp|Resolution",
    "mito/mitochondrial_assembly_summary.tsv",
  ],
  profile: [
    "Profile",
    "Marker support",
    "Sample|Reference|Hits|Fractional|Singletons|Ambiguity",
    "marker_profile/marker_reference_support.tsv",
  ],
  its2: [
    "ITS2",
    "ITS2 candidates",
    "Sample|Candidate|Mode|Source status",
    "marker_profile/its2_candidates.tsv",
  ],
  rad: ["RAD", "RAD recovery", "Sample|Locus|R1|R2|Joint status", "rad_matrix/rad_sample_locus.tsv"],
  te: ["TE", "Repeat signals", "Sample|Group|RPM|Class|Confidence", "04_quantify/repeat_signal.tsv"],
};
titles.projection = ["Exon SCO", "Exon projection", titles.sco[2], "exon/manifest/sco_recovery.tsv"];
const tables = [...document.querySelectorAll("textarea[data-kind]")];
const project = $("run").textContent;
document.title = project + " · TipSeek";
document.documentElement.classList.toggle("dark", matchMedia("(prefers-color-scheme: dark)").matches);
function themeLabel() {
  $("theme").textContent = document.documentElement.classList.contains("dark") ? "Light" : "Dark";
}
$("theme").onclick = () => {
  document.documentElement.classList.toggle("dark");
  themeLabel();
};
themeLabel();
$("print").onclick = () => window.print();

function summary(kind, rows) {
  const n = rows.length;
  const values = (i) => rows.map((r) => number(r[i])).filter((x) => x !== null);
  const sum = (i) => values(i).reduce((a, b) => a + b, 0);
  const groups = (i) => new Set(rows.map((r) => r[i])).size;
  const count = (i, v) => rows.filter((r) => r[i] === v).length;
  const median = (arr) => {
    arr.sort((a, b) => a - b);
    return arr.length ? (arr[(arr.length - 1) >> 1] + arr[arr.length >> 1]) / 2 : null;
  };
  const categories = (i) => {
    const counts = new Map();
    for (const r of rows) counts.set(r[i], (counts.get(r[i]) || 0) + 1);
    return [...counts].sort((a, b) => b[1] - a[1]).slice(0, 4);
  };
  function ratio(a, b, name, unit, stats, parts) {
    const bins = [0, 0, 0, 0, 0];
    for (const r of rows) if (+r[b] > 0) bins[Math.min(4, Math.floor((5 * r[a]) / r[b]))]++;
    return [
      name,
      percent(sum(a), sum(b)),
      fmt(sum(a)) + " of " + fmt(sum(b)) + " " + unit,
      stats,
      "Rate distribution",
      {
        uce: "Samples by recovery",
        sco: "Sample–family pairs by observed fraction",
        projection: "Sample–family pairs by observed fraction",
        exon: "Samples by complete model fraction",
        population: "Samples by mapping rate",
      }[kind] + " (%) · excludes zero totals",
      bins.map((v, i) => [i * 20 + "–" + (i + 1) * 20, v]),
      "Composition",
      kind === "uce"
        ? "¹ Median of sample medians. A dash indicates missing flank statistics."
        : "Counts across all records",
      parts,
    ];
  }
  function byValue(i, label, unit, stats, parts, caption) {
    const v = values(i),
      lo = v.reduce((a, b) => Math.min(a, b), Infinity),
      hi = v.reduce((a, b) => Math.max(a, b), -Infinity);
    const bins = Array(lo === hi ? 1 : 5).fill(0);
    const width = (hi - lo) / 5;
    for (const x of v) bins[width ? Math.min(4, Math.floor((x - lo) / width)) : 0]++;
    return [
      label,
      fmt(median(v)),
      unit + " · median of " + fmt(v.length) + " records",
      stats,
      "Distribution",
      "Records by lower bound (" + unit + ")",
      v.length ? bins.map((b, j) => [fmt(lo + width * j), b]) : [],
      caption,
      "Counts across all records",
      parts,
    ];
  }
  if (kind === "sco" || kind === "projection")
    return ratio(
      2,
      3,
      "Observed bases",
      "nt observed",
      [
        ["Samples", groups(0)],
        ["Families", groups(1)],
        ["Missing nt", sum(4)],
        ["Conflict nt", sum(5)],
      ],
      [
        ["Observed nt", sum(2)],
        ["Missing nt", sum(4)],
        ["Conflict nt", sum(5)],
      ],
    );
  if (kind === "uce")
    return ratio(
      1,
      2,
      "Target recovery",
      "sample–target pairs accepted",
      [
        ["Samples", n],
        ["Accepted", sum(1)],
        ["Left bp¹", median(values(4))],
        ["Right bp¹", median(values(5))],
      ],
      [
        ["Accepted", sum(1)],
        ["Rejected", sum(6)],
        ["Other unaccepted", sum(2) - sum(1) - sum(6)],
      ],
    );
  if (kind === "exon")
    return ratio(
      3,
      2,
      "Complete models",
      "selected models complete",
      [
        ["Samples", n],
        ["All models", sum(1)],
        ["Selected", sum(2)],
        ["CDS bp selected", sum(4)],
      ],
      [
        ["Selected complete", sum(3)],
        ["Other selected", sum(2) - sum(3)],
        ["Not selected", sum(1) - sum(2)],
      ],
    );
  if (kind === "population")
    return ratio(
      3,
      2,
      "Mapped reads",
      "reads mapped",
      [
        ["Samples", n],
        ["Total reads", sum(2)],
        ["Mapped", sum(3)],
        ["Unmapped", sum(2) - sum(3)],
      ],
      [
        ["Mapped", sum(3)],
        ["Unmapped", sum(2) - sum(3)],
      ],
    );
  if (kind === "gene") {
    const single = count(1, "single_candidate_family"),
      multi = count(1, "multiple_candidate_family");
    return [
      "Single-candidate families",
      percent(single, n),
      fmt(single) + " of " + fmt(n) + " families",
      [
        ["Families", n],
        ["Single", single],
        ["Multiple", multi],
        ["Other", n - single - multi],
      ],
      "Family classification",
      "Families by candidate state",
      [
        ["Single", single],
        ["Multiple", multi],
        ["Other", n - single - multi],
      ],
      "Sample calls",
      "Family × sample counts · candidate counts do not establish orthology",
      [
        ["One candidate", sum(2)],
        ["Multiple candidates", sum(3)],
        ["Uncertain", sum(4)],
        ["Not recovered", sum(5)],
      ],
    ];
  }
  if (kind === "flanks") {
    const sides = [...values(2), ...values(3)];
    return [
      "Median flank length",
      fmt(median(sides)),
      "bp · both sides pooled",
      [
        ["Locus records", n],
        ["Left median bp", median(values(2))],
        ["Right median bp", median(values(3))],
        ["Bilateral", rows.filter((r) => r[2] > 0 && r[3] > 0).length],
      ],
      "Flank length",
      "Number of individual sides per length range (bp)",
      [
        [0, 100],
        [100, 250],
        [250, 500],
        [500, Infinity],
      ].map(([l, h]) => [
        h === Infinity ? "500+" : l + "–" + (h - 1),
        sides.filter((x) => x >= l && x < h).length,
      ]),
      "Thresholds",
      "Left and right sides counted separately",
      [
        ["Left ≥100 bp", values(2).filter((x) => x >= 100).length],
        ["Right ≥100 bp", values(3).filter((x) => x >= 100).length],
        ["Left ≥250 bp", values(2).filter((x) => x >= 250).length],
        ["Right ≥250 bp", values(3).filter((x) => x >= 250).length],
      ],
    ];
  }
  if (kind === "time") {
    const total = rows.find((r) => r[0] === "workflow" && r[1] === "total");
    const top = rows
      .filter((r) => r !== total)
      .sort((a, b) => b[2] - a[2])
      .slice(0, 4);
    return [
      "Wall time",
      fmt(number(total?.[2])),
      "seconds · workflow total",
      [
        ["Sources", groups(0)],
        ["Timing rows", n],
      ],
      "Longest stages",
      "Seconds · ordered by duration",
      top.map((r, i) => ["#" + (i + 1), +r[2]]),
      "Stage details",
      "Seconds · concurrent and nested stages can overlap",
      top.map((r) => [r[0] + " / " + r[1], +r[2]]),
    ];
  }
  if (kind === "memory") {
    const mib = (i) => (number(rows[0]?.[i]) === null ? null : rows[0][i] / 1024);
    const pairs = [
      ["Process", mib(0)],
      ["Tree", mib(1)],
    ].filter((r) => r[1] !== null);
    return [
      "Process peak",
      fmt(mib(0)),
      "MiB · maximum process RSS",
      [
        ["Sampled tree MiB", mib(1)],
        ["Interval ms", number(rows[0]?.[2])],
      ],
      "Peak RSS",
      "MiB · available measurements",
      pairs,
      "Measurement scope",
      "Process-tree sampling can miss short peaks and count shared pages twice.",
      pairs,
    ];
  }
  if (kind === "mito")
    return byValue(
      2,
      "Longest contig",
      "bp",
      [
        ["Samples", n],
        ["Status groups", groups(1)],
      ],
      categories(1),
      "Assembly status",
    );
  if (kind === "te")
    return byValue(
      2,
      "Repeat signal",
      "RPM",
      [
        ["Samples", groups(0)],
        ["Groups", groups(1)],
      ],
      categories(3),
      "Top repeat classes",
    );
  if (kind === "profile")
    return byValue(
      2,
      "Reference hits",
      "queries",
      [
        ["Samples", groups(0)],
        ["References", groups(1)],
      ],
      categories(5),
      "Ambiguity status",
    );
  const rad = kind === "rad",
    top = categories(rad ? 4 : 3);
  return [
    rad ? "Sample–locus records" : "Candidate records",
    fmt(n),
    "across " + fmt(groups(0)) + " samples",
    [
      ["Samples", groups(0)],
      [rad ? "Loci" : "Modes", groups(rad ? 1 : 2)],
    ],
    "Most common states",
    "Records per state, ranked by count",
    top.map((r, i) => ["#" + (i + 1), r[1]]),
    rad ? "Joint status" : "Source status",
    "Top four states",
    top,
  ];
}

function paint(kind, rows) {
  const [name, value, desc, metrics, title, note, cols, heading, detail, bars] = rows.length
    ? summary(kind, rows)
    : [
        "No records",
        "—",
        "The source table contains only a header.",
        [],
        "Distribution",
        "No data",
        [],
        "Summary",
        "No data",
        [],
      ];
  const panels = document.querySelector(".panels");
  const hideChart =
    rows.length < 2 ||
    ["memory", "time", "rad", "its2"].includes(kind) ||
    cols.length < 2 ||
    !cols.some((c) => c[1] > 0);
  panels.firstElementChild.hidden = hideChart;
  panels.lastElementChild.hidden = !bars.length;
  panels.hidden = hideChart && !bars.length;
  panels.classList.toggle("single", hideChart || !bars.length);
  $("lead").replaceChildren();
  add($("lead"), "b", name);
  add($("lead"), "strong", value);
  add($("lead"), "p", desc);
  $("metrics").replaceChildren();
  for (const [label, v] of metrics) {
    const el = add($("metrics"), "div");
    el.className = "stat";
    add(el, "span", label);
    add(el, "strong", fmt(v));
  }
  $("chartTitle").textContent = title;
  $("chartNote").textContent = note;
  $("chart").replaceChildren();
  const max = Math.max(0, ...cols.map((c) => c[1])) || 1;
  for (const [label, v] of cols) {
    const el = add($("chart"), "div");
    el.className = "column";
    el.style.height = (v / max) * 87 + "%";
    add(el, "span", fmt(v));
    add(el, "small", label);
  }
  $("breakTitle").textContent = heading;
  $("breakNote").textContent = detail;
  $("bars").replaceChildren();
  const biggest =
    (heading === "Composition"
      ? bars.reduce((sum, r) => sum + r[1], 0)
      : Math.max(0, ...bars.map((c) => c[1]))) || 1;
  bars.forEach(([label, v], i) => {
    const el = add($("bars"), "div");
    const line = add(el, "div");
    line.className = "label";
    add(line, "span", label);
    add(line, "b", fmt(v));
    const track = add(el, "div");
    track.className = "track";
    const fill = add(track, "div");
    fill.style.width = (v / biggest) * 100 + "%";
    fill.style.background = ["#007aff", "#29b4b2", "#ff9f0a", "#af89ed"][i];
  });
}

function view(table) {
  const kind = table.dataset.kind;
  const [, title, fields, path] = titles[kind];
  const mode = kind === "sco" ? document.body.dataset.mode : "";
  $("project").textContent =
    mode && project.toLowerCase() === mode.toLowerCase()
      ? "SCO · " + mode
      : project + (mode ? "  /  " + mode : "");
  $("title").textContent = title;
  $("source").textContent = path;
  const rows = table.value
    .split("\n")
    .filter(Boolean)
    .map((row) => row.split("\t"));
  paint(kind, rows);
  explore(kind,rows);
  let filtered = rows,
    index = 0,
    key = -1,
    sign = 1;
  const size = 10;
  function show() {
    const total = filtered.length;
    $("count").textContent = fmt(total) + (total === rows.length ? "" : " of " + fmt(rows.length));
    $("page").textContent = (total ? index + 1 : 0) + " / " + Math.ceil(total / size);
    $("prev").disabled = index === 0;
    $("next").disabled = (index + 1) * size >= total;
    $("body").replaceChildren();
    if (!total) add(add($("body"), "tr"), "td", "No records").colSpan = fields.split("|").length;
    for (const row of filtered.slice(index * size, (index + 1) * size)) {
      const tr = add($("body"), "tr");
      for (const v of row) add(tr, "td", v);
    }
  }
  function refresh() {
    const term = $("search").value.trim().toLowerCase();
    filtered = rows.filter((r) => !term || r.some((s) => s.toLowerCase().includes(term)));
    if (key >= 0)
      filtered.sort(
        (a, b) =>
          sign *
          (number(a[key]) !== null && number(b[key]) !== null
            ? +a[key] - b[key]
            : a[key].localeCompare(b[key])),
      );
    index = 0;
    show();
  }
  $("search").value = "";
  $("search").oninput = refresh;
  $("prev").onclick = () => {
    index--;
    show();
  };
  $("next").onclick = () => {
    index++;
    show();
  };
  $("head").replaceChildren();
  const tr = add($("head"), "tr");
  const labels = fields.split("|");
  labels.forEach((label, i) => {
    const cell = add(tr, "th");
    add(cell, "button", label).onclick = () => {
      sign = key === i ? -sign : 1;
      key = i;
      [...tr.children].forEach((th, j) => {
        th.setAttribute("aria-sort", j === key ? (sign > 0 ? "ascending" : "descending") : "none");
        th.firstChild.textContent = labels[j] + (j === key ? (sign > 0 ? " ↑" : " ↓") : "");
      });
      refresh();
    };
  });
  show();
}
if (tables.length > 1)
  tables.forEach((table, i) => {
    const btn = add($("nav"), "button", titles[table.dataset.kind][0]);
    btn.setAttribute("aria-pressed", i === 0);
    btn.onclick = () => {
      for (const other of $("nav").children) other.setAttribute("aria-pressed", btn === other);
      view(table);
    };
  });
view(tables[0]);
