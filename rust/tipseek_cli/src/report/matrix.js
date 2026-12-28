"use strict";
// The only inputs are escaped report fields. Never interpret sample or locus names as markup.
function extra(id) {
  const el = $(id);
  return el
    ? el.value
        .split("\n")
        .filter(Boolean)
        .map((line) => line.split("\t"))
    : [];
}
function saveReport(blob, name) {
  const link = document.createElement("a");
  link.href = URL.createObjectURL(blob);
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 30000);
}
function downloadRows(name, rows) {
  const lines = [];
  for (const row of rows)
    lines.push(
      row
        .map((v) => {
          if (v == null) return "NA";
          // Keep formula-like identifiers inert in spreadsheet applications.
          return typeof v === "string" && /^\s*[=+@-]/.test(v) ? "'" + v : v;
        })
        .join("\t") + "\n",
    );
  saveReport(new Blob(lines, { type: "text/tab-separated-values;charset=utf-8" }), name + ".tsv");
}
function action(parent, text, fn) {
  const b = add(parent, "button", text);
  b.onclick = fn;
  return b;
}
function group(parent, cls = "controls") {
  const el = add(parent, "div");
  el.className = cls;
  return el;
}
function field(parent, label, kind, initial) {
  const wrap = add(parent, "label");
  add(wrap, "span", label);
  if (Array.isArray(kind)) {
    const el = add(wrap, "select");
    for (const v of kind) add(el, "option", v);
    return el;
  }
  const el = add(wrap, "input");
  el.type = kind;
  el.value = initial;
  if (kind === "number") {
    el.min = 0;
    el.max = 100;
    el.step = "any";
  }
  return el;
}
function details(parent, label) {
  const block = add(parent, "details");
  add(block, "summary", label);
  return block;
}
function pairSummary(parent) {
  const pairs = extra("paired");
  if (!pairs.length) return;
  const [a, b] = extra("pairTotals")[0];
  const panel = add(parent, "section");
  const head = group(panel);
  add(head, "h2", "Standard vs Sensitive");
  action(head, "Paired TSV", () =>
    downloadRows("paired", [
      ["Sample", "Family", "Standard_nt", "Sensitive_nt", "Length_nt", "Reference", "Delta_nt"],
      ...pairs.map((r) => [...r, r[3] - r[2]]),
    ]),
  );
  let up = 0,
    down = 0,
    s = 0,
    t = 0,
    length = 0;
  const map = new Map();
  for (const r of pairs) {
    const delta = r[3] - r[2];
    up += delta > 0;
    down += delta < 0;
    s += +r[2];
    t += +r[3];
    length += +r[4];
    map.set(r[0] + "\t" + r[1], r);
  }
  add(
    panel,
    "p",
    fmt(pairs.length) +
      " pairs matched by sample, family, protein reference and length. Excluded " +
      fmt(a - pairs.length) +
      " Standard and " +
      fmt(b - pairs.length) +
      " Sensitive records.",
  );
  const stats = group(panel, "results");
  for (const [k, v] of [
    ["Standard", percent(s, length)],
    ["Sensitive", percent(t, length)],
    ["More observed nt", fmt(up)],
    ["Unchanged", fmt(pairs.length - up - down)],
    ["Fewer observed nt", fmt(down)],
  ])
    stat(stats, k, v);
  return (r) => map.get(r[0] + "\t" + r[1]);
}
function stat(parent, k, v) {
  const el = group(parent, "stat");
  add(el, "span", k);
  add(el, "strong", v);
}
function curve(parent, rows) {
  const measured = rows.filter((r) => number(r[2]) !== null && number(r[3]) !== null);
  if (!measured.length) return;
  const panel = add(parent, "section");
  const head = group(panel);
  add(head, "h2", "Flank retention");
  const groups = new Map();
  for (const r of measured) {
    if (!groups.has(r[0])) groups.set(r[0], []);
    groups.get(r[0]).push(r);
  }
  const sample = field(head, "Sample", ["All samples", ...groups.keys()]);
  sample.parentElement.hidden = groups.size < 2;
  const scope = field(head, "Count", ["Individual flanks", "Either side", "Both sides"]);
  const note = add(panel, "p");
  const canvas = add(panel, "canvas");
  canvas.setAttribute("aria-label", "Retained fraction by minimum flank length");
  const counts = group(panel, "results");
  function plot() {
    const hits = sample.selectedIndex ? groups.get(sample.value) : measured;
    const ys = hits
      .flatMap((r) =>
        scope.selectedIndex === 0
          ? [+r[2], +r[3]]
          : [scope.selectedIndex === 1 ? Math.max(+r[2], +r[3]) : Math.min(+r[2], +r[3])],
      )
      .sort((a, b) => a - b);
    note.textContent =
      fmt(ys.length) +
      (scope.selectedIndex ? " measured sample–locus pairs" : " measured sides") +
      " · minimum length in bp · ≥ threshold";
    const thresholds = [0, 50, 100, 150, 250, 500];
    const { ctx, w, ink, muted, blue } = surface(canvas, 182);
    const x = (t) => 46 + ((w - 68) * t) / 500;
    ctx.font = "12px Arial";
    ctx.textAlign = "right";
    for (const y of [0, 50, 100]) {
      ctx.fillStyle = muted;
      ctx.fillText(y + "%", 39, 149 - 1.28 * y);
      ctx.fillStyle = ink;
      ctx.globalAlpha = 0.12;
      ctx.fillRect(x(0), 145 - 1.28 * y, x(500) - 46, 1);
      ctx.globalAlpha = 1;
    }
    counts.replaceChildren();
    ctx.beginPath();
    let i = 0;
    ctx.textAlign = "center";
    for (let t = 0; t <= 500; t++) {
      while (i < ys.length && ys[i] < t) i++;
      const n = ys.length - i;
      ctx.lineTo(x(t), 145 - (128 * n) / ys.length);
      if (thresholds.includes(t) && t) {
        stat(counts, "≥" + t + " bp", fmt(n));
        ctx.fillStyle = muted;
        if (w > 410 || t % 100 === 0 || t === 250) ctx.fillText(t, x(t), 164);
      }
    }
    ctx.strokeStyle = blue;
    ctx.lineWidth = 2.5;
    ctx.stroke();
  }
  sample.onchange = scope.onchange = plot;
  plot();
  return plot;
}
function surface(canvas, h) {
  const w = Math.max(
    210,
    Math.floor(
      canvas.parentElement.clientWidth - parseFloat(getComputedStyle(canvas.parentElement).paddingLeft) * 2,
    ),
  );
  const d = Math.max(2, window.devicePixelRatio || 1);
  canvas.width = w * d;
  canvas.height = h * d;
  canvas.style.width = "100%";
  const ctx = canvas.getContext("2d");
  ctx.scale(d, d);
  const color = (k) =>
    getComputedStyle(document.documentElement)
      .getPropertyValue("--" + k)
      .trim();
  ctx.fillStyle = color("paper");
  ctx.fillRect(0, 0, w, h);
  return { ctx, w, ink: color("ink"), muted: color("muted"), blue: color("blue") };
}

function matrixSource(kind, rows, pair) {
  const metric = (name, get, max, legend) => ({ name, get, max, legend });
  const val =
    (i, factor = 1) =>
    (r) =>
      number(r[i]) === null ? null : +r[i] * factor;
  const rate = (i) => (r) => (+r[3] > 0 ? (100 * r[i]) / r[3] : null);
  const positive = (x) => (x == null ? null : x > 0);
  const category = (label, i, legend) =>
    metric(label, (r) => (Object.hasOwn(legend, r[i]) ? r[i] : null), null, legend);
  const blue = "#087bf0",
    low = "#deecff",
    orange = "#eb901c";
  let data = rows,
    metrics,
    call,
    desc,
    labels;
  switch (kind) {
    case "sco":
    case "projection":
      metrics = [
        metric("Observed %", rate(2), 100),
        metric("Missing %", rate(4), 100),
        metric("Conflict %", rate(5), 100),
        metric("Observed nt", val(2)),
      ];
      if (pair)
        metrics.push(
          metric("Sensitive %", (r) => (pair(r) ? (100 * pair(r)[3]) / r[3] : null), 100),
          metric("Change in nt", (r) => (pair(r) ? pair(r)[3] - r[2] : null)),
        );
      desc = "Pass = observed sequence meeting the cutoffs. Percentages use reference length.";
      labels = ["Observed nt", "Length nt", "Missing nt", "Conflict nt", "Status"];
      break;
    case "uce": {
      const samples = new Set(rows.map((r) => r[0]));
      data = extra("assembly").filter((r) => samples.has(r[0]));
      metrics = [
        category("Assembly", 2, { 0: ["Not accepted", low], 1: ["Accepted", blue] }),
        metric("Contig bp", (r) => (r[2] === "1" ? number(r[3]) : null)),
        metric("Reads", val(4)),
      ];
      call = (r) => r[2] === "1";
      desc = "Pass = accepted assembly. Only listed loci are shown.";
      labels = ["Accepted", "Contig bp", "Reads", "Status", "Reason"];
      break;
    }
    case "gene":
      data = extra("calls");
      metrics = [
        category("Candidate state", 2, {
          one_candidate: ["Single", blue],
          multiple_candidates: ["Multiple", orange],
          uncertain: ["Uncertain", "#ad81d9"],
          not_recovered: ["Absent", low],
        }),
        metric("Candidates", val(3)),
      ];
      call = (r) =>
        ["one_candidate", "multiple_candidates"].includes(r[2])
          ? true
          : r[2] === "not_recovered"
            ? false
            : null;
      desc = "Pass = one or more classified candidates. Uncertain calls are unscored.";
      labels = ["State", "Candidates", "QC"];
      break;
    case "exon":
      data = extra("familyModels");
      metrics = [
        metric("Protein coverage %", val(2, 100), 100),
        metric("Identity %", val(3, 100), 100),
        metric("CDS bp", val(4)),
        metric("Frameshifts", val(5)),
        metric("Internal stops", val(6)),
      ];
      call = (r) => number(r[2]) !== null;
      desc = "Pass = selected model with measured coverage. One model per family, highest selected coverage.";
      labels = ["Coverage", "Identity", "CDS bp", "Frameshifts", "Stops"];
      break;
    case "flanks":
      metrics = [
        metric("Left bp", val(2)),
        metric("Right bp", val(3)),
        metric("Shorter side bp", (r) =>
          number(r[2]) === null || number(r[3]) === null ? null : Math.min(+r[2], +r[3]),
        ),
      ];
      call = (r) => (number(r[2]) === null || number(r[3]) === null ? null : +r[2] > 0 && +r[3] > 0);
      desc = "Pass = both measured sides longer than 0 bp. Only accepted loci with flank records are listed.";
      labels = ["Left bp", "Right bp"];
      break;
    case "rad": {
      const arm = { wgs_recovered: ["Recovered", blue], wgs_insufficient: ["Insufficient", low] };
      metrics = [
        category("Both arms", 4, {
          rad_missing_wgs_recovered: ["Both", blue],
          partial_arm_recovery: ["Partial", orange],
          unresolved: ["Unresolved", low],
        }),
        category("R1", 2, arm),
        category("R2", 3, arm),
      ];
      call = (r) => (metrics[0].get(r) == null ? null : r[4] === "rad_missing_wgs_recovered");
      desc = "Pass = both arms recovered.";
      labels = ["R1", "R2", "Joint"];
      break;
    }
    case "profile":
      metrics = [metric("Hits", val(2)), metric("Fractional", val(3)), metric("Singletons", val(4))];
      labels = ["Hits", "Fractional", "Singletons", "Ambiguity"];
      desc = "Pass = positive hit count.";
      break;
    case "te":
      metrics = [metric("Signal RPM", val(2))];
      labels = ["RPM", "Class", "Confidence"];
      desc = "Pass = positive signal.";
      break;
    default:
      return;
  }
  return { data, metrics, call: call || ((r) => positive(metrics[0].get(r))), desc, labels };
}

// Index existing rows, not a DOM node per cell. Missing pairs never inherit a numeric zero.
function indexMatrix(data, names) {
  const bySample = new Map(names.map((name) => [name, new Map()]));
  const loci = new Set();
  for (const r of data) {
    if (!bySample.has(r[0])) bySample.set(r[0], new Map());
    const map = bySample.get(r[0]);
    if (map.has(r[1])) return null;
    map.set(r[1], r);
    loci.add(r[1]);
  }
  return { bySample, loci: [...loci] };
}
function explore(kind, rows) {
  const root = $("explore");
  root.replaceChildren();
  const redraw = [];
  if (kind === "flanks") redraw.push(curve(root, rows));
  const pair = kind === "sco" ? pairSummary(root) : null;
  const source = matrixSource(kind, rows, pair);
  if (source?.data.length) {
    const names =
      kind === "uce" || kind === "exon"
        ? rows.map((r) => r[0])
        : kind === "flanks"
          ? (document.querySelector('[data-kind="uce"]')?.value || "")
              .split("\n")
              .filter(Boolean)
              .map((r) => r.split("\t")[0])
          : [];
    const matrix = indexMatrix(source.data, names);
    if (!matrix) add(root, "p", "Matrix omitted: more than one record per sample and locus.");
    else if (matrix.loci.length > 1 || matrix.bySample.size > 1)
      redraw.push(explorer(root, source, matrix, kind));
  }
  const refresh = () => redraw.forEach((fn) => fn?.());
  window.onresize = refresh;
  $("theme").addEventListener("click", refresh, { signal: replaceListeners(root) });
}
function replaceListeners(root) {
  root.listeners?.abort();
  root.listeners = new AbortController();
  return root.listeners.signal;
}
function explorer(parent, source, matrix, kind) {
  const { metrics, desc, call, labels } = source;
  const { bySample, loci } = matrix;
  const sco = kind === "projection" || kind === "sco",
    multi = bySample.size > 1;
  if (!multi && !sco) return;
  const panel = add(parent, "section");
  panel.id = "matrix";
  const heading = group(panel);
  add(heading, "h2", sco ? "Matrix explorer" : "Sample heatmap");
  const outputs = group(heading);
  const exportMatrix = action(outputs, "Matrix TSV", () => downloadRows(kind + "-matrix", matrixRows()));
  const exportList = action(outputs, "Loci TSV", () =>
    downloadRows(kind + "-loci", [
      ["Locus", "Passing", "Samples", "Occupancy_pct"],
      ...cols.map((c) => [c.name, c.count, selected.length, c.occupancy]),
    ]),
  );
  const png = action(outputs, "PNG", () => canvas.toBlob((blob) => saveReport(blob, kind + "-view.png")));
  png.title = "Save visible heatmap";
  add(panel, "p", desc + " Occupancy = passing samples / selected samples. No record is not a pass.");
  let focus = null;
  const reset = action(outputs, "Clear selection", () => {
    focus = null;
    update();
  });
  reset.hidden = true;
  const search = group(panel);
  const sample = field(search, "Sample", "search", ""),
    locus = field(search, "Locus", "search", "");
  sample.parentElement.hidden = !multi;
  sample.placeholder = "All samples";
  locus.placeholder = "All loci";
  const occupancy = field(search, "Min occupancy %", "number", 0);
  occupancy.parentElement.hidden = !multi;
  const sortSamples = field(search, "Rows", ["Pass rate", "Name", "Mean value"]);
  sortSamples.parentElement.hidden = !multi;
  const sortLoci = field(search, "Columns", ["Occupancy", "Name", "Mean value"]);
  sortLoci.parentElement.hidden = !multi;
  let min, max, nt;
  if (sco) {
    const cuts = group(panel);
    min = field(cuts, "Min observed %", "number", 0);
    max = field(cuts, "Max conflict %", "number", 100);
    nt = field(cuts, "Min observed nt", "number", 0);
    nt.removeAttribute("max");
    nt.step = 1;
  }
  const results = group(panel, "results");
  const heat = group(panel, "heat");
  heat.hidden = !multi;
  const options = group(heat);
  const metric = field(
    options,
    "Cell value",
    metrics.map((m) => m.name),
  );
  const mode = field(options, "View", ["Loci", "Shared loci"]);
  const zoom = field(options, "Cell size", ["Medium", "Small", "Large", "Dense"]);
  const note = add(heat, "p");
  const canvas = add(heat, "canvas");
  canvas.setAttribute("aria-label", "Heatmap, rows are samples. Use Matrix TSV for all values.");
  const seek = group(heat);
  const horizontal = field(seek, "Columns", "range", 0),
    vertical = field(seek, "Rows", "range", 0);
  const info = add(heat, "p");
  info.className = "readout";
  const box = details(panel, "Sample distributions");
  const table = details(panel, "Sample ranking");
  const tableBody = group(table, "scroll");
  const boxBody = group(box, "distributions");
  let selected = [],
    cols = [],
    ranking = [],
    current = metrics[0],
    maximum = 0,
    pass,
    shared = false,
    cache = new Map();
  const get = (s, l) => bySample.get(s).get(l);
  const value = (s, l) => {
    const r = get(s, l);
    return r ? current.get(r) : null;
  };
  const includes = (name, el) => name.toLowerCase().includes(el.value.trim().toLowerCase());
  const mean = (sum, n) => (n ? sum / n : -Infinity);
  const order = (select) => (a, b) => {
    const byName = () => a.name.localeCompare(b.name);
    if (select.selectedIndex === 1) return byName();
    return (select.selectedIndex === 2 ? b.mean - a.mean : b.count - a.count) || byName();
  };
  function update() {
    const invalid = [occupancy, min, max, nt].find((el) => el && !el.checkValidity());
    if (invalid) {
      exportList.disabled = exportMatrix.disabled = png.disabled = true;
      invalid.reportValidity();
      return;
    }
    png.disabled = false;
    reset.hidden = !focus;
    current = metrics[metric.selectedIndex];
    shared = mode.selectedIndex === 1;
    const low = +min?.value || 0,
      high = max?.value ? +max.value : 100,
      limit = +nt?.value || 0;
    pass = (r) =>
      !r
        ? null
        : !sco
          ? call(r)
          : +r[3] === 0
            ? null
            : +r[2] > 0 && +r[2] >= limit && r[2] * 100 >= low * r[3] && r[5] * 100 <= high * r[3];
    selected = [...bySample.keys()].filter((s) => (!focus || focus.samples.has(s)) && includes(s, sample));
    cols = [];
    cache.clear();
    // Apply cell thresholds first, then occupancy; never remove a sample from this denominator.
    if (selected.length)
      for (const name of loci) {
        if ((focus && !focus.loci.has(name)) || !includes(name, locus)) continue;
        let count = 0,
          sum = 0,
          n = 0;
        for (const s of selected) {
          if (pass(get(s, name))) count++;
          const v = value(s, name);
          if (Number.isFinite(v)) {
            sum += v;
            n++;
          }
        }
        if (
          (!sco || count || (!low && high === 100 && !limit)) &&
          count * 100 >= +occupancy.value * selected.length
        )
          cols.push({ name, count, occupancy: (count * 100) / selected.length, mean: mean(sum, n) });
      }
    cols.sort(order(sortLoci));
    let observed = 0,
      length = 0,
      missing = 0,
      conflict = 0,
      withHits = 0;
    maximum = 0;
    ranking = selected
      .map((name) => {
        let count = 0,
          unknown = 0,
          n = 0,
          sum = 0;
        for (const c of cols) {
          const r = get(name, c.name),
            ok = pass(r);
          if (ok) count++;
          if (ok === null) unknown++;
          if (sco && r && +r[3] > 0) {
            observed += +r[2];
            length += +r[3];
            missing += +r[4];
            conflict += +r[5];
          }
          const v = value(name, c.name);
          if (Number.isFinite(v)) {
            maximum = Math.max(maximum, Math.abs(v));
            sum += v;
            n++;
          }
        }
        if (count) withHits++;
        return { name, count, unknown, mean: mean(sum, n) };
      })
      .sort(order(sortSamples));
    maximum = current.max ?? maximum;
    results.replaceChildren();
    stat(results, "Loci", fmt(cols.length));
    if (multi) stat(results, "Samples passing", fmt(withHits) + " / " + fmt(selected.length));
    else stat(results, "Passing loci", fmt(ranking[0]?.count || 0));
    if (sco) {
      stat(results, "Observed nt", fmt(observed));
      stat(results, "Missing", percent(missing, length));
      stat(results, "Conflict", percent(conflict, length));
    }
    if (sco) {
      add(
        results,
        "small",
        "Totals include all measured cells at retained loci. Pass rates apply the cutoffs above.",
      ).style.gridColumn = "1 / -1";
    }
    const empty = !cols.length;
    exportList.disabled = exportMatrix.disabled = empty;
    png.hidden = heat.hidden = empty || !multi;
    table.hidden = empty || !multi;
    box.hidden = table.hidden || !!current.legend || shared;
    metric.disabled = shared;
    sortLoci.disabled = shared;
    if (empty) add(results, "small", "No matching loci");
    horizontal.value = vertical.value = 0;
    info.textContent = shared
      ? "Select a cell for shared and jointly scored counts."
      : "Select a cell for details or drag across cells to narrow the matrix.";
    if (!table.hidden) {
      rankTable();
      if (box.open && !box.hidden) boxes();
      draw();
    }
  }
  function rankTable() {
    tableBody.replaceChildren();
    const t = add(tableBody, "table");
    const head = add(add(t, "thead"), "tr");
    for (const label of [
      "Sample",
      "Passing",
      "Unscored",
      "Pass rate",
      ...(current.legend ? [] : ["Mean · " + current.name]),
    ])
      add(head, "th", label);
    const body = add(t, "tbody");
    for (const r of ranking) {
      const row = add(body, "tr");
      for (const v of [
        r.name,
        fmt(r.count),
        fmt(r.unknown),
        percent(r.count, cols.length),
        ...(current.legend ? [] : [fmt(r.mean)]),
      ])
        add(row, "td", v);
    }
  }
  function boxes() {
    boxBody.replaceChildren();
    add(boxBody, "p", current.name + " · minimum, quartiles, median and maximum · measured cells only");
    const series = ranking
      .map(({ name }) => {
        const a = cols
          .map((c) => value(name, c.name))
          .filter(Number.isFinite)
          .sort((a, b) => a - b);
        if (!a.length) return null;
        return {
          name,
          q: [0, 0.25, 0.5, 0.75, 1].map((p) => {
            const i = p * (a.length - 1),
              j = Math.floor(i);
            return a[j] + (a[Math.ceil(i)] - a[j]) * (i - j);
          }),
        };
      })
      .filter(Boolean);
    const lo = series.reduce((x, s) => Math.min(x, s.q[0]), Infinity),
      hi = series.reduce((x, s) => Math.max(x, s.q[4]), -Infinity);
    const pos = (x) => (hi === lo ? 50 : (100 * (x - lo)) / (hi - lo));
    for (const { name, q } of series) {
      const row = group(boxBody, "boxrow");
      add(row, "span", name);
      const track = group(row, "whiskers");
      for (const [k, i, j] of [
        ["range", 0, 4],
        ["quartiles", 1, 3],
        ["median", 2, 2],
      ]) {
        const piece = group(track, k);
        piece.style.left = pos(q[i]) + "%";
        piece.style.width = pos(q[j]) - pos(q[i]) + "%";
      }
      add(row, "small", q.map(fmt).join(" / "));
    }
  }
  box.ontoggle = () => {
    if (box.open && !box.hidden) boxes();
  };
  function jaccard(a, b) {
    const key = a < b ? a + "\t" + b : b + "\t" + a;
    if (!cache.has(key)) {
      let both = 0,
        union = 0,
        known = 0;
      for (const c of cols) {
        const u = pass(get(a, c.name)),
          v = pass(get(b, c.name));
        if (u === null || v === null) continue;
        known++;
        if (u || v) union++;
        if (u && v) both++;
      }
      cache.set(key, { both, union, known, v: union ? (100 * both) / union : null });
    }
    return cache.get(key);
  }
  function* matrixRows() {
    const columns = shared ? ranking : cols;
    yield [shared ? "Jaccard %" : current.name, ...columns.map((c) => c.name)];
    for (const { name } of ranking)
      yield [name, ...columns.map((c) => (shared ? jaccard(name, c.name).v : value(name, c.name)))];
  }
  function draw() {
    if (heat.hidden) return;
    const columns = shared ? ranking : cols;
    const spec = shared ? { name: "Jaccard %", max: 100 } : current;
    const scale = shared ? 100 : maximum;
    const width = heat.clientWidth,
      compact = width < 620;
    const left = compact ? 78 : 146,
      right = compact ? 48 : 126;
    const dx = [17, 6, 34, 2][zoom.selectedIndex],
      dy = [26, 18, 36, 14][zoom.selectedIndex];
    const nx = Math.min(columns.length, Math.max(1, Math.floor((width - left - right) / dx)));
    const ny = Math.min(ranking.length, Math.floor(460 / dy));
    function offset(input, n, visible) {
      input.max = n - visible;
      input.parentElement.hidden = n <= visible;
      input.parentElement.firstChild.textContent =
        (input === horizontal ? "Columns " : "Rows ") +
        (+input.value + 1) +
        "–" +
        (+input.value + visible) +
        " / " +
        n;
      return +input.value;
    }
    const x0 = offset(horizontal, columns.length, nx),
      y0 = offset(vertical, ranking.length, ny);
    const cw = (width - left - right) / nx,
      top = shared ? 47 : 83;
    const { ctx, w, ink, muted, blue } = surface(canvas, top + dy * ny + 38);
    function text(str, x, y, align = "left", color = ink, limit = width) {
      ctx.fillStyle = color;
      ctx.textAlign = align;
      ctx.font = "12px Arial";
      let t = String(str);
      if (ctx.measureText(t).width > limit) {
        const n = Math.max(1, Math.floor(limit / 7) - 2);
        t = t.slice(0, Math.ceil(n / 2)) + "…" + t.slice(-Math.max(1, Math.floor(n / 2)));
      }
      ctx.fillText(t, x, y, Math.max(1, limit));
    }
    const palette = Array.from(
      { length: 101 },
      (_, i) => "rgb(" + [231 - 2.29 * i, 243 - 1.52 * i, 255 - 0.49 * i].join(",") + ")",
    );
    const color = (v) =>
      v == null
        ? "#999da5"
        : spec.legend
          ? spec.legend[v][1]
          : v < 0
            ? "#d45b43"
            : palette[Math.min(100, Math.round((100 * v) / (scale || 1)))];
    const legend = spec.legend
      ? Object.entries(spec.legend).map(([v, [k]]) => [v, k])
      : [
          ...(spec.name === "Change in nt" ? [[-1, "Loss"]] : []),
          ...[...new Set([0, scale / 2, scale])].map((v) => [v, fmt(v)]),
        ];
    legend.push([null, "NA"]);
    const gap = Math.min(104, (width - 8) / legend.length);
    for (const [i, [v, k]] of legend.entries()) {
      ctx.fillStyle = color(v);
      ctx.fillRect(i * gap, 4, 11, 11);
      text(k, 16 + i * gap, 14, "left", ink, gap - 18);
    }
    text(spec.name, 0, 36, "left", ink, left - 5);
    text("Pass", w, 36, "right", muted);
    if (!shared) text("Occupancy", 0, top - 10, "left", muted, left);
    const barWidth = compact ? 0 : 62;
    for (let i = 0; i < nx; i++) {
      const c = columns[x0 + i],
        x = left + i * cw;
      if (!shared) {
        ctx.fillStyle = blue;
        const h = c.occupancy * 0.32;
        ctx.fillRect(x, top - 6 - h, cw - 1, h);
      }
      if (!(i % Math.max(1, Math.ceil((shared ? 62 : 108) / cw))))
        text(c.name, x, top + ny * dy + 20, "left", muted, Math.min(102, w - x));
    }
    for (let j = 0; j < ny; j++) {
      const row = ranking[y0 + j],
        y = top + j * dy;
      text(row.name, 0, y + dy / 2 + 4, "left", ink, left - 9);
      for (let i = 0; i < nx; i++) {
        const c = columns[x0 + i];
        const v = shared ? jaccard(row.name, c.name).v : value(row.name, c.name);
        ctx.fillStyle = color(v);
        ctx.fillRect(left + i * cw, y, cw - (cw < 4 ? 0 : 1), dy - 2);
      }
      ctx.fillStyle = blue;
      ctx.fillRect(w - right + 9, y + dy / 2 - 3, (barWidth * row.count) / cols.length, 6);
      text(Math.round((100 * row.count) / cols.length) + "%", w, y + dy / 2 + 4, "right", ink);
    }
    note.textContent = shared
      ? "Jaccard similarity of passing loci (%) among jointly scored records. Empty union = NA."
      : "Top: occupancy. Right: fraction of retained loci passing per sample. Gray = unavailable.";
    function inspect(event, full) {
      const rect = canvas.getBoundingClientRect(),
        i = Math.floor((event.clientX - rect.left - left) / cw),
        j = Math.floor((event.clientY - rect.top - top) / dy);
      if (i < 0 || i >= nx || j < 0 || j >= ny) return;
      const a = ranking[y0 + j].name,
        c = columns[x0 + i],
        b = c.name;
      let message = a + " · " + b + " · ";
      if (shared) {
        const r = jaccard(a, b);
        message +=
          percent(r.both, r.union) +
          " · shared " +
          r.both +
          " / union " +
          r.union +
          " · jointly scored " +
          r.known;
      } else {
        const r = get(a, b),
          v = value(a, b);
        message +=
          spec.name +
          " " +
          (v == null ? "NA" : spec.legend ? spec.legend[v][0] : fmt(v)) +
          " · occupancy " +
          c.count +
          "/" +
          selected.length;
        if (full)
          message += r
            ? " · " + labels.map((k, i) => k + " " + (r[i + 2] || "—")).join(" · ")
            : " · No record";
      }
      info.textContent = message;
    }
    let anchor = null;
    const position = (e) => {
      const rect = canvas.getBoundingClientRect();
      return [Math.floor((e.clientX - rect.left - left) / cw), Math.floor((e.clientY - rect.top - top) / dy)];
    };
    function region(e) {
      const [x, y] = position(e);
      const [a, b] = anchor;
      return [
        Math.max(0, Math.min(x, a)),
        Math.max(0, Math.min(y, b)),
        Math.min(nx - 1, Math.max(x, a)),
        Math.min(ny - 1, Math.max(y, b)),
      ];
    }
    let image;
    canvas.onpointerdown = (e) => {
      if (shared || e.button !== 0) return;
      const [x, y] = position(e);
      if (x < 0 || x >= nx || y < 0 || y >= ny) return;
      anchor = [x, y];
      image = ctx.getImageData(0, 0, canvas.width, canvas.height);
      canvas.setPointerCapture(e.pointerId);
    };
    canvas.onpointermove = (e) => {
      if (!anchor) {
        inspect(e, false);
        return;
      }
      const [x, y, u, v] = region(e);
      ctx.putImageData(image, 0, 0);
      ctx.strokeStyle = ink;
      ctx.lineWidth = 2;
      ctx.strokeRect(left + x * cw, top + y * dy, (u - x + 1) * cw, (v - y + 1) * dy);
    };
    canvas.onpointercancel = () => {
      if (image) ctx.putImageData(image, 0, 0);
      anchor = image = null;
    };
    canvas.onpointerup = (e) => {
      if (!anchor) {
        inspect(e, true);
        return;
      }
      const [x, y, u, v] = region(e);
      canvas.onpointercancel();
      if (x === u && y === v) {
        inspect(e, true);
        return;
      }
      focus = {
        samples: new Set(ranking.slice(y0 + y, y0 + v + 1).map((r) => r.name)),
        loci: new Set(cols.slice(x0 + x, x0 + u + 1).map((c) => c.name)),
      };
      update();
    };
  }
  horizontal.oninput = vertical.oninput = zoom.onchange = draw;
  for (const el of [metric, mode, sortSamples, sortLoci]) el.onchange = update;
  let timer;
  for (const el of [sample, locus, min, max, nt, occupancy])
    if (el)
      el.oninput = () => {
        clearTimeout(timer);
        exportList.disabled = exportMatrix.disabled = png.disabled = true;
        timer = setTimeout(update, 120);
      };
  update();
  return draw;
}
