// Interactive map and charts. Data files are built by scripts/build_docs_data.py.
const DATA = new URL("../data/", import.meta.url);
const cache = new Map();

function load(name) {
  if (!cache.has(name)) {
    cache.set(name, fetch(new URL(name, DATA)).then((r) => {
      if (!r.ok) throw new Error(`${name}: HTTP ${r.status}`);
      return r.json();
    }));
  }
  return cache.get(name);
}

const cssColor = (name) => getComputedStyle(document.body).getPropertyValue(name).trim();

/* ---------- small DOM helpers ---------- */

function el(tag, attrs = {}, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  node.append(...children);
  return node;
}

function svg(tag, attrs = {}, text) {
  const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  if (text !== undefined) node.textContent = text;
  return node;
}

let tip;
function tooltip(node, text) {
  const show = (x, y) => {
    if (!tip || !tip.isConnected) document.body.append((tip = el("div", { class: "pg-tip", role: "status" })));
    tip.textContent = text;
    tip.hidden = false;
    const box = tip.getBoundingClientRect();
    tip.style.left = `${Math.min(x + 12, innerWidth - box.width - 8)}px`;
    tip.style.top = `${y + 16 + box.height > innerHeight ? y - box.height - 10 : y + 16}px`;
  };
  const hide = () => tip && (tip.hidden = true);
  node.setAttribute("aria-label", text.replaceAll("\n", ", "));
  node.addEventListener("pointermove", (e) => show(e.clientX, e.clientY));
  node.addEventListener("pointerleave", hide);
  node.addEventListener("focus", () => {
    const b = node.getBoundingClientRect();
    show(b.right, b.top);
  });
  node.addEventListener("blur", hide);
}

function people(value) {
  if (value === 0) return "0 people";
  if (value < 0.001) return `${value.toExponential(1)} people`;
  return `${value < 10 ? value.toPrecision(2) : Math.round(value).toLocaleString("en-US")} people`;
}

function frame(host, title, note) {
  host.replaceChildren(
    el("p", { class: "pg-chart__title" }, title),
    el("p", { class: "pg-chart__note" }, note),
  );
}

function legend(items) {
  return el("ul", { class: "pg-legend" }, ...items.map(([label, style, cls]) =>
    el("li", {}, el("i", { style: style || "", class: cls || "" }), label)));
}

function plot(host, node) {
  const box = el("div", { class: "pg-chart__plot" });
  box.append(node);
  host.append(box);
}

function dataTable(host, head, rows) {
  const body = el("tbody", {}, ...rows.map((r) => el("tr", {}, ...r.map((c) => el("td", {}, String(c))))));
  const table = el("table", {}, el("thead", {}, el("tr", {}, ...head.map((h) => el("th", {}, h)))), body);
  host.append(el("details", {}, el("summary", {}, "Show the data as a table"), el("div", { class: "pg-chart__plot" }, table)));
}

/* ---------- landing page map ---------- */

const SCENARIO_NOTES = {
  SSP3: " In SSP3, urban population starts to fall in one state after another, which empties low-density cells. Utah and North Dakota, where growth lasts longest, stand out.",
  SSP5: " In SSP5, distance stops mattering for urban growth from 2050 (beta is 0), so growth fills each city's 100 km neighborhood and shows up as discs.",
};

async function map(host) {
  const info = await load("map/map.json");
  const canvas = host.querySelector("canvas");
  const slider = host.querySelector("input[type=range]");
  const output = host.querySelector("output");
  const context = canvas.getContext("2d");
  const { width, height } = info;
  const pixels = new Map();
  let shown;
  let request = 0;

  // Each image stores urban density on the left half and rural density on the right.
  const read = (file) => {
    if (!pixels.has(file)) {
      pixels.set(file, new Promise((resolve, reject) => {
        const image = new Image();
        image.onload = () => {
          const work = new OffscreenCanvas(width * 2, height).getContext("2d", { willReadFrequently: true });
          work.drawImage(image, 0, 0);
          const { data } = work.getImageData(0, 0, width * 2, height);
          const gray = new Uint8Array(width * height * 2);
          // Values below 5 are compression noise around empty cells.
          for (let i = 0; i < gray.length; i++) gray[i] = data[i * 4] < 5 ? 0 : data[i * 4];
          resolve(gray);
        };
        image.onerror = reject;
        image.src = new URL(`map/${file}`, DATA);
      }));
    }
    return pixels.get(file);
  };

  const rgb = (name) => {
    const hex = cssColor(name);
    return [1, 3, 5].map((i) => parseInt(hex.slice(i, i + 2), 16));
  };

  const draw = (gray) => {
    const urban = rgb("--pg-urban");
    const rural = rgb("--pg-rural");
    const image = context.createImageData(width, height);
    for (let y = 0, p = 0; y < height; y++) {
      for (let x = 0; x < width; x++, p += 4) {
        const u = gray[y * width * 2 + x] / 255;
        const r = gray[y * width * 2 + width + x] / 255;
        if (u + r === 0) continue;
        // Urban prints over rural, like a second plate.
        const a = u + r * (1 - u);
        const w = u / a;
        for (let c = 0; c < 3; c++) image.data[p + c] = urban[c] * w + rural[c] * (1 - w);
        image.data[p + 3] = 255 * Math.min(1, a ** 0.85 * 1.15);
      }
    }
    context.putImageData(image, 0, 0);
  };

  const update = async () => {
    const id = ++request;
    const year = Number(slider.value);
    const scenario = host.querySelector("input[name=pg-scenario]:checked").value;
    const entry = info.frames[year === 2010 ? "base_2010" : `${scenario}_${year}`];
    output.textContent = year;
    for (const key of ["urban", "rural"]) {
      host.querySelector(`[data-total=${key}]`).textContent = `${(entry[key] / 1e6).toFixed(1)} million`;
    }
    host.querySelector("[data-pg-note]").textContent = (year > 2010 && SCENARIO_NOTES[scenario]) || "";
    const gray = await read(entry.file);
    if (id !== request) return;
    shown = gray;
    draw(gray);
  };

  slider.addEventListener("input", update);
  host.querySelectorAll("input[name=pg-scenario]").forEach((i) => i.addEventListener("change", () => {
    if (slider.value === "2010") slider.value = "2100";
    update();
  }));
  new MutationObserver(() => shown && draw(shown)).observe(document.body, {
    attributes: true, attributeFilter: ["data-md-color-scheme"],
  });
  await update();
}

/* ---------- benchmark charts ---------- */

const ERROR_CLASSES = [
  [0.001, "0.001 or less", 0.1],
  [0.1, "0.001 to 0.1", 0.28],
  [1, "0.1 to 1", 0.5],
  [10, "1 to 10", 0.75],
  [Infinity, "More than 10", 1],
];

async function errorMap(host) {
  const { states, years } = await load("benchmarks.json");
  frame(host, "Largest single-cell difference from the published grid, by state and decade",
    "People in the worst 1 km cell across urban, rural and total. States run from the largest difference to the smallest.");
  host.append(legend(ERROR_CLASSES.map(([, label, a]) => [label, `opacity:${a}`])));
  const cell = 15, left = 34, top = 4;
  const w = left + states.length * cell, h = top + years.length * cell + 18;
  const root = svg("svg", { viewBox: `0 0 ${w} ${h}`, style: "min-width:680px" });
  years.forEach((yr, row) => {
    root.append(svg("text", { x: left - 5, y: top + row * cell + 11, "text-anchor": "end", style: "font-size:9px" }, yr));
    states.forEach((s, col) => {
      const v = s.by_year[row];
      const at = { x: left + col * cell, y: top + row * cell, width: cell - 2, height: cell - 2 };
      root.append(svg("rect", { ...at, class: "pg-mark", "fill-opacity": ERROR_CLASSES.find(([max]) => v <= max)[2] }));
      const hit = svg("rect", { ...at, class: "pg-hit" });
      tooltip(hit, `${s.name}, ${yr}\n${people(v)}`);
      root.append(hit);
    });
  });
  states.forEach((s, col) => root.append(svg("text", {
    x: left + col * cell + (cell - 2) / 2, y: h - 6, "text-anchor": "middle", style: "font-size:8px",
  }, s.abbr)));
  plot(host, root);
  dataTable(host, ["State", "Cells", "Largest difference (people)", "Lowest R²", "Seconds per decade"],
    states.map((s) => [s.name, s.cells.toLocaleString("en-US"), s.worst, s.min_r2, s.seconds]));
}

function speed(host) {
  const rows = JSON.parse(host.dataset.rows);
  frame(host, "Seconds to run each benchmark suite", "Total time over all steps in the suite. Shorter is better.");
  host.append(legend([["v1.1.2", "", "pg-mute"], ["v1.2.0"]]));
  const left = 190, w = 720, band = 52, max = 80;
  const x = (v) => left + (v / max) * (w - left - 50);
  const h = rows.length * band + 24;
  const root = svg("svg", { viewBox: `0 0 ${w} ${h}`, style: "min-width:520px" });
  for (const t of [0, 20, 40, 60, 80]) {
    root.append(svg("line", { x1: x(t), x2: x(t), y1: 0, y2: h - 20, class: "pg-grid" }));
    root.append(svg("text", { x: x(t), y: h - 5, "text-anchor": "middle" }, t));
  }
  rows.forEach(([name, before, after], i) => {
    const y = i * band + 6;
    root.append(svg("text", { x: left - 10, y: y + 23, "text-anchor": "end", class: "pg-strong" }, name));
    [[before, "pg-mark--mute", "v1.1.2"], [after, "pg-mark", "v1.2.0"]].forEach(([v, cls, label], j) => {
      const top = y + j * 19, end = x(v), r = Math.min(4, end - left);
      const bar = svg("path", { class: cls, d: `M${left} ${top}H${end - r}Q${end} ${top} ${end} ${top + r}V${top + 17 - r}Q${end} ${top + 17} ${end - r} ${top + 17}H${left}Z` });
      tooltip(bar, `${name}\n${label}: ${v} s`);
      root.append(bar, svg("text", { x: end + 6, y: top + 13 }, v));
    });
  });
  plot(host, root);
}

async function runtime(host) {
  const { states } = await load("benchmarks.json");
  frame(host, "Median seconds to downscale one decade, by state size",
    "Urban, rural and total outputs for one state. Both axes are logarithmic.");
  const w = 720, h = 330, left = 46, bottom = 40;
  const lx = (v) => left + ((Math.log10(v) - 2) / 4.4) * (w - left - 14);
  const ly = (v) => h - bottom - ((Math.log10(v) + 1.5) / 3.1) * (h - bottom - 10);
  const root = svg("svg", { viewBox: `0 0 ${w} ${h}`, style: "min-width:520px" });
  for (const [v, label] of [[0.1, "0.1 s"], [1, "1 s"], [10, "10 s"]]) {
    root.append(svg("line", { x1: left, x2: w, y1: ly(v), y2: ly(v), class: "pg-grid" }));
    root.append(svg("text", { x: left - 6, y: ly(v) + 4, "text-anchor": "end" }, label));
  }
  for (const [v, label] of [[100, "100"], [1e3, "1,000"], [1e4, "10,000"], [1e5, "100,000"], [1e6, "1,000,000"]]) {
    root.append(svg("text", { x: Math.max(lx(v), left + 8), y: h - 20, "text-anchor": "middle" }, label));
  }
  root.append(svg("text", { x: (left + w) / 2, y: h - 3, "text-anchor": "middle" }, "1 km cells in the state"));
  const named = { "District of Columbia": [0, -10, "middle"], Alaska: [-9, 4, "end"], California: [0, -10, "middle"], Utah: [-9, -3, "end"], Texas: [9, 4, "start"], Vermont: [0, -10, "middle"] };
  for (const s of states) {
    const at = { cx: lx(s.cells), cy: ly(s.seconds) };
    const dot = svg("circle", { ...at, r: 5, class: "pg-mark", stroke: "var(--pg-surface)", "stroke-width": 1.5 });
    tooltip(dot, `${s.name}\n${s.cells.toLocaleString("en-US")} cells\n${s.seconds.toFixed(2)} s per decade`);
    root.append(dot);
    if (named[s.name]) {
      const [dx, dy, anchor] = named[s.name];
      root.append(svg("text", { x: at.cx + dx, y: at.cy + dy, "text-anchor": anchor }, s.name));
    }
  }
  plot(host, root);
}

/* ---------- sensitivity charts ---------- */

const FACTORS = {
  alpha_urban: "Urban alpha",
  beta_urban: "Urban beta",
  alpha_rural: "Rural alpha",
  beta_rural: "Rural beta",
  kernel_distance_km: "Neighborhood radius",
  urban_decadal_rate: "Urban growth rate",
  rural_decadal_rate: "Rural growth rate",
  mask_strength: "Mask strength",
  buffer_pop_mult: "Neighboring population",
};

async function explorer(host) {
  const g = await load("gsa.json");
  frame(host, "Which factors drive each outcome",
    "Each cell is a Sobol index: the share of an outcome's variance linked to a factor. Point at a cell for its 95% confidence interval.");
  const pick = (label, options, value) => {
    const select = el("select", {}, ...options.map(([v, t]) => el("option", v === value ? { value: v, selected: "" } : { value: v }, t)));
    return [el("label", {}, el("span", {}, label), select), select];
  };
  const [metricBox, metric] = pick("Outcome", g.metrics.map((m, i) => [String(i), m.label]), "0");
  const [decadeBox, decade] = pick("Year", g.decades.map((d, i) => [String(i), String(d)]), String(g.decades.length - 1));
  const [indexBox, index] = pick("Index", [["ST", "Total effect, with interactions (ST)"], ["S1", "Direct effect only (S1)"]], "ST");
  const body = el("tbody");
  const table = el("table", { class: "pg-heat" },
    el("thead", {}, el("tr", {}, el("th", { scope: "col" }, ""), ...g.states.map((s) => el("th", { scope: "col" }, s)))), body);
  host.append(el("div", { class: "pg-controls" }, metricBox, decadeBox, indexBox));
  plot(host, table);
  const nm = g.metrics.length, nd = g.decades.length, nf = g.factors.length;
  const render = () => {
    const key = index.value;
    body.replaceChildren(...g.factors.map((f, fi) => el("tr", {}, el("th", { scope: "row" }, FACTORS[f.id]),
      ...g.states.map((s, si) => {
        const at = ((si * nm + Number(metric.value)) * nd + Number(decade.value)) * nf + fi;
        const v = g[key][at] / g.scale, ci = g[`${key}_conf`][at] / g.scale;
        const shade = Math.max(0, Math.min(1, v));
        const td = el("td", { style: `--v:${shade.toFixed(3)}`, class: shade > 0.72 ? "pg-dark" : "" }, v < 0.005 ? "0" : v.toFixed(2));
        tooltip(td, `${s}: ${FACTORS[f.id]}\n${key} = ${v.toFixed(3)} ± ${ci.toFixed(3)}`);
        td.removeAttribute("aria-label");
        return td;
      }))));
  };
  [metric, decade, index].forEach((s) => s.addEventListener("change", render));
  render();
}

async function additive(host) {
  const g = await load("gsa.json");
  const ids = ["footprint_urban", "redistribution_total", "entropy_total", "gini_total", "top1pct_share_total", "centroid_shift_km_total", "morans_i_total", "urb_rur_corr"];
  frame(host, "How much of each outcome depends on factors acting together, 2100",
    "Average share of variance over the eight states. Direct effects are the sum of first-order indices; the rest comes from interactions.");
  host.append(legend([["Direct effects", "", "pg-mute"], ["Interactions"]]));
  const left = 225, w = 720, band = 28, h = ids.length * band + 22;
  const x = (v) => left + v * (w - left - 20);
  const root = svg("svg", { viewBox: `0 0 ${w} ${h}`, style: "min-width:520px" });
  for (const t of [0, 0.25, 0.5, 0.75, 1]) {
    root.append(svg("line", { x1: x(t), x2: x(t), y1: 0, y2: h - 20, class: "pg-grid" }));
    root.append(svg("text", { x: x(t), y: h - 5, "text-anchor": "middle" }, `${t * 100}%`));
  }
  ids.forEach((id, i) => {
    const label = g.metrics.find((m) => m.id === id).label;
    const direct = g.additive_2100[id], y = i * band + 4;
    root.append(svg("text", { x: left - 10, y: y + 14, "text-anchor": "end", class: "pg-strong" }, label));
    const a = svg("rect", { x: x(0), y, width: x(direct) - x(0) - 1, height: 20, class: "pg-mark--mute" });
    const b = svg("rect", { x: x(direct) + 1, y, width: x(1) - x(direct) - 1, height: 20, class: "pg-mark" });
    const text = `${label}\nDirect: ${(direct * 100).toFixed(0)}%\nInteractions: ${((1 - direct) * 100).toFixed(0)}%`;
    tooltip(a, text);
    tooltip(b, text);
    root.append(a, b, svg("text", { x: x(1) - 6, y: y + 14, "text-anchor": "end", style: "fill:var(--pg-on-seq);font-weight:700" }, `${((1 - direct) * 100).toFixed(0)}%`));
  });
  plot(host, root);
}

/* ---------- start ---------- */

const CHARTS = { "error-map": errorMap, speed, runtime, explorer, additive };

function start() {
  if (tip) tip.hidden = true;
  if (window.renderMathInElement) {
    window.renderMathInElement(document.body, {
      delimiters: [
        { left: "\\(", right: "\\)", display: false },
        { left: "\\[", right: "\\]", display: true },
      ],
      ignoredClasses: ["highlight", "doc-signature"],
    });
  }
  const jobs = [...document.querySelectorAll("[data-pg-map]")].map((n) => [n, map])
    .concat([...document.querySelectorAll("[data-pg-chart]")].map((n) => [n, CHARTS[n.dataset.pgChart]]));
  for (const [node, build] of jobs) {
    if (node.dataset.ready) continue;
    node.dataset.ready = "true";
    Promise.resolve().then(() => build(node)).catch((error) => {
      console.error(error);
      if (node.dataset.pgChart) node.textContent = "This chart could not load. Reload the page to try again.";
    });
  }
}

if (window.document$) window.document$.subscribe(start);
else start();
