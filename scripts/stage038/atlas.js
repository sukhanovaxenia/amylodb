"use strict";
const byId = (id) => document.getElementById(id);
const fmt = (n) => n.toLocaleString("en-US");
const word = (s) => (s || "").replaceAll("_", " ");
const pct = (n, total) => (total ? ((100 * n) / total).toFixed(1) + "%" : "—");
function el(tag, content = "", cls = "") {
  const e = document.createElement(tag);
  if (content !== "") e.textContent = content;
  if (cls) e.className = cls;
  return e;
}
function anchor(title, url) {
  const a = el("a", title);
  a.href = url;
  return a;
}
function button(title, fn, cls = "") {
  const b = el("button", title, cls);
  b.type = "button";
  b.onclick = fn;
  return b;
}
function select(label, choices) {
  const s = el("select", "", "selector");
  s.setAttribute("aria-label", label);
  for (const [v, t] of choices) {
    const o = el("option", t);
    o.value = v;
    s.append(o);
  }
  return s;
}
const nodes = Object.values(db.nodes);
const nodeById = new Map(nodes.map((n) => [n.id, n]));
const names = (n) => n.gene_name || n.protein_name || n.uniprot_id || n.id;
const kind = (n) =>
  n.level === "region"
    ? "region"
    : n.provenance === "reference"
      ? "partner"
      : "protein";
const categories = {
  protein: "Protein",
  region: "Region",
  partner: "STRING partner",
};
const colors = { protein: "#096965", region: "#ad703c", partner: "#746397" };
const edgeNames = {
  interaction: "STRING association",
  belongs_to: "Parent / region",
  co_mention: "Shared publication",
};
const outcomeName = (s) =>
  s === "llps" ? "LLPS" : s === "tht_response" ? "ThT response" : word(s);
const assays = (n) =>
  n.level === "protein" && n.provenance !== "reference"
    ? db.assays[n.uniprot_id] || []
    : [];
for (const n of nodes) {
  n.links = [];
  n.type = kind(n);
  n.cx = n.xy[0];
  n.cy = n.xy[1];
}
const edges = db.edges.map((e) => {
  const a = nodeById.get(e.source),
    b = nodeById.get(e.target);
  a.links.push([b, e]);
  if (a !== b) b.links.push([a, e]);
  return { a, b, e };
});
const searchRows = nodes.map((n) => ({
  n,
  exact: [n.id, n.uniprot_id, n.gene_name, n.protein_name, n.string_id]
    .filter(Boolean)
    .map((s) => s.toLowerCase()),
  text: [
    n.id,
    n.uniprot_id,
    n.gene_name,
    n.protein_name,
    n.string_id,
    ...(n.pdb || []),
    ...(n.pmids || []),
    ...assays(n).flatMap((a) => [
      a.related_structure,
      a.assay_pmid,
      a.observation_id,
    ]),
  ]
    .filter(Boolean)
    .join(" ")
    .toLowerCase(),
}));
const subjects = nodes
  .filter((n) => n.type === "protein")
  .sort((a, b) => b.links.length - a.links.length || a.id.localeCompare(b.id));
const canvas = byId("canvas"),
  ctx = canvas.getContext("2d");
const view = { x: 0, y: 0, k: 1 },
  size = { w: 1, h: 1, base: 1 };
let focused = null,
  opened = null,
  hover = null,
  frame = 0,
  motion = 0,
  displayStats = false;
const [left, topEdge, right, bottom] = db.layout.bounds;
function screen(n) {
  return [
    (n.cx - view.x) * view.k + size.w / 2,
    (n.cy - view.y) * view.k + size.h / 2,
  ];
}
function scaleBounds(k) {
  return Math.max(size.base * 0.6, Math.min(size.base * 220, k));
}
function drawSoon() {
  if (!frame)
    frame = requestAnimationFrame(() => {
      frame = 0;
      render();
    });
}
function home(animate = true) {
  const x = (left + right) / 2,
    y = (topEdge + bottom) / 2;
  move(x, y, size.base, animate);
}
function move(x, y, k, animate = true) {
  cancelAnimationFrame(motion);
  k = scaleBounds(k);
  if (
    !animate ||
    window.matchMedia("(prefers-reduced-motion: reduce)").matches
  ) {
    Object.assign(view, { x, y, k });
    drawSoon();
    return;
  }
  const start = performance.now(),
    from = { ...view };
  function step(t) {
    const u = Math.min(1, (t - start) / 420),
      ease = 1 - Math.pow(1 - u, 3);
    view.x = from.x + (x - from.x) * ease;
    view.y = from.y + (y - from.y) * ease;
    view.k = from.k * Math.pow(k / from.k, ease);
    drawSoon();
    if (u < 1) motion = requestAnimationFrame(step);
  }
  motion = requestAnimationFrame(step);
}
function resize() {
  if (displayStats) return;
  const box = canvas.getBoundingClientRect();
  if (!box.width || !box.height) return;
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  if (size.w === box.width && size.h === box.height && size.dpr === dpr) return;
  size.dpr = dpr;
  const old = size.base,
    first = size.w === 1,
    relative = view.k / old;
  size.w = box.width;
  size.h = box.height;
  size.base = Math.max(
    0.02,
    Math.min(
      (size.w - 38) / (right - left || 1),
      (size.h - 84) / (bottom - topEdge || 1),
    ),
  );
  canvas.width = Math.round(size.w * dpr);
  canvas.height = Math.round(size.h * dpr);
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  if (first) home(false);
  else {
    cancelAnimationFrame(motion);
    view.k = scaleBounds(relative * size.base);
    drawSoon();
  }
}
function rNode(n) {
  const z = view.k / size.base;
  return Math.min(
    7,
    (n.type === "protein" ? 1.9 : n.type === "partner" ? 1.35 : 1.02) *
      Math.max(0.82, Math.pow(z, 0.28)) +
      Math.log1p(n.links.length) * 0.28,
  );
}
function visible(x, y, m = 14) {
  return x >= -m && y >= -m && x <= size.w + m && y <= size.h + m;
}
function textLabel(n, priority, occupied) {
  const [x, y] = screen(n);
  if (!visible(x, y, -4)) return;
  let label = names(n);
  if (label.length > 23) label = label.slice(0, 21) + "…";
  ctx.font = (priority ? "600 " : "500 ") + "11px system-ui";
  const w = ctx.measureText(label).width + 8;
  let l = x + 8,
    t = y - 13;
  if (l + w > size.w - 4) l = x - 9 - w;
  if (
    !priority &&
    (l < 4 ||
      t < 42 ||
      t > size.h - 36 ||
      occupied.some(
        ([a, b, c]) => l < a + c && l + w > a && t < b + 17 && t + 17 > b,
      ))
  )
    return;
  occupied.push([l, t, w]);
  ctx.fillStyle = priority ? "#163e49" : "rgba(248,250,248,.88)";
  ctx.fillRect(l, t, w, 16);
  ctx.textAlign = "left";
  ctx.fillStyle = priority ? "white" : "#324951";
  ctx.fillText(label, l + 4, t + 12);
}
function render() {
  if (displayStats) return;
  ctx.clearRect(0, 0, size.w, size.h);
  const focus = hover || focused;
  const nearby = focus
    ? new Set([focus, ...focus.links.map(([n]) => n)])
    : null;
  ctx.lineWidth = 0.65;
  ctx.strokeStyle = nearby ? "rgba(75,109,117,.12)" : "rgba(59,95,107,.26)";
  ctx.beginPath();
  for (const { a, b } of edges) {
    const [x, y] = screen(a),
      [u, v] = screen(b);
    if (
      Math.max(x, u) < 0 ||
      Math.min(x, u) > size.w ||
      Math.max(y, v) < 0 ||
      Math.min(y, v) > size.h
    )
      continue;
    ctx.moveTo(x, y);
    ctx.lineTo(u, v);
  }
  ctx.stroke();
  if (focus) {
    ctx.beginPath();
    const [x, y] = screen(focus);
    for (const [n] of focus.links) {
      const [u, v] = screen(n);
      ctx.moveTo(x, y);
      ctx.lineTo(u, v);
    }
    ctx.strokeStyle = "#48857ea6";
    ctx.lineWidth = 1.1;
    ctx.stroke();
  }
  for (const type of ["region", "partner", "protein"]) {
    ctx.fillStyle = colors[type];
    ctx.beginPath();
    for (const n of nodes) {
      if (n.type !== type) continue;
      const [x, y] = screen(n);
      if (!visible(x, y)) continue;
      const rad = rNode(n);
      ctx.moveTo(x + rad, y);
      ctx.arc(x, y, rad, 0, Math.PI * 2);
    }
    ctx.fill();
  }
  if (db.layout.isolates) {
    const bx = (db.layout.band_x - view.x) * view.k + size.w / 2 - 5,
      by = (topEdge - view.y) * view.k + size.h / 2;
    if (bx >= 0 && bx < size.w && by >= 32 && by < size.h) {
      ctx.font = "10px ui-monospace, monospace";
      ctx.textAlign = "left";
      ctx.fillStyle = "#455a65";
      ctx.fillText("Unlinked records", Math.min(bx, size.w - 92), by - 8);
    }
  }
  const occupied = [];
  if (focus) {
    const [x, y] = screen(focus);
    ctx.beginPath();
    ctx.arc(x, y, Math.max(7, rNode(focus) + 4), 0, Math.PI * 2);
    ctx.strokeStyle = "#173e44";
    ctx.lineWidth = 2;
    ctx.stroke();
    textLabel(focus, true, occupied);
  }
  const z = view.k / size.base,
    labelLimit = Math.max(5, Math.min(22, Math.floor(size.w / 85)));
  const toLabel = focus
    ? [...focus.links.map(([n]) => n), ...subjects]
    : subjects;
  for (const n of toLabel) {
    if (occupied.length >= labelLimit) break;
    if (n !== focus && (z > 2 || n.links.length >= 12))
      textLabel(n, false, occupied);
  }
  byId("zoomRead").textContent = (z < 10 ? z.toFixed(1) : Math.round(z)) + "×";
}
function point(ev) {
  const b = canvas.getBoundingClientRect();
  return [ev.clientX - b.left, ev.clientY - b.top];
}
function hit(x, y) {
  if (focused) {
    const [px, py] = screen(focused);
    if (Math.hypot(x - px, y - py) < 3) return focused;
  }
  let best = null,
    bestDist = Infinity;
  for (const n of nodes) {
    const [a, b] = screen(n);
    const d = (x - a) ** 2 + (y - b) ** 2;
    if (d <= Math.max(5, rNode(n) + 2) ** 2 && d < bestDist) {
      best = n;
      bestDist = d;
    }
  }
  return best;
}
function zoomAt(x, y, factor) {
  cancelAnimationFrame(motion);
  const before = view.k,
    after = scaleBounds(before * factor);
  view.x += (x - size.w / 2) * (1 / before - 1 / after);
  view.y += (y - size.h / 2) * (1 / before - 1 / after);
  view.k = after;
  drawSoon();
}
const pointers = new Map();
let start = null,
  moved = false;
canvas.addEventListener("pointerdown", (ev) => {
  hideMatches();
  cancelAnimationFrame(motion);
  hover = null;
  const p = point(ev);
  pointers.set(ev.pointerId, p);
  canvas.setPointerCapture(ev.pointerId);
  if (pointers.size === 1) {
    start = p;
    moved = false;
  } else moved = true;
});
canvas.addEventListener("pointermove", (ev) => {
  const p = point(ev);
  if (!pointers.has(ev.pointerId)) {
    hover = hit(...p);
    canvas.style.cursor = hover ? "pointer" : "grab";
    drawSoon();
    return;
  }
  const previous = pointers.get(ev.pointerId);
  pointers.set(ev.pointerId, p);
  if (pointers.size === 1) {
    if (Math.hypot(p[0] - start[0], p[1] - start[1]) > 3) moved = true;
    if (moved) {
      view.x -= (p[0] - previous[0]) / view.k;
      view.y -= (p[1] - previous[1]) / view.k;
    }
  } else if (pointers.size === 2) {
    const other = [...pointers.entries()].find(
      ([id]) => id !== ev.pointerId,
    )[1];
    const oldDist = Math.hypot(previous[0] - other[0], previous[1] - other[1]);
    const newDist = Math.hypot(p[0] - other[0], p[1] - other[1]);
    if (oldDist > 1 && newDist > 1) {
      const x = (previous[0] + other[0]) / 2,
        y = (previous[1] + other[1]) / 2;
      zoomAt(x, y, newDist / oldDist);
      view.x -= (p[0] - previous[0]) / (2 * view.k);
      view.y -= (p[1] - previous[1]) / (2 * view.k);
    }
  }
  drawSoon();
});
canvas.addEventListener("pointerup", (ev) => {
  if (!pointers.delete(ev.pointerId)) return;
  if (!moved) {
    const n = hit(...point(ev));
    if (n) openRecord(n);
  }
  if (pointers.size === 0) start = null;
});
canvas.addEventListener("pointercancel", (ev) => {
  pointers.delete(ev.pointerId);
  moved = true;
});
canvas.addEventListener("pointerleave", () => {
  hover = null;
  drawSoon();
});
canvas.addEventListener(
  "wheel",
  (ev) => {
    ev.preventDefault();
    hover = null;
    zoomAt(
      ...point(ev),
      Math.exp(
        -Math.max(
          -180,
          Math.min(180, ev.deltaY * (ev.deltaMode === 1 ? 16 : 1)),
        ) * 0.0025,
      ),
    );
  },
  { passive: false },
);
byId("plus").onclick = () => zoomAt(size.w / 2, size.h / 2, 1.6);
byId("minus").onclick = () => zoomAt(size.w / 2, size.h / 2, 1 / 1.6);
function syncFocus() {
  const b = byId("focusOpen");
  b.hidden = !focused || !!opened;
  if (focused) b.textContent = "Open " + names(focused) + " →";
}
function clearDetails() {
  opened = null;
  byId("detail").hidden = true;
  syncFocus();
}
function reset() {
  clearDetails();
  focused = hover = null;
  syncFocus();
  byId("query").value = "";
  hideMatches();
  if (location.hash) history.replaceState(null, "", "#network");
  resize();
  home();
}
byId("fit").onclick = reset;
function focusNode(n) {
  focused = n;
  hover = null;
  resize();
  move(n.cx, n.cy, Math.max(size.base * 9, Math.min(view.k, size.base * 32)));
  syncFocus();
  byId("live").textContent =
    "Focused " + names(n) + ". Click the highlighted node to open its record.";
}
byId("focusOpen").onclick = () => {
  if (focused) openRecord(focused);
};
function selectForZoom(n) {
  clearDetails();
  if (location.hash !== "#network") history.replaceState(null, "", "#network");
  focusNode(n);
}
const query = byId("query");
let results = [],
  active = -1,
  limit = 15;
function hideMatches() {
  byId("results").hidden = true;
  query.setAttribute("aria-expanded", "false");
  query.removeAttribute("aria-activedescendant");
}
function ranked(q) {
  return searchRows
    .filter((r) => r.text.includes(q))
    .map((r) => ({
      n: r.n,
      rank:
        r.n.id.toLowerCase() === q
          ? -2
          : r.exact.includes(q)
            ? r.n.type === "protein"
              ? 0
              : r.n.type === "partner"
                ? 1
                : 2
            : 3,
    }))
    .sort(
      (a, b) =>
        a.rank - b.rank ||
        b.n.links.length - a.n.links.length ||
        a.n.id.localeCompare(b.n.id),
    );
}
function matches() {
  const menu = byId("matches");
  menu.replaceChildren();
  if (!query.value.trim()) {
    hideMatches();
    return;
  }
  byId("results").hidden = false;
  query.setAttribute("aria-expanded", "true");
  byId("matchStatus").textContent = results.length
    ? fmt(results.length) + " matching records"
    : "No matching records";
  results.slice(0, limit).forEach(({ n }, i) => {
    const b = button(names(n), () => choose(n));
    b.id = "match-" + i;
    b.setAttribute("role", "option");
    b.setAttribute("aria-selected", String(i === active));
    b.append(
      el(
        "div",
        categories[n.type] + " · " + (n.uniprot_id || n.id) + " · " + n.id,
        "meta",
      ),
    );
    menu.append(b);
  });
  byId("more").hidden = results.length <= limit;
  if (active >= 0) {
    query.setAttribute("aria-activedescendant", "match-" + active);
    byId("match-" + active)?.scrollIntoView?.({ block: "nearest" });
  } else query.removeAttribute("aria-activedescendant");
}
function choose(n) {
  selectForZoom(n);
  hideMatches();
  canvas.focus({ preventScroll: true });
}
query.oninput = () => {
  limit = 15;
  active = -1;
  const q = query.value.trim().toLowerCase();
  if (!q) {
    reset();
    return;
  }
  results = ranked(q);
  matches();
  if (!results.length) {
    focused = hover = null;
    syncFocus();
    drawSoon();
    return;
  }
  if (
    results.length === 1 ||
    (results[0]?.rank <= 1 && results[1]?.rank !== results[0].rank)
  )
    selectForZoom(results[0].n);
};
byId("more").onclick = () => {
  limit += 30;
  matches();
};
query.onfocus = () => {
  if (query.value) matches();
};
query.onkeydown = (e) => {
  if (e.key === "ArrowDown" || e.key === "ArrowUp") {
    e.preventDefault();
    if (!results.length) return;
    active = Math.max(
      0,
      Math.min(results.length - 1, active + (e.key === "ArrowDown" ? 1 : -1)),
    );
    limit = Math.max(limit, active + 1);
    matches();
  } else if (e.key === "Enter" && results.length) {
    e.preventDefault();
    choose(results[Math.max(0, active)].n);
  } else if (e.key === "Escape") hideMatches();
};
document.addEventListener("pointerdown", (e) => {
  if (!e.target.closest(".search")) hideMatches();
});
canvas.onkeydown = (e) => {
  if (e.key === "Enter" && focused) openRecord(focused);
  else if (e.key === "+" || e.key === "=") byId("plus").click();
  else if (e.key === "-") byId("minus").click();
  else if (e.key === "Home") reset();
  else if (
    ["ArrowUp", "ArrowDown", "ArrowLeft", "ArrowRight"].includes(e.key)
  ) {
    e.preventDefault();
    cancelAnimationFrame(motion);
    view.x += (({ ArrowLeft: -1, ArrowRight: 1 }[e.key] || 0) * 60) / view.k;
    view.y += (({ ArrowUp: -1, ArrowDown: 1 }[e.key] || 0) * 60) / view.k;
    drawSoon();
  }
};
function openRecord(n) {
  hideMatches();
  const hash = "#record/" + encodeURIComponent(n.id);
  if (location.hash !== hash) location.hash = hash;
  else showCard(n);
}
function showCard(n) {
  opened = n;
  const card = byId("detail");
  card.hidden = false;
  card.replaceChildren();
  const top = el("div", "", "cardtop");
  const close = button(
    "×",
    () => {
      history.replaceState(null, "", "#network");
      clearDetails();
      focusNode(n);
      canvas.focus();
    },
    "x",
  );
  close.setAttribute("aria-label", "Close record details");
  top.append(el("span", categories[n.type], "eyeline"), close);
  card.append(
    top,
    el("h2", names(n)),
    el(
      "p",
      [n.protein_name !== names(n) ? n.protein_name : "", n.organism]
        .filter(Boolean)
        .join(" · "),
      "sub",
    ),
    el("p", n.id, "meta"),
  );
  if (n.uniprot_id)
    card.append(
      anchor(
        n.uniprot_id,
        "https://www.uniprot.org/uniprotkb/" + encodeURIComponent(n.uniprot_id),
      ),
    );
  if (n.string_id) card.append(el("p", n.string_id, "meta"));
  if (n.source_db) {
    card.append(
      el("h3", "Catalogue evidence"),
      el(
        "p",
        n.is_amyloid === true
          ? "Amyloidogenic"
          : n.is_amyloid === false
            ? "Non-amyloidogenic"
            : "Candidate",
      ),
      el("p", n.source_db, "sub"),
    );
  }
  if (
    n.type === "region" &&
    Number(n.start) > 0 &&
    Number(n.end) >= Number(n.start)
  )
    card.append(el("p", "Region " + n.start + "–" + n.end + " aa"));
  if (n.pdb?.length) {
    card.append(el("h3", "Deposited structures"));
    for (const pdb of n.pdb)
      card.append(
        anchor(
          pdb,
          "https://www.rcsb.org/structure/" + encodeURIComponent(pdb),
        ),
        " ",
      );
  }
  const as = assays(n);
  if (as.length) {
    card.append(el("h3", "Experimental observations"));
    for (const a of as) {
      const d = el("div", "", "study");
      d.append(
        el("strong", a.observation_id),
        el("span", outcomeName(a.endpoint) + " · " + word(a.label)),
        el("small", a.locator || "", "sub"),
      );
      if (/^\d+$/.test(a.assay_pmid))
        d.append(
          anchor(
            "PMID " + a.assay_pmid,
            "https://pubmed.ncbi.nlm.nih.gov/" + a.assay_pmid + "/",
          ),
        );
      else if (a.reference) d.append(el("small", a.reference));
      card.append(d);
    }
  }
  const pmids = (n.pmids || []).filter((s) => /^\d+$/.test(s));
  if (pmids.length) {
    const d = el("details");
    d.append(el("summary", fmt(pmids.length) + " source publications"));
    for (const pmid of pmids)
      d.append(
        anchor(pmid, "https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/"),
        " ",
      );
    card.append(d);
  }
  card.append(el("h3", "Linked records · " + fmt(n.links.length)));
  const links = el("div");
  card.append(links);
  const sorted = [...n.links].sort(
    (a, b) =>
      (b[1].combined_score || 0) - (a[1].combined_score || 0) ||
      a[0].id.localeCompare(b[0].id),
  );
  let limit = 0;
  function add() {
    for (const [other, e] of sorted.slice(limit, limit + 15)) {
      const b = button(names(other), () => openRecord(other), "relrow");
      b.append(
        el(
          "span",
          edgeNames[e.kind] +
            (e.kind === "interaction"
              ? " · STRING " + e.version + " · " + e.combined_score + "/1000"
              : e.kind === "co_mention"
                ? " · PMID " + e.key
                : ""),
          "meta",
        ),
      );
      links.append(b);
    }
    limit += 15;
    more.hidden = limit >= sorted.length;
  }
  const more = button("Show more connections", add, "selector");
  card.append(more);
  add();
  focusNode(n);
  card.scrollTop = 0;
  document.title = names(n) + " · AmyloDB";
}
function panel(grid, title, description, wide = false) {
  const s = el("section", "", "panel" + (wide ? " wide" : ""));
  s.append(el("h2", title), el("p", description));
  grid.append(s);
  return s;
}
function bars(parent, rows, total, tones = []) {
  rows.forEach(([label, n], i) => {
    const line = el("div", "", "barrow");
    const track = el("span", "", "bar"),
      ink = el("i");
    ink.style.width = pct(n, total);
    if (tones[i]) ink.style.background = tones[i];
    track.append(ink);
    line.append(
      el("span", label),
      track,
      el("span", fmt(n) + " · " + pct(n, total), "number"),
    );
    parent.append(line);
  });
}
function table(parent, header, rows) {
  const wrap = el("div", "", "tablewrap"),
    t = el("table"),
    head = t.createTHead().insertRow();
  for (const h of header) {
    const th = el("th", h);
    th.scope = "col";
    head.append(th);
  }
  const body = t.createTBody();
  for (const values of rows) {
    const row = body.insertRow();
    for (const v of values) row.append(el("td", v));
  }
  wrap.append(t);
  parent.append(wrap);
}
function showStats() {
  const grid = byId("statsContent");
  if (grid.children.length) return;
  grid.className = "statgrid";
  const s = db.stats;
  const a = panel(
    grid,
    "Amyloidogenicity",
    "Catalogue labels for the selected record level. A protein may be represented by several experimental regions.",
  );
  const scope = select("Record level", [
    ["all", "All catalogue records"],
    ["protein", "Protein-level records"],
    ["region", "Region-level records"],
    ["accession", "Distinct protein accessions"],
  ]);
  const summary = el("p", "", "statvalue"),
    chart = el("div");
  a.append(scope, summary, chart);
  function update() {
    const distinct = scope.value === "accession";
    const src =
      scope.value === "all"
        ? Object.values(s.amyloid)
        : [distinct ? s.accessions : s.amyloid[scope.value] || {}];
    const states = ["Amyloidogenic", "Non-amyloidogenic", "Candidate"];
    if (distinct && s.accessions["Mixed labels"]) states.push("Mixed labels");
    const rows = states.map((k) => [
      k,
      src.reduce((n, r) => n + (r[k] || 0), 0),
    ]);
    const total = rows.reduce((n, r) => n + r[1], 0);
    summary.textContent = distinct
      ? fmt(total) +
        " distinct UniProt accessions · " +
        fmt(s.omitted) +
        " protein-level records without an accession in standard format omitted"
      : fmt(total) + " catalogue records";
    chart.replaceChildren();
    bars(chart, rows, total, ["#0b7169", "#b77645", "#776493"]);
  }
  scope.onchange = update;
  update();
  const refs = panel(
    grid,
    "Catalogue sources",
    "Each catalogue record contributes once to its recorded source.",
  );
  const total = s.sources.reduce((a, r) => a + r[1], 0);
  table(
    refs,
    ["Source", "Records", "Share"],
    s.sources.map(([k, n]) => [k, fmt(n), pct(n, total)]),
  );
  const c = panel(
    grid,
    "Condensate classes",
    "A DrLLPS entry can have several condensate terms. Each bar shows the share of distinct entries in the selected cohort carrying that term.",
    true,
  );
  if (s.drllps) {
    const ds = select("DrLLPS cohort", [
      ["shared", "AmyloDB candidate overlap"],
      ["all", "All DrLLPS entries"],
    ]);
    const metrics = el("p", "", "statvalue"),
      terms = el("div"),
      role = el("div"),
      termsToggle = button(
        "",
        () => {
          expanded = !expanded;
          paint();
        },
        "selector",
      );
    let expanded = false;
    c.append(ds, metrics, terms, termsToggle, el("h3", "DrLLPS roles"), role);
    function paint() {
      const cohort = s.drllps[ds.value];
      metrics.textContent =
        fmt(cohort.total) +
        " distinct DrLLPS entries · " +
        fmt(cohort.terms.length) +
        " annotated condensate terms";
      terms.replaceChildren();
      const listed = expanded ? cohort.terms : cohort.terms.slice(0, 8);
      bars(terms, listed, cohort.total);
      termsToggle.hidden = cohort.terms.length <= 8;
      termsToggle.textContent = expanded
        ? "Show top 8 terms"
        : "Show all " + cohort.terms.length + " terms";
      termsToggle.setAttribute("aria-expanded", String(expanded));
      role.replaceChildren();
      table(
        role,
        ["Role", "Entries", "Share"],
        ["Scaffold", "Regulator", "Client"].map((k) => [
          k === "Client" ? "Potential client" : k,
          fmt(cohort.roles[k] || 0),
          pct(cohort.roles[k] || 0, cohort.total),
        ]),
      );
    }
    ds.onchange = () => {
      expanded = false;
      paint();
    };
    paint();
    const src = el("p", "", "source");
    src.append(
      "Source: ",
      anchor(
        "DrLLPS literature catalogue",
        "https://doi.org/10.1093/nar/gkz1027",
      ),
      ". Overlap uses an exact UniProt accession match to AmyloDB condensate candidates. Membership alone does not establish self-LLPS.",
    );
    c.append(src);
  } else
    c.append(
      el(
        "p",
        "DrLLPS class frequencies require the companion CondensateDB snapshot.",
        "sub",
      ),
    );
  const obs = panel(
    grid,
    "Condensate assays",
    "Curated AmyloDB outcomes are counted separately for each material, endpoint and label.",
  );
  const nobs = s.outcomes.reduce((n, r) => n + r[2], 0);
  obs.append(
    el(
      "p",
      fmt(nobs) +
        " outcomes across " +
        fmt(s.observations) +
        " observation IDs",
      "statvalue",
    ),
  );
  table(
    obs,
    ["Endpoint", "Outcome", "Count"],
    s.outcomes.map(([e, l, n]) => [outcomeName(e), word(l), fmt(n)]),
  );
  const graph = panel(
    grid,
    "Graph coverage",
    "Nodes include catalogue records, parent protein hubs and resolved STRING partners. Each edge has two declared endpoints.",
  );
  const counts = {};
  for (const { e } of edges) counts[e.kind] = (counts[e.kind] || 0) + 1;
  table(
    graph,
    ["Graph measure", "Count"],
    [
      ["Nodes", fmt(nodes.length)],
      ["Edges", fmt(edges.length)],
      ...Object.entries(counts).map(([k, v]) => [edgeNames[k], fmt(v)]),
      ["Unlinked records", fmt(db.layout.isolates)],
    ],
  );
}
function route() {
  let h;
  try {
    h = decodeURIComponent(location.hash.slice(1));
  } catch {
    h = "network";
  }
  displayStats = h === "statistics";
  byId("network").hidden = displayStats;
  byId("statistics").hidden = !displayStats;
  for (const [id, on] of [
    ["networkTab", !displayStats],
    ["statsTab", displayStats],
  ]) {
    if (on) byId(id).setAttribute("aria-current", "page");
    else byId(id).removeAttribute("aria-current");
  }
  if (displayStats) {
    hideMatches();
    cancelAnimationFrame(motion);
    showStats();
    document.title = "Statistics · AmyloDB";
    return;
  }
  resize();
  const n = nodeById.get(h.startsWith("record/") ? h.slice(7) : h);
  if (n) showCard(n);
  else {
    query.value = "";
    hideMatches();
    clearDetails();
    focused = hover = null;
    syncFocus();
    home(false);
    document.title = "Network atlas · AmyloDB";
    if (h && h !== "network")
      byId("live").textContent = "Unknown record ID. Showing the full network.";
  }
}
byId("networkTab").addEventListener("click", () => {
  if (!displayStats) reset();
});
document.addEventListener("keydown", (e) => {
  if (
    e.key === "/" &&
    !["INPUT", "SELECT", "TEXTAREA"].includes(document.activeElement.tagName) &&
    !displayStats
  ) {
    e.preventDefault();
    query.focus();
  }
});
byId("release").textContent = "Release " + db.version;
byId("subtitle").textContent =
  fmt(nodes.length) + " nodes · " + fmt(edges.length) + " relationships";
byId("componentNote").textContent =
  fmt(db.layout.components) +
  " connected groups · " +
  fmt(db.layout.isolates) +
  " unlinked records";
window.addEventListener("hashchange", route);
if ("ResizeObserver" in window) new ResizeObserver(resize).observe(byId("map"));
else window.addEventListener("resize", resize);
route();
