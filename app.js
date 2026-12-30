// Human Aging Atlas V4 static application.
const app = document.getElementById("app");
const DATA_VERSION = "q2-v4-20260910";
const PAGE_SIZE = 100;

const PATHWAY_FILTER_LAYERS = [
  "genomics",
  "epigenomics",
  "transcriptomics",
  "proteomics",
  "metabolomics",
];

const ENTITY_LABELS = {
  gene: "Gene",
  cpg: "CpG site",
  protein: "Protein",
  metabolite: "Metabolite",
  pathway: "Pathway",
};

const ENTITY_MODULES = {
  gene: "genomics",
  cpg: "epigenomics",
  protein: "proteomics",
  metabolite: "metabolomics",
  pathway: "pathways",
};

const MODULE_TONES = {
  genomics: "gold",
  epigenomics: "blue",
  transcriptomics: "teal",
  proteomics: "slate",
  metabolomics: "green",
  pathways: "navy",
};

const state = {
  manifest: null,
  collections: null,
  searchIndex: [],
  chunkCache: new Map(),
  atlas: {
    query: "",
    sort: "gene",
    direction: "asc",
    page: 1,
    showAll: false,
  },
  module: {
    key: "",
    query: "",
    sort: "id",
    direction: "asc",
    page: 1,
    showAll: false,
    evidenceLayers: [],
  },
};

let tableSequence = 0;

function escapeHtml(value) {
  return String(value ?? "")
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;")
    .replaceAll("'", "&#039;");
}

function safeUrl(value) {
  if (!value) return "";
  try {
    const url = new URL(value, window.location.href);
    return ["http:", "https:"].includes(url.protocol) ? url.href : "";
  } catch {
    return "";
  }
}

function externalLink(url, label, className = "") {
  const safe = safeUrl(url);
  return safe
    ? `<a class="${className}" href="${escapeHtml(safe)}" target="_blank" rel="noreferrer">${escapeHtml(label)}</a>`
    : escapeHtml(label);
}

function sourceLink(url, label = "Verify") {
  const safe = safeUrl(url);
  return safe
    ? `<a class="source-link" href="${escapeHtml(safe)}" target="_blank" rel="noreferrer">${escapeHtml(label)} ↗</a>`
    : "";
}

function reactomeEntityLink(item) {
  return sourceLink(
    item?.browserUrl ?? item?.pathwayUrl ?? item?.sourceUrl,
    "Open mapped entity",
  );
}

function sourceTextBlock(text, url, sourceLabel) {
  const value = String(text ?? "").trim();
  if (!value) return "";
  const source = sourceLink(url, sourceLabel);
  if (value.length <= 850) {
    return `<p>${escapeHtml(value)}</p>${source}`;
  }
  const candidate = value.slice(0, 700);
  const sentenceEnd = Math.max(
    candidate.lastIndexOf(". "),
    candidate.lastIndexOf("? "),
    candidate.lastIndexOf("! "),
  );
  const excerpt =
    sentenceEnd >= 350
      ? value.slice(0, sentenceEnd + 1)
      : `${candidate.trimEnd()}…`;
  return `
    <p>${escapeHtml(excerpt)}</p>
    <details class="source-text-more">
      <summary>Read complete source text</summary>
      <p>${escapeHtml(value)}</p>
    </details>
    ${source}`;
}

function sourcedValue(value, url) {
  const safe = safeUrl(url);
  return safe
    ? `<a class="sourced-value" href="${escapeHtml(safe)}" target="_blank" rel="noreferrer">${value}</a>`
    : value;
}

function normalize(value) {
  return String(value ?? "")
    .toLowerCase()
    .normalize("NFKD")
    .replace(/[^\w]+/g, " ")
    .trim();
}

function formatValue(value) {
  if (value === null || value === undefined || value === "") return "—";
  if (typeof value === "object" && value.display) {
    return escapeHtml(value.display);
  }
  return escapeHtml(value);
}

function scientific(value) {
  if (value === null || value === undefined || value === "") return "—";
  if (typeof value === "object" && value.display) {
    return escapeHtml(value.display);
  }
  const number = Number(typeof value === "object" ? value.value : value);
  if (!Number.isFinite(number)) return escapeHtml(value);
  if (number === 0) return "0";
  return Math.abs(number) < 0.001
    ? number.toExponential(2)
    : Number(number.toPrecision(4)).toString();
}

function confidenceInterval(low, high) {
  if (
    (low === null || low === undefined || low === "") &&
    (high === null || high === undefined || high === "")
  ) {
    return "—";
  }
  return `${scientific(low)} to ${scientific(high)}`;
}

function naturalCompare(left, right) {
  return String(left).localeCompare(String(right), undefined, {
    numeric: true,
    sensitivity: "base",
  });
}

function hashPath(type, id, focus = "") {
  const suffix = focus ? `/${encodeURIComponent(focus)}` : "";
  return `#/${type}/${encodeURIComponent(id)}${suffix}`;
}

function entityLink(type, id, label = id, className = "", focus = "") {
  return `<a class="${className}" href="${hashPath(type, id, focus)}">${escapeHtml(label)}</a>`;
}

function indexedEntityLink(type, id, label = id, className = "") {
  return state.manifest.entities[type]?.idToChunk?.[id]
    ? entityLink(type, id, label, className)
    : escapeHtml(label);
}

async function getJson(path) {
  const separator = path.includes("?") ? "&" : "?";
  const response = await fetch(`${path}${separator}v=${DATA_VERSION}`);
  if (!response.ok) throw new Error(`Unable to load ${path}`);
  return response.json();
}

async function loadEntity(type, id) {
  const config = state.manifest.entities[type];
  const chunk = config?.idToChunk?.[id];
  if (!chunk) return null;
  const cacheKey = `${type}:${chunk}`;
  if (!state.chunkCache.has(cacheKey)) {
    state.chunkCache.set(cacheKey, await getJson(`data/chunks/${chunk}`));
  }
  return state.chunkCache.get(cacheKey)[id] ?? null;
}

function parseRoute() {
  const raw = window.location.hash.replace(/^#\/?/, "") || "atlas";
  const [path, queryString = ""] = raw.split("?");
  const [section, rawId = "", rawFocus = ""] = path.split("/");
  return {
    section,
    id: decodeURIComponent(rawId),
    focus: decodeURIComponent(rawFocus),
    params: new URLSearchParams(queryString),
  };
}

function updateRouteQuery(params) {
  const base = window.location.hash.split("?")[0] || "#/atlas";
  const queryString = params.toString();
  const next = queryString ? `${base}?${queryString}` : base;
  if (next !== window.location.hash) {
    window.history.replaceState(null, "", next);
  }
}

function moduleDefinition(key) {
  return state.collections.modules.find((item) => item.key === key);
}

function navLink(route, label, active) {
  return `<a href="#/${route}" class="top-nav-link ${active ? "active" : ""}">${escapeHtml(label)}</a>`;
}

function evidenceBadges(layers = [], compact = false) {
  if (!layers.length) return `<span class="muted">No direct aging evidence</span>`;
  return `<div class="evidence-badges ${compact ? "compact" : ""}">
    ${layers
      .map((item) => {
        const module = moduleDefinition(item.key) ?? {
          label: item.key,
          key: item.key,
        };
        const sources =
          !compact && item.sources?.length
            ? ` (${item.sources.join(" + ")})`
            : "";
        return `<a href="#/module/${encodeURIComponent(item.key)}" class="badge ${MODULE_TONES[item.key] ?? "slate"}">${escapeHtml(module.label + sources)}</a>`;
      })
      .join("")}
  </div>`;
}

function compactSearch(activeSection) {
  if (activeSection === "atlas" || ENTITY_LABELS[activeSection]) return "";
  return `
    <form class="compact-search" id="compact-search">
      <input id="compact-search-input" type="search" aria-label="Search atlas" placeholder="Search the atlas" />
      <button type="submit" class="icon-search" aria-label="Open first match" title="Open first match">⌕</button>
    </form>`;
}

function entityPageSearch(activeSection) {
  if (!ENTITY_LABELS[activeSection]) return "";
  return `
    <form class="entity-page-search" id="entity-page-search">
      <label for="entity-page-search-input">Search the atlas</label>
      <div>
        <input id="entity-page-search-input" type="search" autocomplete="off" placeholder="Gene, protein, metabolite, CpG site, or pathway" />
        <button type="submit">Open first match</button>
      </div>
    </form>`;
}

function contextNavigation(activeSection) {
  if (activeSection !== "module" && !ENTITY_LABELS[activeSection]) return "";
  return `
    <nav class="context-nav" aria-label="Page navigation">
      <button type="button" class="context-back" id="context-back" aria-label="Go back">
        <span aria-hidden="true">←</span><span>Back</span>
      </button>
      <a href="#/atlas" class="context-home">Atlas home</a>
    </nav>`;
}

function sharedRail(activeSection, activeModule = "") {
  const links = state.collections.modules
    .map(
      (module) => `
        <a href="#/module/${module.key}" class="rail-link ${activeModule === module.key ? "active" : ""}">
          <strong>${escapeHtml(module.label)}</strong>
        </a>`,
    )
    .join("");
  return `
    <aside class="rail" aria-label="Atlas navigation">
      <a href="#/atlas" class="rail-home ${activeSection === "atlas" ? "active" : ""}">
        <strong>Atlas</strong>
      </a>
      <div class="rail-heading">Evidence</div>
      <nav class="rail-group">${links}</nav>
    </aside>`;
}

function shell(content, activeSection = "atlas", activeModule = "") {
  const atlasActive = ["atlas", "module", ...Object.keys(ENTITY_LABELS)].includes(
    activeSection,
  );
  app.innerHTML = `
    <header class="site-header">
      <a href="#/atlas" class="brand">
        <span class="brand-mark"><img src="assets/atlas-logo.png" alt="" /></span>
        <span>Human Aging Atlas</span>
      </a>
      <nav class="top-nav" aria-label="Primary navigation">
        ${navLink("atlas", "Atlas", atlasActive)}
        ${navLink("methods", "Methods", activeSection === "methods")}
        ${navLink("sources", "Sources", activeSection === "sources")}
      </nav>
      ${compactSearch(activeSection)}
    </header>
    <div class="page-grid">
      ${sharedRail(activeSection, activeModule)}
      <main class="main-content">
        ${contextNavigation(activeSection)}
        ${entityPageSearch(activeSection)}
        ${content}
      </main>
    </div>
    <footer class="site-footer">
      <span>Human Aging Atlas</span>
      <span>Source-traceable human aging evidence.</span>
    </footer>`;
  bindNavigation();
  bindSearchForms();
  bindRevealers();
}

function bindNavigation() {
  document.getElementById("context-back")?.addEventListener("click", () => {
    if (window.history.length > 1) window.history.back();
    else window.location.hash = "#/atlas";
  });
}

function bindSearchForms() {
  const forms = [
    ["compact-search", "compact-search-input"],
    ["entity-page-search", "entity-page-search-input"],
  ];
  forms.forEach(([formId, inputId]) => {
    document.getElementById(formId)?.addEventListener("submit", (event) => {
      event.preventDefault();
      const query = document.getElementById(inputId).value.trim();
      const result = searchRecords(query)[0];
      if (result) window.location.hash = hashPath(result.type, result.id);
    });
  });
}

function pageHeader(eyebrow, title, description = "") {
  return `
    <header class="page-header">
      <div class="eyebrow">${escapeHtml(eyebrow)}</div>
      <h1>${escapeHtml(title)}</h1>
      ${description ? `<p>${escapeHtml(description)}</p>` : ""}
    </header>`;
}

function pluralize(count, singular, plural = "") {
  if (count === 1) return singular;
  if (plural) return plural;
  return /[^aeiou]y$/i.test(singular)
    ? `${singular.slice(0, -1)}ies`
    : `${singular}s`;
}

function resultControls(scope, shown, total, singular, plural) {
  const noun = pluralize(total, singular, plural);
  const remaining = Math.max(total - shown, 0);
  return `
    <div class="result-controls">
      <span class="result-count">Showing ${shown.toLocaleString()} of ${total.toLocaleString()} ${escapeHtml(noun)}</span>
      ${
        remaining
          ? `<div class="result-actions">
              <button class="show-more" id="${scope}-show-more">Show next ${Math.min(PAGE_SIZE, remaining).toLocaleString()}</button>
              <button class="show-all" id="${scope}-show-all">Show all</button>
            </div>`
          : ""
      }
    </div>`;
}

function moduleSortHeader(key, label) {
  const active = state.module.sort === key;
  const arrow = active ? (state.module.direction === "asc" ? " ↑" : " ↓") : "";
  return `<button class="sort-button" data-module-sort="${key}">${escapeHtml(label + arrow)}</button>`;
}

function pathwayEvidenceFilter() {
  const options = PATHWAY_FILTER_LAYERS.map((key) => {
    const module = moduleDefinition(key);
    return `
      <label class="pathway-filter-option">
        <input type="checkbox" value="${escapeHtml(key)}" data-pathway-filter-layer />
        <span>${escapeHtml(module?.label ?? key)}</span>
        <span class="pathway-filter-count" data-pathway-filter-count="${escapeHtml(key)}"></span>
      </label>`;
  }).join("");
  return `
    <details class="pathway-filter" id="pathway-filter">
      <summary>
        <span>
          <span class="pathway-filter-label">Evidence layers</span>
          <span class="pathway-filter-value" id="pathway-filter-value">All pathways</span>
        </span>
      </summary>
      <div class="pathway-filter-menu">
        <p>Show pathways containing every selected layer.</p>
        <label class="pathway-filter-option pathway-filter-all">
          <input type="checkbox" data-pathway-filter-all checked />
          <span>All pathways</span>
          <span class="pathway-filter-count" data-pathway-filter-count="all"></span>
        </label>
        <div class="pathway-filter-divider"></div>
        ${options}
      </div>
    </details>`;
}

function updatePathwayFilterUi(baseRecords) {
  if (state.module.key !== "pathways") return;
  const selected = state.module.evidenceLayers;
  const allInput = document.querySelector("[data-pathway-filter-all]");
  if (allInput) allInput.checked = selected.length === 0;
  document.querySelectorAll("[data-pathway-filter-layer]").forEach((input) => {
    input.checked = selected.includes(input.value);
  });
  const value = document.getElementById("pathway-filter-value");
  if (value) {
    value.textContent = selected.length
      ? selected
          .map((key) => moduleDefinition(key)?.label ?? key)
          .join(" + ")
      : "All pathways";
  }
  const allCount = document.querySelector('[data-pathway-filter-count="all"]');
  if (allCount) allCount.textContent = baseRecords.length.toLocaleString();
  PATHWAY_FILTER_LAYERS.forEach((key) => {
    const count = baseRecords.filter((record) =>
      record.evidenceLayers?.some((layer) => layer.key === key),
    ).length;
    const target = document.querySelector(
      `[data-pathway-filter-count="${key}"]`,
    );
    if (target) target.textContent = count.toLocaleString();
  });
}

function bindPathwayFilter(initialLayers = [], onChange = () => {}) {
  const allInput = document.querySelector("[data-pathway-filter-all]");
  const layerInputs = [...document.querySelectorAll("[data-pathway-filter-layer]")];
  if (initialLayers.length) {
    layerInputs.forEach((input) => {
      input.checked = initialLayers.includes(input.value);
    });
    if (allInput) allInput.checked = false;
  }
  allInput?.addEventListener("change", () => {
    if (!allInput.checked) {
      allInput.checked = true;
      return;
    }
    state.module.evidenceLayers = [];
    state.module.page = 1;
    state.module.showAll = false;
    onChange();
    renderModuleResults();
  });
  layerInputs.forEach((input) => {
    input.addEventListener("change", () => {
      state.module.evidenceLayers = layerInputs
        .filter((item) => item.checked)
        .map((item) => item.value);
      state.module.page = 1;
      state.module.showAll = false;
      onChange();
      renderModuleResults();
    });
  });
}

function searchRecords(query, moduleKey = "") {
  const needle = normalize(query);
  const module = moduleKey ? moduleDefinition(moduleKey) : null;
  return state.searchIndex
    .filter((record) => {
      if (moduleKey && !record.modules?.includes(moduleKey)) return false;
      if (module?.primaryType && record.type !== module.primaryType) return false;
      if (!needle) return true;
      const haystack = normalize(
        [
          record.id,
          record.name,
          record.description,
          ...(record.aliases ?? []),
        ].join(" "),
      );
      return haystack.includes(needle);
    })
    .sort((left, right) => {
      if (!needle) return naturalCompare(left.id, right.id);
      const leftId = normalize(left.id);
      const rightId = normalize(right.id);
      const leftRank = leftId === needle ? 0 : leftId.startsWith(needle) ? 1 : 2;
      const rightRank = rightId === needle ? 0 : rightId.startsWith(needle) ? 1 : 2;
      return leftRank - rightRank || naturalCompare(left.id, right.id);
    });
}

function tableHtml(headers, rows, options = {}) {
  if (!rows.length) return "";
  const limit = options.limit ?? 20;
  const tableId = `table-${++tableSequence}`;
  return `
    <div class="table-wrap">
      <table class="atlas-table columns-${headers.length}">
        <thead><tr>${headers.map((header) => `<th>${header}</th>`).join("")}</tr></thead>
        <tbody>
          ${rows
            .map(
              (row, index) => `
                <tr class="${index >= limit ? "reveal-row is-hidden" : ""}" data-table="${tableId}">
                  ${row.map((cell) => `<td>${cell ?? ""}</td>`).join("")}
                </tr>`,
            )
            .join("")}
        </tbody>
      </table>
    </div>
    ${
      rows.length > limit
        ? `<button class="show-more table-revealer" data-table="${tableId}">Show more</button>`
        : ""
    }`;
}

function bindRevealers() {
  document.querySelectorAll(".table-revealer").forEach((button) => {
    button.addEventListener("click", () => {
      document
        .querySelectorAll(`[data-table="${button.dataset.table}"]`)
        .forEach((row) => row.classList.remove("is-hidden"));
      button.remove();
    });
  });
}

function detailDisclosure(title, content, options = {}) {
  if (!content) return "";
  const {
    count = null,
    countNoun = "record",
    id = "",
    open = false,
  } = options;
  const countLabel =
    count === null
      ? ""
      : `${count} ${pluralize(count, countNoun)}`;
  return `
    <details class="detail-disclosure" ${open ? "open" : ""} ${id ? `id="${id}"` : ""}>
      <summary>
        <span>${escapeHtml(title)}</span>
        ${count === null ? "" : `<span class="summary-count">${escapeHtml(countLabel)}</span>`}
      </summary>
      <div class="detail-disclosure-body">${content}</div>
    </details>`;
}

function tableDisclosure(title, headers, rows, options = {}) {
  if (!rows.length) return "";
  return detailDisclosure(title, tableHtml(headers, rows), {
    ...options,
    count: rows.length,
  });
}

function detailGroup(title, content, description = "", id = "") {
  if (!content) return "";
  return `
    <section class="detail-group" ${id ? `id="${id}"` : ""}>
      <div class="detail-group-heading">
        <h3>${escapeHtml(title)}</h3>
        ${description ? `<p>${escapeHtml(description)}</p>` : ""}
      </div>
      ${content}
    </section>`;
}

function groupedDisclosure(title, groups, options = {}) {
  const content = groups.filter(Boolean).join("");
  if (!content) return "";
  return detailDisclosure(title, content, options);
}

function identityHeader(typeLabel, id, name, url, sourceLabel) {
  return `
    <header class="entity-header">
      <div>
        <div class="eyebrow">${escapeHtml(typeLabel)}</div>
        <h1>${escapeHtml(id)}</h1>
        <p>${escapeHtml(name)}</p>
      </div>
      <div class="entity-source">
        <span class="eyebrow">Identifier source</span>
        ${sourceLink(url, sourceLabel)}
      </div>
    </header>`;
}

function sourceLinksForGene(record, layer) {
  const urls = record.details?.evidenceSourceUrls ?? {};
  if (layer === "transcriptomics") {
    const source = state.collections.sources.find((item) => item.name === "tAge");
    return [
      ...(urls.tAge
        ? [
            sourceLink(source?.publicationUrl, "Nature study"),
            sourceLink(urls.tAge, "Supplementary Table 2 (XLSX)"),
          ]
        : []),
      ...(urls.MSigDB
        ? [sourceLink(urls.MSigDB, "MSigDB gene set")]
        : []),
    ]
      .filter(Boolean)
      .join(" ");
  }
  const sourceNames =
    layer === "genomics"
      ? ["GenAge", "LongevityMap"]
      : [];
  return sourceNames
    .filter((name) => urls[name])
    .map((name) => sourceLink(urls[name], name))
    .join(" ");
}

function compactCounts(items, showZero = false) {
  const labels = items
    .filter(
      (item) =>
        item.count !== null &&
        item.count !== undefined &&
        (showZero || Number(item.count) > 0),
    )
    .map(
      (item) =>
        `${Number(item.count).toLocaleString()} ${pluralize(Number(item.count), item.singular, item.plural)}`,
    );
  return labels.length ? escapeHtml(labels.join(" · ")) : "—";
}

function renderAtlasGeneTable() {
  const host = document.getElementById("atlas-results");
  if (!host) return;
  const genes = searchRecords(state.atlas.query)
    .filter((record) => record.type === "gene")
    .sort((left, right) => {
      const comparison =
        state.atlas.sort === "evidence"
          ? (left.evidenceLayers?.length ?? 0) -
              (right.evidenceLayers?.length ?? 0) ||
            naturalCompare(left.id, right.id)
          : naturalCompare(left.id, right.id);
      return state.atlas.direction === "asc" ? comparison : -comparison;
    });
  const shown = state.atlas.showAll
    ? genes
    : genes.slice(0, state.atlas.page * PAGE_SIZE);
  host.innerHTML = `
    <section class="gene-index">
      <div class="section-heading">
        <div><div class="eyebrow">Gene atlas</div><h2>Human aging genes</h2></div>
      </div>
      ${
        shown.length
          ? `<div class="table-wrap">
              <table class="atlas-table gene-atlas-table">
                <thead>
                  <tr>
                    <th><button class="sort-button" data-atlas-sort="gene">Human gene${state.atlas.sort === "gene" ? (state.atlas.direction === "asc" ? " ↑" : " ↓") : ""}</button></th>
                    <th>Approved name</th>
                    <th>Human locus</th>
                    <th><button class="sort-button" data-atlas-sort="evidence">Evidence layers${state.atlas.sort === "evidence" ? (state.atlas.direction === "asc" ? " ↑" : " ↓") : ""}</button></th>
                    <th>Description source</th>
                  </tr>
                </thead>
                <tbody>
                  ${shown
                    .map(
                      (record) => `
                        <tr>
                          <td>${entityLink("gene", record.id, record.id, "table-link")}</td>
                          <td>${escapeHtml(record.name)}</td>
                          <td>${formatValue(record.details?.location)}</td>
                          <td>${evidenceBadges(record.evidenceLayers)}</td>
                          <td>${sourceLink(record.details?.sourceUrl, "Source")}</td>
                        </tr>`,
                    )
                    .join("")}
                </tbody>
              </table>
            </div>
            ${resultControls("atlas", shown.length, genes.length, "gene")}`
          : `<div class="empty-state">No indexed gene matches this search.</div>`
      }
    </section>`;
  host.querySelectorAll("[data-atlas-sort]").forEach((button) => {
    button.addEventListener("click", () => {
      const key = button.dataset.atlasSort;
      if (state.atlas.sort === key) {
        state.atlas.direction = state.atlas.direction === "asc" ? "desc" : "asc";
      } else {
        state.atlas.sort = key;
        state.atlas.direction = key === "evidence" ? "desc" : "asc";
      }
      renderAtlasGeneTable();
    });
  });
  document.getElementById("atlas-show-more")?.addEventListener("click", () => {
    state.atlas.page += 1;
    renderAtlasGeneTable();
  });
  document.getElementById("atlas-show-all")?.addEventListener("click", () => {
    state.atlas.showAll = true;
    renderAtlasGeneTable();
  });
}

function renderAtlas(params = new URLSearchParams()) {
  const initialQuery = params.get("q") ?? "";
  state.atlas = {
    query: initialQuery,
    sort: "gene",
    direction: "asc",
    page: 1,
    showAll: false,
  };
  shell(
    `
      ${pageHeader(
        "Human source reference",
        "Human Aging Atlas",
        "Search human aging evidence and open each value at its source.",
      )}
      ${connectionsMap()}
      <section class="atlas-search-panel">
        <form id="atlas-search-form" class="hero-search">
          <label for="atlas-search-input">Search genes</label>
          <div class="hero-search-row">
            <input id="atlas-search-input" type="search" autocomplete="off" placeholder="TP53 or tumor protein p53" value="${escapeHtml(initialQuery)}" />
            <button type="submit">Open first gene</button>
          </div>
        </form>
      </section>
      <div id="atlas-results"></div>
    `,
    "atlas",
  );
  const form = document.getElementById("atlas-search-form");
  const input = document.getElementById("atlas-search-input");
  input.addEventListener("input", () => {
    state.atlas.query = input.value;
    state.atlas.page = 1;
    state.atlas.showAll = false;
    const next = new URLSearchParams();
    if (input.value) next.set("q", input.value);
    updateRouteQuery(next);
    renderAtlasGeneTable();
  });
  form.addEventListener("submit", (event) => {
    event.preventDefault();
    const result = searchRecords(input.value).find(
      (record) => record.type === "gene",
    );
    if (result) window.location.hash = hashPath("gene", result.id);
  });
  renderAtlasGeneTable();
}

function moduleTableDefinition(moduleKey) {
  const sourceCell = (record) =>
    sourceLink(record.details?.sourceUrl, "Source");
  return {
    genomics: {
      headers: [
        moduleSortHeader("id", "Human gene"),
        moduleSortHeader("name", "Approved name"),
        "Location",
        "Evidence layers",
        "Verify",
      ],
      row: (record) => [
        entityLink("gene", record.id, record.id, "table-link", "genomics"),
        escapeHtml(record.name),
        formatValue(record.details?.location),
        evidenceBadges(record.evidenceLayers),
        sourceLinksForGene(record, "genomics"),
      ],
    },
    epigenomics: {
      headers: [
        moduleSortHeader("id", "CpG site"),
        "Mapped genes",
        "Endpoint",
        "Aging evidence",
        "Verify",
      ],
      row: (record) => [
        entityLink("cpg", record.id, record.id, "table-link"),
        (record.details?.geneSymbols ?? [])
          .map((symbol) => indexedEntityLink("gene", symbol, symbol))
          .join(", "),
        escapeHtml((record.details?.endpoints ?? []).join("; ")),
        evidenceBadges(record.evidenceLayers),
        sourceCell(record),
      ],
    },
    transcriptomics: {
      headers: [
        moduleSortHeader("id", "Gene symbol"),
        moduleSortHeader("name", "Approved name"),
        "Transcriptomic evidence",
        "Slope",
        "SE",
        "Pearson r",
        "Adjusted P",
        "Other evidence",
        "Verify",
      ],
      row: (record) => {
        const tAge = record.details?.transcriptomic ?? {};
        const otherLayers = (record.evidenceLayers ?? []).filter(
          (layer) => layer.key !== "transcriptomics",
        );
        return [
          entityLink("gene", record.id, record.id, "table-link", "transcriptomics"),
          escapeHtml(record.name),
          evidenceBadges(
            (record.evidenceLayers ?? []).filter(
              (layer) => layer.key === "transcriptomics",
            ),
          ),
          sourcedValue(scientific(tAge.slope), tAge.sourceUrl),
          sourcedValue(scientific(tAge.standardError), tAge.sourceUrl),
          sourcedValue(scientific(tAge.pearsonCorrelation), tAge.sourceUrl),
          sourcedValue(
            scientific(tAge.adjustedPValue?.value ?? tAge.adjustedPValue),
            tAge.sourceUrl,
          ),
          otherLayers.length ? evidenceBadges(otherLayers) : "—",
          sourceLinksForGene(record, "transcriptomics"),
        ];
      },
    },
    proteomics: {
      headers: [
        moduleSortHeader("id", "UniProt accession"),
        moduleSortHeader("name", "Protein name"),
        "Encoding gene",
        "Aging evidence",
        "Pathways",
        "Verify",
      ],
      row: (record) => [
        entityLink("protein", record.id, record.id, "table-link"),
        escapeHtml(record.name),
        indexedEntityLink("gene", record.details?.geneSymbol, record.details?.geneSymbol),
        evidenceBadges(record.evidenceLayers),
        compactCounts([
          {
            count: record.details?.pathwayCount,
            singular: "pathway",
          },
        ], true),
        sourceCell(record),
      ],
    },
    metabolomics: {
      headers: [
        moduleSortHeader("id", "ChEBI ID"),
        moduleSortHeader("name", "Metabolite name"),
        "Aging evidence",
        "Pathways",
        "Verify",
      ],
      row: (record) => [
        entityLink("metabolite", record.id, record.id, "table-link"),
        escapeHtml(record.name),
        evidenceBadges(record.evidenceLayers),
        compactCounts([
          {
            count: record.details?.pathwayCount,
            singular: "pathway",
          },
        ], true),
        sourceCell(record),
      ],
    },
    pathways: {
      headers: [
        moduleSortHeader("id", "Reactome ID"),
        moduleSortHeader("name", "Pathway name"),
        moduleSortHeader("evidence", "Supporting modalities"),
        "Related entities",
        "Verify",
      ],
      row: (record) => [
        entityLink("pathway", record.id, record.id, "table-link"),
        escapeHtml(record.name),
        evidenceBadges(record.evidenceLayers),
        compactCounts([
          {
            count: record.details?.geneCount,
            singular: "gene",
          },
          {
            count: record.details?.proteinCount,
            singular: "protein",
          },
          {
            count: record.details?.metaboliteCount,
            singular: "metabolite",
          },
        ]),
        sourceCell(record),
      ],
    },
  }[moduleKey];
}

function renderModuleResults() {
  const host = document.getElementById("module-results");
  if (!host) return;
  const definition = moduleTableDefinition(state.module.key);
  const baseRecords = searchRecords(state.module.query, state.module.key);
  const records = baseRecords
    .filter((record) => {
      if (state.module.key !== "pathways") return true;
      return state.module.evidenceLayers.every((key) =>
        record.evidenceLayers?.some((layer) => layer.key === key),
      );
    })
    .sort(
    (left, right) => {
      const comparison =
        state.module.sort === "name"
          ? naturalCompare(left.name, right.name)
          : state.module.sort === "evidence"
            ? (left.evidenceLayers?.length ?? 0) -
                (right.evidenceLayers?.length ?? 0) ||
              naturalCompare(left.name, right.name)
          : naturalCompare(left.id, right.id);
      return state.module.direction === "asc" ? comparison : -comparison;
    },
  );
  const shown = state.module.showAll
    ? records
    : records.slice(0, state.module.page * PAGE_SIZE);
  const resultLabels = {
    genomics: ["gene", "genes"],
    epigenomics: ["CpG site", "CpG sites"],
    transcriptomics: ["gene", "genes"],
    proteomics: ["protein", "proteins"],
    metabolomics: ["metabolite", "metabolites"],
    pathways: ["pathway", "pathways"],
  }[state.module.key];
  host.innerHTML = shown.length
    ? `${tableHtml(definition.headers, shown.map(definition.row), { limit: shown.length })}
       ${resultControls(
         "module",
         shown.length,
         records.length,
         resultLabels[0],
         resultLabels[1],
       )}`
    : `<div class="empty-state">No matching record was found.</div>`;
  updatePathwayFilterUi(baseRecords);
  bindRevealers();
  host.querySelectorAll("[data-module-sort]").forEach((button) => {
    button.addEventListener("click", () => {
      const key = button.dataset.moduleSort;
      if (state.module.sort === key) {
        state.module.direction =
          state.module.direction === "asc" ? "desc" : "asc";
      } else {
        state.module.sort = key;
        state.module.direction = key === "evidence" ? "desc" : "asc";
      }
      renderModuleResults();
    });
  });
  document.getElementById("module-show-more")?.addEventListener("click", () => {
    state.module.page += 1;
    renderModuleResults();
  });
  document.getElementById("module-show-all")?.addEventListener("click", () => {
    state.module.showAll = true;
    renderModuleResults();
  });
}

function renderModule(key, params = new URLSearchParams()) {
  const module = moduleDefinition(key);
  if (!module) {
    renderNotFound("module", key);
    return;
  }
  const initialQuery = params.get("q") ?? "";
  const initialLayers =
    key === "pathways"
      ? [
          ...new Set(
            (params.get("layers") ?? "")
              .split(",")
              .map((item) => item.trim())
              .filter((item) => PATHWAY_FILTER_LAYERS.includes(item)),
          ),
        ]
      : [];
  state.module = {
    key,
    query: initialQuery,
    sort: "id",
    direction: "asc",
    page: 1,
    showAll: false,
    evidenceLayers: initialLayers,
  };
  shell(
    `
      ${pageHeader("Evidence", module.label, module.description)}
      <section class="module-search-panel ${key === "pathways" ? "module-search-with-filter" : ""}">
        <div class="module-search-field">
          <label for="module-search-input">Search ${escapeHtml(module.label.toLowerCase())}</label>
          <input id="module-search-input" type="search" autocomplete="off" placeholder="Identifier, name, or description" value="${escapeHtml(initialQuery)}" />
        </div>
        ${key === "pathways" ? pathwayEvidenceFilter() : ""}
      </section>
      <div id="module-results"></div>
    `,
    "module",
    key,
  );
  function syncModuleUrl() {
    const next = new URLSearchParams();
    if (state.module.query) next.set("q", state.module.query);
    if (state.module.evidenceLayers.length) {
      next.set("layers", state.module.evidenceLayers.join(","));
    }
    updateRouteQuery(next);
  }
  document.getElementById("module-search-input").addEventListener("input", (event) => {
    state.module.query = event.target.value;
    state.module.page = 1;
    state.module.showAll = false;
    syncModuleUrl();
    renderModuleResults();
  });
  bindPathwayFilter(initialLayers, syncModuleUrl);
  renderModuleResults();
}

function renderGene(record, focus = "") {
  const evidence = record.evidence ?? {};
  const connections = record.connections ?? {};
  const genAge = evidence.genAgeHuman
    ? [[
        escapeHtml((evidence.genAgeHuman.evidenceBasis ?? []).join(", ")),
        sourcedValue(formatValue(evidence.genAgeHuman.genAgeId), evidence.genAgeHuman.sourceUrl),
        formatValue(evidence.genAgeHuman.uniprotEntry),
        sourceLink(evidence.genAgeHuman.sourceUrl, "GenAge"),
      ]]
    : [];
  const longevity = (evidence.longevityMap ?? []).map((item) => [
    formatValue(item.population),
    formatValue(item.variants),
    item.pubmedId
      ? externalLink(item.pubmedUrl, `PMID ${item.pubmedId}`)
      : "—",
    sourceLink(item.sourceUrl, `LongevityMap ${item.reportId}`),
  ]);
  const epigeneticAge = (evidence.epigeneticAge ?? []).map((item) => [
    entityLink("cpg", item.cpg, item.cpg, "table-link"),
    escapeHtml(item.endpoint),
    escapeHtml(item.model),
    sourcedValue(scientific(item.beta), item.sourceUrl),
    sourcedValue(scientific(item.standardError), item.sourceUrl),
    sourcedValue(scientific(item.pValue), item.sourceUrl),
    sourceLink(item.sourceUrl, `${item.sourceSheet} source table`),
    sourceLink(item.publicationUrl, "Publication"),
  ]);
  const epigeneticMortality = (evidence.epigeneticMortality ?? []).map((item) => {
    const sensitivity = item.sensitivityAnalysis ?? {};
    return [
      entityLink("cpg", item.cpg, item.cpg, "table-link"),
      escapeHtml(item.endpoint),
      escapeHtml(item.model),
      sourcedValue(scientific(item.hazardRatio), item.sourceUrl),
      sourcedValue(
        confidenceInterval(item.hazardRatioCiLow, item.hazardRatioCiHigh),
        item.sourceUrl,
      ),
      sourcedValue(scientific(item.logHazardRatio), item.sourceUrl),
      sourcedValue(scientific(item.standardError), item.sourceUrl),
      sourcedValue(scientific(item.pValue), item.sourceUrl),
      sourcedValue(scientific(sensitivity.hazardRatio), item.sourceUrl),
      sourcedValue(
        confidenceInterval(
          sensitivity.hazardRatioCiLow,
          sensitivity.hazardRatioCiHigh,
        ),
        item.sourceUrl,
      ),
      sourcedValue(scientific(sensitivity.logHazardRatio), item.sourceUrl),
      sourcedValue(scientific(sensitivity.standardError), item.sourceUrl),
      sourcedValue(scientific(sensitivity.zStatistic), item.sourceUrl),
      sourcedValue(scientific(sensitivity.pValue), item.sourceUrl),
      sourceLink(item.sourceUrl, `${item.sourceSheet} source table`),
      sourceLink(item.publicationUrl, "Publication"),
    ];
  });
  const transcriptomics = (evidence.transcriptomic ?? []).map((item) => [
    escapeHtml(item.endpoint),
    escapeHtml(item.cohort),
    escapeHtml(item.model),
    sourcedValue(scientific(item.slope), item.sourceUrl),
    sourcedValue(scientific(item.standardError), item.sourceUrl),
    sourcedValue(scientific(item.pearsonCorrelation), item.sourceUrl),
    sourcedValue(scientific(item.pValue), item.sourceUrl),
    sourcedValue(scientific(item.adjustedPValue), item.sourceUrl),
    escapeHtml(item.direction),
    sourceLink(item.sourceUrl, "Supplementary Table 2 (XLSX)"),
    sourceLink(item.publicationUrl, "Nature study"),
  ]);
  const msigdb = (evidence.msigdb ?? []).map((item) => [
    escapeHtml(item.sourceSet),
    escapeHtml(item.direction),
    sourcedValue(formatValue(item.sourceIdentifier), item.sourceUrl),
    sourceLink(item.sourceUrl, "MSigDB gene set"),
  ]);
  const organAge = (evidence.organAge ?? []).map((item) => [
    escapeHtml(item.organ),
    escapeHtml(item.targetName),
    escapeHtml(item.targetFullName),
    escapeHtml(item.seqId),
    sourcedValue(scientific(item.meanNonzeroCoefficient), item.sourceUrl),
    escapeHtml(item.coefficientDirection),
    sourcedValue(
      `${formatValue(item.selectedModels)} of ${formatValue(item.modelCount)}`,
      item.sourceUrl,
    ),
    escapeHtml(item.modelFamily),
    sourceLink(item.sourceUrl, "Published models"),
    sourceLink(item.publicationUrl, "Publication"),
  ]);
  const proteinRows = (connections.proteins ?? []).map((accession) => [
    entityLink("protein", accession, accession, "table-link"),
    sourceLink(
      `https://www.uniprot.org/uniprotkb/${accession}/entry`,
      "UniProtKB",
    ),
  ]);
  const pathwayRows = (connections.pathways ?? []).map((item) => [
    entityLink("pathway", item.id, item.id, "table-link"),
    escapeHtml(item.name),
    escapeHtml(item.physicalEntity ?? ""),
    formatValue(item.evidenceCode),
    reactomeEntityLink(item),
    sourceLink(item.pathwayUrl, "Open pathway"),
  ]);
  const summarySource = record.summarySource ?? {};
  const annotation = record.annotation ?? {};
  const idRows = [
    ["HGNC ID", sourcedValue(formatValue(annotation.hgncId), annotation.hgncUrl)],
    ["NCBI Gene ID", sourcedValue(formatValue(annotation.humanEntrezId), annotation.ncbiUrl)],
    [
      "Ensembl gene ID",
      annotation.ensemblGeneId
        ? sourcedValue(
            escapeHtml(annotation.ensemblGeneId),
            `https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=${encodeURIComponent(annotation.ensemblGeneId)}`,
          )
        : "—",
    ],
    ["Human locus", sourcedValue(formatValue(annotation.chromosomeLocation), annotation.hgncUrl)],
  ];
  const identifierContent = tableHtml(["Identifier type", "Value"], idRows);
  const agingGroups = [
    detailGroup(
      "Genomics: GenAge",
      tableHtml(["Evidence basis", "GenAge ID", "UniProt entry", "Verify"], genAge),
      "Expert-curated human aging-gene record.",
      "genomics",
    ),
    detailGroup(
      "Genomics: LongevityMap",
      tableHtml(["Population", "Reported variant", "Publication", "Verify"], longevity),
      "Significant human longevity-association records retained from the source.",
      "longevity",
    ),
    detailGroup(
      "Epigenomics: cAge",
      tableHtml(
        ["CpG site", "Endpoint", "Model", "Beta", "Standard error", "P value", "Source data", "Study"],
        epigeneticAge,
      ),
      "CpG associations with chronological age.",
      "epigenomics",
    ),
    detailGroup(
      "Epigenomics: bAge",
      tableHtml(
        [
          "CpG site",
          "Endpoint",
          "Model",
          "Hazard ratio",
          "95% CI",
          "Log hazard ratio",
          "Standard error",
          "P value",
          "Sensitivity HR",
          "Sensitivity 95% CI",
          "Sensitivity log HR",
          "Sensitivity SE",
          "Sensitivity z",
          "Sensitivity P",
          "Source data",
          "Study",
        ],
        epigeneticMortality,
      ),
      "CpG associations with all-cause mortality, including the retained sensitivity analysis.",
      "epigenomics-mortality",
    ),
    detailGroup(
      "Transcriptomics: tAge",
      tableHtml(
        [
          "Endpoint",
          "Cohort",
          "Model",
          "Slope",
          "Standard error",
          "Pearson correlation",
          "P value",
          "Adjusted P",
          "Direction",
          "Source data",
          "Study",
        ],
        transcriptomics,
      ),
      "Human multi-tissue gene-expression association with chronological age.",
      "transcriptomics",
    ),
    detailGroup(
      "Transcriptomics: MSigDB aging-expression signatures",
      tableHtml(
        ["Gene set", "Reported direction", "Source gene ID", "Verify"],
        msigdb,
      ),
      "Genes listed in the retained source-defined aging UP or DN expression signature.",
      "transcriptomics-msigdb",
    ),
    detailGroup(
      "Proteomics: OrganAge",
      tableHtml(
        [
          "Organ",
          "Target",
          "Target name",
          "Assay ID",
          "Mean nonzero coefficient",
          "Direction",
          "Selected models",
          "Model family",
          "Published models",
          "Publication",
        ],
        organAge,
      ),
      "Human plasma-protein features retained by published organ-specific age models.",
      "proteomics",
    ),
  ];
  const agingRecordCount =
    genAge.length +
    longevity.length +
    epigeneticAge.length +
    epigeneticMortality.length +
    transcriptomics.length +
    msigdb.length +
    organAge.length;
  const connectionGroups = [
    detailGroup(
      "Proteins",
      tableHtml(["UniProt accession", "Verify"], proteinRows),
      "UniProtKB proteins encoded by this human gene.",
    ),
    detailGroup(
      "Pathways",
      tableHtml(
        ["Reactome ID", "Pathway", "Mapped entity", "Evidence code", "Mapped entity page", "Pathway page"],
        pathwayRows,
      ),
      "Direct human Reactome physical-entity mappings.",
    ),
  ];
  const connectionCount = proteinRows.length + pathwayRows.length;
  const activeModule =
    focus && moduleDefinition(focus)
      ? focus
      : record.evidenceLayers?.[0]?.key ?? "";
  shell(
    `
      ${identityHeader("Human gene", record.symbol, record.name, annotation.hgncUrl, "HGNC")}
      <section class="gene-function">
        <div class="eyebrow">Source description</div>
        ${sourceTextBlock(record.summary, summarySource.url, summarySource.label)}
      </section>
      <section class="detail-stack">
        ${detailDisclosure("Identifiers and properties", identifierContent, { count: idRows.length, countNoun: "field" })}
        ${groupedDisclosure("Aging evidence", agingGroups, { count: agingRecordCount, countNoun: "source record", id: "aging-evidence" })}
        ${groupedDisclosure("Related entities", connectionGroups, { count: connectionCount, countNoun: "link" })}
      </section>
    `,
    "gene",
    activeModule,
  );
  if (focus) {
    requestAnimationFrame(() => {
      document.getElementById("aging-evidence")?.scrollIntoView({ block: "start" });
    });
  }
}

function renderCpg(record) {
  const sourceDescriptions = (record.sourceDescriptions ?? [])
    .map(
      (item) => `
        <div class="source-description-item">
          <strong>${escapeHtml(item.source)}</strong>
          <p>${escapeHtml(item.text)}</p>
          <div class="external-links">
            ${sourceLink(item.sourceUrl, `${item.sourceSheet} source table`)}
            ${sourceLink(item.publicationUrl, "Publication")}
          </div>
        </div>`,
    )
    .join("");
  const mappingRows = (record.geneMappings ?? []).map((item) => [
    entityLink("gene", item.symbol, item.symbol, "table-link", "epigenomics"),
    escapeHtml(item.mapping),
    sourceLink(item.sourceUrl, "Source"),
  ]);
  const ageRows = (record.agingEvidence ?? [])
    .filter((item) => item.source === "cAge")
    .map((item) => [
      escapeHtml(item.endpoint),
      escapeHtml(item.model),
      sourcedValue(scientific(item.effect), item.sourceUrl),
      sourcedValue(scientific(item.standardError), item.sourceUrl),
      sourcedValue(scientific(item.pValue), item.sourceUrl),
      sourceLink(item.sourceUrl, `${item.sourceSheet} source table`),
      sourceLink(item.publicationUrl, "Publication"),
    ]);
  const mortalityRows = (record.agingEvidence ?? [])
    .filter((item) => item.source === "bAge")
    .map((item) => {
      const sensitivity = item.sensitivityAnalysis ?? {};
      return [
        escapeHtml(item.endpoint),
        escapeHtml(item.model),
        sourcedValue(scientific(item.effect), item.sourceUrl),
        sourcedValue(
          confidenceInterval(item.hazardRatioCiLow, item.hazardRatioCiHigh),
          item.sourceUrl,
        ),
        sourcedValue(scientific(item.standardError), item.sourceUrl),
        sourcedValue(scientific(item.pValue), item.sourceUrl),
        sourcedValue(scientific(sensitivity.hazardRatio), item.sourceUrl),
        sourcedValue(
          confidenceInterval(
            sensitivity.hazardRatioCiLow,
            sensitivity.hazardRatioCiHigh,
          ),
          item.sourceUrl,
        ),
        sourcedValue(scientific(sensitivity.logHazardRatio), item.sourceUrl),
        sourcedValue(scientific(sensitivity.standardError), item.sourceUrl),
        sourcedValue(scientific(sensitivity.zStatistic), item.sourceUrl),
        sourcedValue(scientific(sensitivity.pValue), item.sourceUrl),
        sourceLink(item.sourceUrl, `${item.sourceSheet} source table`),
        sourceLink(item.publicationUrl, "Publication"),
      ];
    });
  const locationRows = [
    ["CpG identifier", sourcedValue(escapeHtml(record.id), record.url)],
    ["Genome build", formatValue(record.genomeBuild)],
    ["Chromosome", formatValue(record.chromosome)],
    ["Position", formatValue(record.position)],
  ];
  const agingGroups = [
    detailGroup(
      "Epigenomics: cAge",
      tableHtml(
        ["Endpoint", "Model", "Beta", "Standard error", "P value", "Source data", "Study"],
        ageRows,
      ),
      "Association with chronological age.",
      "epigenomics",
    ),
    detailGroup(
      "Epigenomics: bAge",
      tableHtml(
        [
          "Endpoint",
          "Model",
          "Hazard ratio",
          "95% CI",
          "Standard error",
          "P value",
          "Sensitivity HR",
          "Sensitivity 95% CI",
          "Sensitivity log HR",
          "Sensitivity SE",
          "Sensitivity z",
          "Sensitivity P",
          "Source data",
          "Study",
        ],
        mortalityRows,
      ),
      "Association with all-cause mortality, including the retained sensitivity analysis.",
      "epigenomics-mortality",
    ),
  ];
  const agingRecordCount = ageRows.length + mortalityRows.length;
  const connectionGroups = [
    detailGroup(
      "Genes",
      tableHtml(["Gene", "Source relationship", "Verify"], mappingRows),
      "Gene annotations reported by the cAge or bAge source table; they do not establish regulation or causality.",
    ),
  ];
  shell(
    `
      ${identityHeader("Epigenomics: CpG site", record.id, record.name, record.url, "Source table")}
      <section class="gene-function">
        <div class="eyebrow">Source description</div>
        ${sourceDescriptions}
      </section>
      <section class="detail-stack">
        ${detailDisclosure("Identifiers and properties", tableHtml(["Field", "Source value"], locationRows), { count: locationRows.length, countNoun: "field" })}
        ${groupedDisclosure("Aging evidence", agingGroups, { count: agingRecordCount, countNoun: "source record", id: "aging-evidence" })}
        ${groupedDisclosure("Related entities", connectionGroups, { count: mappingRows.length, countNoun: "link" })}
      </section>
    `,
    "cpg",
    "epigenomics",
  );
}

function renderProtein(record) {
  const functionSources = (record.functionPubmedIds ?? []).map((pmid) =>
    externalLink(`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`, `PMID ${pmid}`),
  );
  const organAgeRows = (record.organAgeEvidence ?? []).map((item) => [
    escapeHtml(item.organ),
    escapeHtml(item.targetName),
    escapeHtml(item.targetFullName),
    escapeHtml(item.seqId),
    sourcedValue(scientific(item.meanNonzeroCoefficient), item.sourceUrl),
    escapeHtml(item.coefficientDirection),
    sourcedValue(
      `${formatValue(item.selectedModels)} of ${formatValue(item.modelCount)}`,
      item.sourceUrl,
    ),
    escapeHtml(item.modelFamily),
    sourceLink(item.sourceUrl, "Published models"),
    sourceLink(item.publicationUrl, "Publication"),
  ]);
  const pathwayRows = (record.pathways ?? []).map((item) => [
    entityLink("pathway", item.id, item.id, "table-link"),
    escapeHtml(item.name),
    reactomeEntityLink(item),
    sourceLink(item.pathwayUrl, "Open pathway"),
  ]);
  const geneRows = record.geneSymbol
    ? [[
        entityLink("gene", record.geneSymbol, record.geneSymbol, "table-link"),
        sourceLink(record.url, "UniProtKB"),
      ]]
    : [];
  const propertyRows = [
    ["UniProt accession", sourcedValue(escapeHtml(record.id), record.url)],
    ["UniProt entry name", sourcedValue(formatValue(record.entryName), record.url)],
  ];
  const agingGroups = [
    detailGroup(
      "Proteomics: OrganAge",
      tableHtml(
        [
          "Organ",
          "Target",
          "Target name",
          "Assay ID",
          "Mean nonzero coefficient",
          "Direction",
          "Selected models",
          "Model family",
          "Published models",
          "Publication",
        ],
        organAgeRows,
      ),
      "Human plasma-protein features retained by published organ-specific age models.",
      "proteomics",
    ),
  ];
  const connectionGroups = [
    detailGroup(
      "Gene",
      tableHtml(["Encoding gene", "Verify"], geneRows),
      "Approved human gene associated with this UniProtKB record.",
    ),
    detailGroup(
      "Pathways",
      tableHtml(
        ["Reactome ID", "Pathway", "Mapped entity page", "Pathway page"],
        pathwayRows,
      ),
      "Direct human Reactome physical-entity mappings.",
    ),
  ];
  shell(
    `
      ${identityHeader("Proteomics", record.id, record.name, record.url, "UniProt accession")}
      <section class="gene-function">
        <div class="eyebrow">${record.function ? "Protein function" : "Source description"}</div>
        ${sourceTextBlock(record.description, record.url, record.descriptionSource)}
        <div class="external-links">
          ${functionSources.join(" ")}
        </div>
      </section>
      <section class="detail-stack">
        ${detailDisclosure("Identifiers and properties", tableHtml(["Field", "Source value"], propertyRows), { count: propertyRows.length, countNoun: "field" })}
        ${groupedDisclosure("Aging evidence", agingGroups, { count: organAgeRows.length, countNoun: "source record", id: "aging-evidence" })}
        ${groupedDisclosure("Related entities", connectionGroups, { count: geneRows.length + pathwayRows.length, countNoun: "link" })}
      </section>
    `,
    "protein",
    "proteomics",
  );
}

function renderMetabolite(record) {
  const identityRows = [
    ["ChEBI ID", sourcedValue(escapeHtml(record.id), record.url)],
    ...(record.formula ? [["Formula", sourcedValue(escapeHtml(record.formula), record.url)]] : []),
    ...(record.averageMass ? [["Average mass", sourcedValue(`${escapeHtml(record.averageMass)} Da`, record.url)]] : []),
    ...(record.monoisotopicMass ? [["Monoisotopic mass", sourcedValue(`${escapeHtml(record.monoisotopicMass)} Da`, record.url)]] : []),
    ...(record.charge ? [["Charge", sourcedValue(escapeHtml(record.charge), record.url)]] : []),
    ...((record.synonyms ?? []).length
      ? [["Source synonyms", sourcedValue(escapeHtml([...new Set(record.synonyms)].join("; ")), record.url)]]
      : []),
  ];
  const evidenceRows = (record.agingEvidence ?? []).map((item) => [
    formatValue(item.method),
    sourcedValue(formatValue(item.value), item.sourceUrl),
    formatValue(item.uncertainty),
    formatValue(item.unit),
    formatValue(item.ageGroup),
    formatValue(item.gender),
    formatValue(item.sample),
    sourceLink(item.sourceUrl, `${item.sourceSheet} source table`),
    item.pmid
      ? externalLink(item.publicationUrl, `PMID ${item.pmid}`)
      : "—",
  ]);
  const pathwayRows = (record.pathways ?? []).map((item) => [
    entityLink("pathway", item.id, item.id, "table-link"),
    escapeHtml(item.name),
    reactomeEntityLink(item),
    sourceLink(item.pathwayUrl, "Open pathway"),
  ]);
  const agingGroups = [
    detailGroup(
      "Metabolomics: MetaboAge DB",
      tableHtml(
        [
          "Method",
          "Reported value",
          "Uncertainty",
          "Unit",
          "Age group",
          "Population or sex",
          "Sample",
          "Source data",
          "Publication",
        ],
        evidenceRows,
      ),
      "Age-associated metabolite measurements reported by the source database.",
      "metabolomics",
    ),
  ];
  const connectionGroups = [
    detailGroup(
      "Pathways",
      tableHtml(
        ["Reactome ID", "Pathway", "Mapped entity page", "Pathway page"],
        pathwayRows,
      ),
      "Direct human Reactome physical-entity mappings.",
    ),
  ];
  shell(
    `
      ${identityHeader("Metabolomics", record.id, record.name, record.url, "ChEBI ID")}
      <section class="gene-function">
        <div class="eyebrow">Source description</div>
        ${sourceTextBlock(record.description, record.url, record.descriptionSource)}
      </section>
      <section class="detail-stack">
        ${detailDisclosure("Identifiers and properties", tableHtml(["Field", "Source value"], identityRows), { count: identityRows.length, countNoun: "field" })}
        ${groupedDisclosure("Aging evidence", agingGroups, { count: evidenceRows.length, countNoun: "source record", id: "aging-evidence" })}
        ${groupedDisclosure("Related entities", connectionGroups, { count: pathwayRows.length, countNoun: "link" })}
      </section>
    `,
    "metabolite",
    "metabolomics",
  );
}

function renderPathway(record) {
  const supportRows = (record.modalitySupport ?? []).map((item) => {
    const entityType =
      item.key === "proteomics"
        ? "protein"
        : item.key === "metabolomics"
          ? "metabolite"
          : "gene";
    return [
      escapeHtml(item.label),
      formatValue(item.memberCount),
      (item.memberIds ?? [])
        .map((id) => indexedEntityLink(entityType, id, id, "table-link"))
        .join(", "),
    ];
  });
  const geneRows = (record.genes ?? []).map((item) => [
    entityLink("gene", item.symbol, item.symbol, "table-link"),
    escapeHtml(item.name),
    escapeHtml(item.physicalEntity),
    formatValue(item.evidenceCode),
    evidenceBadges(item.evidenceLayers, true),
    reactomeEntityLink(item),
  ]);
  const proteinRows = (record.proteins ?? []).map((item) => [
    entityLink("protein", item.id, item.id, "table-link"),
    escapeHtml(item.name),
    reactomeEntityLink(item),
  ]);
  const metaboliteRows = (record.metabolites ?? []).map((item) => [
    entityLink("metabolite", item.id, item.id, "table-link"),
    escapeHtml(item.name),
    reactomeEntityLink(item),
  ]);
  const propertyRows = [
    ["Reactome stable ID", sourcedValue(escapeHtml(record.id), record.recordUrl)],
    ["Species", sourcedValue(formatValue(record.species), record.recordUrl)],
    ["Source database", sourceLink(record.recordUrl, record.source)],
  ];
  const connectionGroups = [
    detailGroup(
      "Genes",
      tableHtml(
        ["Gene", "Approved name", "Mapped entity", "Evidence code", "Aging evidence", "Open in Reactome"],
        geneRows,
      ),
      "Human genes directly listed in the retained Reactome physical-entity mapping file.",
    ),
    detailGroup(
      "Proteins",
      tableHtml(
        ["UniProt accession", "Mapped entity", "Open in Reactome"],
        proteinRows,
      ),
      "Indexed proteins directly listed in the retained Reactome physical-entity mapping file.",
    ),
    detailGroup(
      "Metabolites",
      tableHtml(
        ["ChEBI ID", "Mapped entity", "Open in Reactome"],
        metaboliteRows,
      ),
      "Indexed metabolites directly listed in the retained Reactome physical-entity mapping file.",
    ),
  ];
  shell(
    `
      ${identityHeader("Pathways", record.id, record.name, record.url, "Reactome ID")}
      <section class="gene-function">
        <div class="eyebrow">Reactome description</div>
        ${sourceTextBlock(record.description, record.url, record.descriptionSource)}
      </section>
      <section class="detail-stack">
        ${detailDisclosure("Reactome diagram", `<div id="reactome-diagram"></div><p id="reactome-open">${sourceLink(`https://reactome.org/PathwayBrowser/#/${record.id}`, "Open in Reactome")}</p>`, { open: true })}
        ${detailDisclosure("Identifiers and properties", tableHtml(["Field", "Source value"], propertyRows), { count: propertyRows.length, countNoun: "field" })}
        ${detailDisclosure("Supporting aging-evidence modalities", tableHtml(["Modality", "Direct members", "Indexed entities"], supportRows), { count: supportRows.length, countNoun: "modality" })}
        ${groupedDisclosure("Related entities", connectionGroups, { count: geneRows.length + proteinRows.length + metaboliteRows.length, countNoun: "link" })}
      </section>
    `,
    "pathway",
    "pathways",
  );
  showReactomeDiagram(record);
}

// Shows the interactive Reactome diagram with the pathway's Related entities highlighted.
// One viewer serves the whole visit and moves into each pathway page, because the
// Reactome widget breaks when a second viewer is created on the same page.
let reactomeViewer, reactomeDiagram;
async function showReactomeDiagram(record) {
  const holder = document.getElementById("reactome-diagram");
  const link = document.querySelector("#reactome-open a");
  if (reactomeViewer) holder.append(reactomeViewer);
  const ids = [...record.genes.map((g) => g.symbol), ...record.proteins.map((p) => p.id), ...record.metabolites.map((m) => m.id.replace("CHEBI:", ""))];
  const res = await fetch("https://reactome.org/AnalysisService/identifiers/projection?interactors=false&pageSize=1&page=1",
    { method: "POST", headers: { "Content-Type": "text/plain" }, body: ids.join("\n") });
  const { token } = (await res.json()).summary;
  link.href = `https://reactome.org/PathwayBrowser/#/${record.id}&DTAB=AN&ANALYSIS=${token}`;
  if (!window.Reactome?.Diagram) await new Promise((resolve) => {
    window.onReactomeDiagramReady = resolve;
    document.head.append(Object.assign(document.createElement("script"), { src: "https://reactome.org/DiagramJs/diagram/diagram.nocache.js" }));
  });
  if (!holder.isConnected) return;
  if (!reactomeDiagram) {
    reactomeViewer = holder.appendChild(Object.assign(document.createElement("div"), { id: "reactome-viewer" }));
    reactomeDiagram = Reactome.Diagram.create({ proxyPrefix: "https://reactome.org", placeHolder: "reactome-viewer", width: holder.clientWidth, height: Math.max(600, Math.round(window.innerHeight * 0.8)) });
  }
  reactomeDiagram.loadDiagram(record.id);
  // The widget defaults to a 0-0 pathway-size filter, which excludes every pathway; widen it.
  reactomeDiagram.setAnalysisToken(token, { resource: "TOTAL", min: "1", max: "100000" });
}

function connectionsMap() {
  return `
    <section class="connection-panel atlas-connection">
      <div class="section-heading connection-heading">
        <div><div class="eyebrow">Atlas structure</div><h2>Evidence and biological context</h2></div>
        <p>Select an area to inspect its source records.</p>
      </div>
      <div class="connection-map" aria-label="Connected human evidence map">
        <svg viewBox="0 0 1260 390" role="img" aria-label="Connected evidence areas: Genomics, Epigenomics, Transcriptomics, Proteomics, Metabolomics, and Pathways.">
          <defs>
            <marker id="arrow" markerWidth="5" markerHeight="5" refX="4.5" refY="2.5" orient="auto">
              <path d="M0,0 L5,2.5 L0,5 Z"></path>
            </marker>
          </defs>
          <rect class="map-field" x="20" y="20" width="1220" height="350" rx="5"></rect>
          <rect class="dogma-field" x="48" y="55" width="770" height="190" rx="5"></rect>
          <text class="map-section-label" x="72" y="82">CENTRAL DOGMA</text>
          <line class="map-section-rule" x1="72" y1="96" x2="794" y2="96"></line>

          <line class="map-arrow" x1="250" y1="165" x2="365" y2="165"></line>
          <line class="map-arrow" x1="525" y1="165" x2="640" y2="165"></line>
          <path class="map-arrow" d="M250 310 C300 310 300 205 337 166"></path>
          <line class="map-arrow" x1="800" y1="165" x2="930" y2="165"></line>
          <path class="map-arrow" d="M800 310 C865 310 875 205 930 172"></path>

          <a href="#/module/genomics" class="svg-node" aria-label="Open Genomics">
            <rect x="90" y="126" width="160" height="78"></rect>
            <line class="node-accent gold" x1="90" y1="126" x2="250" y2="126"></line>
            <text class="node-title" x="170" y="151">Genomics</text>
            <text class="node-source node-source-compact" x="170" y="173">
              <tspan x="170" dy="0">Genes</tspan>
              <tspan x="170" dy="14">GenAge · LongevityMap</tspan>
            </text>
          </a>
          <a href="#/module/transcriptomics" class="svg-node" aria-label="Open Transcriptomics">
            <rect x="365" y="126" width="160" height="78"></rect>
            <line class="node-accent teal" x1="365" y1="126" x2="525" y2="126"></line>
            <text class="node-title node-title-compact" x="445" y="151">Transcriptomics</text>
            <text class="node-source node-source-compact" x="445" y="173">
              <tspan x="445" dy="0">Gene-level expression</tspan>
              <tspan x="445" dy="14">tAge · MSigDB</tspan>
            </text>
          </a>
          <a href="#/module/proteomics" class="svg-node" aria-label="Open Proteomics">
            <rect x="640" y="126" width="160" height="78"></rect>
            <line class="node-accent teal" x1="640" y1="126" x2="800" y2="126"></line>
            <text class="node-title" x="720" y="153">Proteomics</text>
            <text class="node-source" x="720" y="177">Proteins · OrganAge</text>
          </a>
          <a href="#/module/epigenomics" class="svg-node" aria-label="Open Epigenomics">
            <rect x="90" y="271" width="160" height="78"></rect>
            <line class="node-accent teal" x1="90" y1="271" x2="250" y2="271"></line>
            <text class="node-title" x="170" y="298">Epigenomics</text>
            <text class="node-source" x="170" y="322">CpG sites · cAge · bAge</text>
          </a>
          <a href="#/module/metabolomics" class="svg-node" aria-label="Open Metabolomics">
            <rect x="640" y="271" width="160" height="78"></rect>
            <line class="node-accent teal" x1="640" y1="271" x2="800" y2="271"></line>
            <text class="node-title" x="720" y="296">Metabolomics</text>
            <text class="node-source node-source-compact" x="720" y="318">
              <tspan x="720" dy="0">Metabolites</tspan>
              <tspan x="720" dy="14">MetaboAge DB</tspan>
            </text>
          </a>
          <a href="#/module/pathways" class="svg-node" aria-label="Open Pathways">
            <rect x="930" y="126" width="160" height="78"></rect>
            <line class="node-accent teal" x1="930" y1="126" x2="1090" y2="126"></line>
            <text class="node-title" x="1010" y="153">Pathways</text>
            <text class="node-source" x="1010" y="177">Reactome</text>
          </a>
        </svg>
      </div>
      <p class="connection-note">Arrows show the direct source mappings used for navigation. They do not claim biological effect or causality.</p>
    </section>`;
}

function renderMethods() {
  const sourceByName = Object.fromEntries(
    state.collections.sources.map((source) => [source.name, source]),
  );
  const rows = state.collections.modules.map((module) => [
    escapeHtml(module.label),
    module.sources
      .map((name) => externalLink(sourceByName[name]?.url, name))
      .join(" + "),
    escapeHtml(module.description),
  ]);
  shell(
    `
      ${pageHeader(
        "Scope and interpretation",
        "Methods",
        "A reduced static reference in which every displayed scientific statement is tied to a retained source.",
      )}
      <section class="prose-section">
        <h2>Gene selection</h2>
        <p>The gene index is the HGNC-normalized union of genes supported by the retained genomics, epigenomics, transcriptomics, and proteomics sources. Source-specific criteria are applied before the union is formed, and provenance is preserved rather than treating the evidence types as equivalent.</p>
      </section>
      <section class="prose-section">
        <h2>Published areas</h2>
        ${tableHtml(["Area", "Retained source", "Use"], rows, { limit: 20 })}
      </section>
      <section class="prose-section">
        <h2>Record organization</h2>
        <p><strong>Aging evidence</strong> contains retained source records that directly report an aging, longevity, mortality, or age-model result for the displayed entity. <strong>Related entities</strong> contains direct source mappings used to navigate between an entity and a gene or pathway. A related-entity link is biological context and is not treated as an aging association or a causal relationship.</p>
      </section>
      <section class="prose-section">
        <h2>Direct pathway mappings</h2>
        <p>${externalLink("https://reactome.org/", "Reactome")} supplies the human gene, protein, and metabolite pathway mappings. The published candidate set requires direct support from at least two independent retained aging-evidence modalities. Shared pathway membership is not converted into a gene-metabolite relationship.</p>
      </section>
      <section class="prose-section">
        <h2>Scientific boundaries</h2>
        <ul class="method-list">
          ${state.manifest.scientificRules.map((rule) => `<li>${escapeHtml(rule)}</li>`).join("")}
        </ul>
      </section>
    `,
    "methods",
  );
}

function renderSources() {
  const groups = state.collections.sources.reduce((result, item) => {
    (result[item.group] ??= []).push(item);
    return result;
  }, {});
  shell(
    `
      ${pageHeader(
        "Source landscape",
        "Sources",
        "Evidence sources and the identity resources required to interpret them.",
      )}
      ${Object.entries(groups)
        .map(
          ([group, sources]) => `
            <section class="source-group">
              <div class="eyebrow">${escapeHtml(group)}</div>
              ${sources
                .map(
                  (source) => `
                    <div class="source-row">
                      <div><h2>${escapeHtml(source.name)}</h2><p>${escapeHtml(source.role)}</p></div>
                      <div class="source-actions">
                        ${externalLink(
                          source.url,
                          source.name === "tAge"
                            ? "Supplementary Table 2 (XLSX)"
                            : "Open data source",
                        )}
                        ${source.publicationUrl ? externalLink(source.publicationUrl, "Publication") : ""}
                      </div>
                    </div>`,
                )
                .join("")}
            </section>`,
        )
        .join("")}
    `,
    "sources",
  );
}

function renderNotFound(type, id) {
  shell(
    `
      ${pageHeader(
        "Record not found",
        id,
        `No indexed ${ENTITY_LABELS[type]?.toLowerCase() ?? "record"} was found under this identifier.`,
      )}
      <a class="primary-link" href="#/atlas">Return to Atlas search</a>
    `,
    type,
    ENTITY_MODULES[type] ?? "",
  );
}

async function renderEntity(type, id, focus = "") {
  const activeModule =
    focus && moduleDefinition(focus)
      ? focus
      : type === "gene"
        ? ""
        : ENTITY_MODULES[type];
  shell(
    `<div class="loading-state">Loading ${escapeHtml(ENTITY_LABELS[type])}...</div>`,
    type,
    activeModule,
  );
  const record = await loadEntity(type, id);
  if (!record) {
    renderNotFound(type, id);
    return;
  }
  if (type === "gene") renderGene(record, focus);
  else if (type === "cpg") renderCpg(record);
  else if (type === "protein") renderProtein(record);
  else if (type === "metabolite") renderMetabolite(record);
  else if (type === "pathway") renderPathway(record);
}

async function route() {
  const { section, id, focus, params } = parseRoute();
  window.scrollTo(0, 0);
  if (section === "atlas" || section === "connections") renderAtlas(params);
  else if (section === "module") renderModule(id, params);
  else if (section === "methods") renderMethods();
  else if (section === "sources") renderSources();
  else if (ENTITY_LABELS[section] && id) await renderEntity(section, id, focus);
  else renderNotFound("record", id || section);
}

async function initialize() {
  try {
    [state.manifest, state.collections, state.searchIndex] = await Promise.all([
      getJson("data/manifest.json"),
      getJson("data/collections.json"),
      getJson("data/search-index.json"),
    ]);
    await route();
    window.addEventListener("hashchange", route);
  } catch (error) {
    app.innerHTML = `
      <div class="fatal-error">
        <h1>Unable to load the atlas</h1>
        <p>${escapeHtml(error.message)}</p>
      </div>`;
  }
}

initialize();
