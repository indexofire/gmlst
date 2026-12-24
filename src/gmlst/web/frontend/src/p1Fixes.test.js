import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";

import * as vue from "vue";
import { compileTemplate, parse as parseSfc } from "@vue/compiler-sfc";

import {
  fetchDistanceMatrix,
  fetchMst,
  parseClusterThreshold,
} from "./mstApi.js";

const SRC_DIR = path.dirname(fileURLToPath(import.meta.url));
const COMPONENTS_DIR = path.join(SRC_DIR, "components");

/**
 * Load a Vue SFC's `<script>` export default object in Node ESM by resolving
 * relative `.js` imports to absolute file URLs and stubbing child `.vue` imports.
 */
async function loadSfcOptions(sfcPath) {
  const source = fs.readFileSync(sfcPath, "utf8");
  const { descriptor } = parseSfc(source, { filename: sfcPath });
  const baseDir = path.dirname(sfcPath);
  let code = descriptor.script?.content || "";

  // Stub child .vue component imports (not needed for script method tests).
  code = code.replace(
    /^import\s+(\w+)\s+from\s+["']([^"']+\.vue)["'];?\s*$/gm,
    "const $1 = {};",
  );
  // Resolve relative .js imports to absolute file:// URLs for data-URL ESM import.
  code = code.replace(
    /(from\s+["'])(\.\.?\/[^"']+)(["'])/g,
    (_, prefix, relPath, suffix) => {
      const absUrl = pathToFileURL(path.resolve(baseDir, relPath)).href;
      return `${prefix}${absUrl}${suffix}`;
    },
  );
  // Resolve bare `d3` and `vue` imports to their package entry file URLs.
  const d3Entry = pathToFileURL(
    path.resolve(SRC_DIR, "../node_modules/d3/src/index.js"),
  ).href;
  code = code.replace(/(from\s+["'])d3(["'])/g, `$1${d3Entry}$2`);
  const vueEntry = import.meta.resolve("vue");
  code = code.replace(/(from\s+["'])vue(["'])/g, `$1${vueEntry}$2`);

  const dataUrl = `data:text/javascript;base64,${Buffer.from(code, "utf8").toString("base64")}`;
  const mod = await import(dataUrl);
  return mod.default;
}

/**
 * Compile a Vue SFC's `<template>` into an executable render function.
 */
function compileSfcRender(sfcPath) {
  const source = fs.readFileSync(sfcPath, "utf8");
  const { descriptor } = parseSfc(source, { filename: sfcPath });
  const compiled = compileTemplate({
    id: path.basename(sfcPath),
    filename: sfcPath,
    source: descriptor.template.content,
    compilerOptions: { mode: "function" },
  });
  assert.equal(compiled.errors.length, 0, `Template compile errors: ${compiled.errors}`);
  return new Function("Vue", compiled.code)(vue);
}

/**
 * Create a lightweight component instance bound with `data()`, `computed`, and `methods`.
 */
function createComponentInstance(options, extra = {}) {
  const prevDoc = globalThis.document;
  if (!globalThis.document) {
    globalThis.document = {
      querySelector: () => null,
      documentElement: {
        lang: "en",
        attributes: {},
        setAttribute(k, v) { this.attributes[k] = v; },
        removeAttribute(k) { delete this.attributes[k]; },
      },
    };
  }
  let state;
  try {
    state = typeof options.data === "function" ? options.data.call(extra) : {};
  } finally {
    if (!prevDoc) {
      delete globalThis.document;
    }
  }
  const instance = Object.assign(state, {
    $refs: {},
    $nextTick: (fn) => Promise.resolve().then(() => fn?.()),
    $emit: () => {},
    ...extra,
  });
  for (const [key, fn] of Object.entries(options.computed || {})) {
    Object.defineProperty(instance, key, {
      get: fn,
      enumerable: true,
      configurable: true,
    });
  }
  for (const [key, fn] of Object.entries(options.methods || {})) {
    instance[key] = fn.bind(instance);
  }
  return instance;
}

function makeFakeDocument() {
  const attrs = new Map();
  return {
    querySelector: () => null,
    documentElement: {
      lang: "en",
      setAttribute(k, v) { attrs.set(k, v); },
      removeAttribute(k) { attrs.delete(k); },
      getAttribute(k) { return attrs.get(k) ?? null; },
    },
    body: {
      appendChild() {},
    },
    createElement() {
      return {
        click() {},
        remove() {},
        getContext() { return null; },
      };
    },
  };
}

function withGlobals(overrides, fn) {
  const saved = new Map();
  for (const [key, value] of Object.entries(overrides)) {
    saved.set(key, Object.getOwnPropertyDescriptor(globalThis, key));
    Object.defineProperty(globalThis, key, {
      value,
      writable: true,
      configurable: true,
    });
  }
  const restore = () => {
    for (const [key, desc] of saved.entries()) {
      if (desc) {
        Object.defineProperty(globalThis, key, desc);
      } else {
        delete globalThis[key];
      }
    }
  };
  try {
    const res = fn();
    if (res && typeof res.then === "function") {
      return res.finally(restore);
    }
    restore();
    return res;
  } catch (err) {
    restore();
    throw err;
  }
}

const SAMPLE_GRAPH = {
  nodes: [
    { id: 0, label: "S1", cluster_id: 0, member_count: 1, members: ["S1"], meta: { region: "North" } },
    { id: 1, label: "S2", cluster_id: 0, member_count: 1, members: ["S2"], meta: { region: "South" } },
  ],
  edges: [
    { source: 0, target: 1, weight: 2, source_label: "S1", target_label: "S2", mismatch_loci: ["L1", "L2"] },
  ],
  cluster_summary: [{ cluster_id: 0, sample_count: 2, node_count: 2 }],
  metadata_fields: ["region"],
  table_rows: [
    { id: 0, sample_id: "S1", cluster_id: 0, member_count: 1, meta: { region: "North" } },
    { id: 1, sample_id: "S2", cluster_id: 0, member_count: 1, meta: { region: "South" } },
  ],
  sample_count: 2,
};

const AppOptions = await loadSfcOptions(path.join(SRC_DIR, "App.vue"));
const PairDrawerOptions = await loadSfcOptions(path.join(COMPONENTS_DIR, "PairDetailDrawer.vue"));

// ── Task 3: mstApi.js clusterThreshold parsing ─────────────────────────────

test("parseClusterThreshold rejects empty/blank/null/boolean/negative values and accepts valid non-negative integers", () => {
  assert.equal(parseClusterThreshold(""), null);
  assert.equal(parseClusterThreshold("   "), null);
  assert.equal(parseClusterThreshold(null), null);
  assert.equal(parseClusterThreshold(undefined), null);
  assert.equal(parseClusterThreshold(false), null);
  assert.equal(parseClusterThreshold(true), null);
  assert.equal(parseClusterThreshold([]), null);
  assert.equal(parseClusterThreshold({}), null);
  assert.equal(parseClusterThreshold(-1), null);
  assert.equal(parseClusterThreshold("abc"), null);
  assert.equal(parseClusterThreshold(Number.NaN), null);
  assert.equal(parseClusterThreshold(Number.POSITIVE_INFINITY), null);

  assert.equal(parseClusterThreshold(0), 0);
  assert.equal(parseClusterThreshold("0"), 0);
  assert.equal(parseClusterThreshold(" 4 "), 4);
  assert.equal(parseClusterThreshold(2.9), 2);
});

test("fetchMst and fetchDistanceMatrix omit cluster_threshold when input is cleared ('') or null, but keep explicit 0", async () => {
  const bodies = [];
  await withGlobals({
    fetch: async (_endpoint, options) => {
      bodies.push(JSON.parse(options.body));
      return { ok: true, json: async () => ({}) };
    },
  }, async () => {
    await fetchMst({ tsv: "a", clusterThreshold: "" });
    await fetchMst({ tsv: "a", clusterThreshold: "   " });
    await fetchMst({ tsv: "a", clusterThreshold: null });
    await fetchMst({ tsv: "a", clusterThreshold: 0 });
    await fetchDistanceMatrix({ tsv: "a", clusterThreshold: "" });
    await fetchDistanceMatrix({ tsv: "a", clusterThreshold: null });
    await fetchDistanceMatrix({ tsv: "a", clusterThreshold: "0" });
  });

  assert.equal("cluster_threshold" in bodies[0], false);
  assert.equal("cluster_threshold" in bodies[1], false);
  assert.equal("cluster_threshold" in bodies[2], false);
  assert.equal(bodies[3].cluster_threshold, 0);
  assert.equal("cluster_threshold" in bodies[4], false);
  assert.equal("cluster_threshold" in bodies[5], false);
  assert.equal(bodies[6].cluster_threshold, 0);
});

// ── Task 1: unmounted $refs.svg guards ─────────────────────────────────────

test("redrawFromLastData updates graph state and legend without throwing when $refs.svg is unmounted in non-graph views", () => {
  const vm = createComponentInstance(AppOptions);
  vm.graphData = SAMPLE_GRAPH;
  vm.lastData = SAMPLE_GRAPH;
  vm.metadataFields = ["region"];
  vm.colorBy = "region";
  vm.analysisView = "stats";
  vm.$refs = {}; // <svg ref="svg"> is unmounted

  assert.doesNotThrow(() => vm.redrawFromLastData());
  assert.equal(vm.graphGroup, null);
  assert.equal(vm.currentRenderedGraph.nodes.length, 2);
  assert.equal(vm.legendItems.length, 2);
  assert.equal(vm.edgeWeightMax, 2);
  assert.equal(vm._createGraphScaffold(), null);
});

test("exportSvg guards against unmounted $refs.svg and sets an error status instead of throwing", () => {
  const vm = createComponentInstance(AppOptions);
  vm.analysisView = "matrix";
  vm.locale = "en";
  vm.$refs = {};

  assert.doesNotThrow(() => vm.exportSvg());
  assert.equal(vm.statusKind, "error");
  assert.match(vm.statusMessage, /SVG/);

  vm.locale = "zh";
  assert.doesNotThrow(() => vm.exportSvg());
  assert.equal(vm.statusKind, "error");
  assert.match(vm.statusMessage, /SVG/);
});

// ── Task 2: stale cross-view artifacts, filters, and session restore ───────

test("_resetViewState clears stale edge/branch/collapse/view/table filters", () => {
  const vm = createComponentInstance(AppOptions);
  vm.maxWeight = "15";
  vm.edgeWeightThreshold = 15;
  vm.edgeWeightMax = 40;
  vm.collapseThreshold = 5;
  vm.longBranchMode = "shorten";
  vm.longBranchThreshold = 20;
  vm.viewFilterMode = "component";
  vm.tableQuery = "S1";
  vm.tableSelectionOnly = true;
  vm.heatmapLocusQuery = "arcC";

  vm._resetViewState({ metadata_fields: [], table_rows: [] }, "graph");

  assert.equal(vm.maxWeight, "");
  assert.equal(vm.edgeWeightThreshold, 0);
  assert.equal(vm.edgeWeightMax, 0);
  assert.equal(vm.collapseThreshold, 0);
  assert.equal(vm.longBranchMode, "normal");
  assert.equal(vm.longBranchThreshold, 0);
  assert.equal(vm.viewFilterMode, "all");
  assert.equal(vm.tableQuery, "");
  assert.equal(vm.tableSelectionOnly, false);
  assert.equal(vm.heatmapLocusQuery, "");
});

test("changing profile or metadata input invalidates stale graph, matrix, heatmap, and summary state", () => {
  const vm = createComponentInstance(AppOptions);
  vm.tsvText = "sample\tL1\nS1\t1\n";
  vm.graphData = SAMPLE_GRAPH;
  vm.lastData = SAMPLE_GRAPH;
  vm.distanceMatrix = [[0, 1], [1, 0]];
  vm.matrixLabels = ["S1", "S2"];
  vm.matrixTableRows = SAMPLE_GRAPH.table_rows;
  vm.heatmapLabels = ["S1", "S2"];
  vm.heatmapLoci = ["L1"];
  vm.heatmapCells = [[{ allele: "1" }], [{ allele: "2" }]];
  vm.clusterSummary = SAMPLE_GRAPH.cluster_summary;
  vm.pairDetail = { summary: { distance: 1 } };
  vm.pairDetailOpen = true;
  vm.summary = { nodes: 2, edges: 1, metaFields: 1 };
  vm.statsMeta = { kind: "mst", nodes: 2, edges: 1, samples: 2 };

  vm.onTsvInput({ target: { value: "sample\tL1\nS9\t9\n" } });

  assert.equal(vm.graphData, null);
  assert.equal(vm.lastData, null);
  assert.deepEqual(vm.distanceMatrix, []);
  assert.deepEqual(vm.matrixLabels, []);
  assert.deepEqual(vm.heatmapLoci, []);
  assert.deepEqual(vm.heatmapCells, []);
  assert.deepEqual(vm.clusterSummary, []);
  assert.equal(vm.pairDetail, null);
  assert.equal(vm.pairDetailOpen, false);
  assert.deepEqual(vm.summary, { nodes: "-", edges: "-", metaFields: "-" });
  assert.equal(vm.statsMeta, null);
});

test("rebuilding matrix with different clusterThreshold invalidates stale graphData; buildAlleleHeatmap clears clusterSummary while preserving statsData clusterCount", async () => {
  const vm = createComponentInstance(AppOptions);
  vm.tsvText = "sample\tL1\nS1\t1\nS2\t2\n";
  vm.clusterThreshold = 1;

  await withGlobals({
    fetch: async (endpoint) => {
      if (endpoint === "/api/mst") {
        return { ok: true, json: async () => SAMPLE_GRAPH };
      }
      if (endpoint === "/api/distance-matrix") {
        return {
          ok: true,
          json: async () => ({
            labels: ["S1", "S2"],
            matrix: [[0, 2], [2, 0]],
            table_rows: SAMPLE_GRAPH.table_rows,
            cluster_summary: [{ cluster_id: 0, sample_count: 2, node_count: 2 }],
            metadata_fields: ["region"],
          }),
        };
      }
      if (endpoint === "/api/allele-heatmap") {
        return {
          ok: true,
          json: async () => ({
            labels: ["S1", "S2"],
            loci: ["L1"],
            cells: [[{ allele: "1" }], [{ allele: "2" }]],
            table_rows: [
              { id: 0, sample_id: "S1", cluster_id: -1, member_count: 1, meta: {} },
              { id: 1, sample_id: "S2", cluster_id: -1, member_count: 1, meta: {} },
            ],
            metadata_fields: ["region"],
          }),
        };
      }
      throw new Error(`unexpected endpoint ${endpoint}`);
    },
  }, async () => {
    // 1. Build MST (threshold=1) in stats view (no SVG mounted)
    await vm.buildMst("stats");
    assert.ok(vm.graphData);
    assert.equal(vm.clusterSummary.length, 1);

    // 2. Build Matrix with SAME inputs -> graphData preserved
    await vm.buildDistanceMatrix();
    assert.ok(vm.graphData);
    assert.equal(vm.distanceMatrix.length, 2);

    // 3. Build Heatmap with SAME inputs -> clusterSummary cleared, -1 excluded from clusterOptions, statsData still reads graphSource.cluster_summary
    await vm.buildAlleleHeatmap();
    assert.deepEqual(vm.clusterSummary, []);
    assert.deepEqual(vm.clusterOptions, []);
    assert.ok(vm.graphData);
    assert.equal(vm.statsData.clusterCount, 1);

    // 4. Change clusterThreshold and rebuild Matrix -> stale graphData invalidated!
    vm.clusterThreshold = 5;
    await vm.buildDistanceMatrix();
    assert.equal(vm.graphData, null);
    assert.equal(vm.hasGraphData, false);
    assert.equal(vm.distanceMatrix.length, 2);
  });
});

test("applySessionPayload clears prior pairDetail/alleleFasta/statsMeta and restores non-graph view without throwing", async () => {
  const fakeDoc = makeFakeDocument();
  await withGlobals({
    document: fakeDoc,
    location: { pathname: "/", search: "" },
    history: { replaceState() {} },
  }, async () => {
    const vm = createComponentInstance(AppOptions);
    vm.pairDetail = { summary: { distance: 3 } };
    vm.pairDetailOpen = true;
    vm.alleleFastaText = ">L1_1\nATG";
    vm.alleleFastaFileName = "demo.fasta";
    vm.isDemoAlleleFasta = true;
    vm.summary = { nodes: 99, edges: 98, metaFields: 5 };
    vm.statsMeta = { kind: "mst", nodes: 99, edges: 98, samples: 99 };
    vm.$refs = {};

    vm.applySessionPayload({
      inputs: { tsv: "sample\tL1\nA\t1\nB\t2\n", metadata_tsv: "" },
      options: { analysis_view: "matrix" },
      response: {
        labels: ["A", "B"],
        matrix: [[0, 1], [1, 0]],
        table_rows: [],
        metadata_fields: [],
      },
    });
    await Promise.resolve();

    assert.equal(vm.pairDetail, null);
    assert.equal(vm.pairDetailOpen, false);
    assert.equal(vm.alleleFastaText, "");
    assert.equal(vm.alleleFastaFileName, "");
    assert.equal(vm.isDemoAlleleFasta, false);
    assert.equal(vm.analysisView, "matrix");
    assert.deepEqual(vm.statsMeta, { kind: "matrix", size: 2 });
    assert.equal(vm.summary.nodes, 2);
  });
});

// ── Task 3: localStorage guards ────────────────────────────────────────────

test("initTheme and cycleTheme handle localStorage SecurityError/QuotaExceededError cleanly", () => {
  const fakeDoc = makeFakeDocument();
  const throwingStorage = {
    getItem() { throw new DOMException("blocked", "SecurityError"); },
    setItem() { throw new DOMException("quota", "QuotaExceededError"); },
    removeItem() { throw new DOMException("blocked", "SecurityError"); },
  };
  withGlobals({
    document: fakeDoc,
    localStorage: throwingStorage,
    location: { pathname: "/", search: "" },
    history: { replaceState() {} },
  }, () => {
    const vm = createComponentInstance(AppOptions);
    assert.doesNotThrow(() => vm.initTheme());
    assert.equal(vm.theme, "auto");

    assert.doesNotThrow(() => vm.cycleTheme());
    assert.equal(vm.theme, "light");
    assert.equal(fakeDoc.documentElement.getAttribute("data-theme"), "light");

    assert.doesNotThrow(() => vm.cycleTheme());
    assert.equal(vm.theme, "dark");
    assert.equal(fakeDoc.documentElement.getAttribute("data-theme"), "dark");

    assert.doesNotThrow(() => vm.cycleTheme());
    assert.equal(vm.theme, "auto");
    assert.equal(fakeDoc.documentElement.getAttribute("data-theme"), null);
  });
});

// ── Task 3: file input value reset ─────────────────────────────────────────

test("App.vue and PairDetailDrawer.vue file upload handlers reset input.value on both success and failure", async () => {
  const vm = createComponentInstance(AppOptions);
  const goodFile = { name: "test.tsv", size: 16, text: async () => "sample\tL1\nS1\t1\n" };
  const badFile = { name: "huge.tsv", size: 600 * 1024 * 1024, text: async () => "" };

  for (const handlerName of [
    "onFileChange",
    "onAlleleFastaFileChange",
    "onMetadataFileChange",
    "onSessionFileChange",
  ]) {
    const okInput = { value: "C:\\fakepath\\test.tsv", files: [goodFile] };
    await vm[handlerName]({ target: okInput });
    assert.equal(okInput.value, "", `${handlerName} should reset input.value on success/parse`);

    const errInput = { value: "C:\\fakepath\\huge.tsv", files: [badFile] };
    await vm[handlerName]({ target: errInput });
    assert.equal(errInput.value, "", `${handlerName} should reset input.value on error`);
  }

  const emitted = [];
  const drawer = createComponentInstance(PairDrawerOptions, {
    $emit: (...args) => emitted.push(args),
  });
  const okFastaInput = {
    value: "C:\\fakepath\\alleles.fa",
    files: [{ name: "alleles.fa", size: 12, text: async () => ">L1_1\nATG\n" }],
  };
  await drawer.onFastaFileChange({ target: okFastaInput });
  assert.equal(okFastaInput.value, "");
  assert.equal(emitted[0][0], "upload-fasta");

  const errFastaInput = { value: "C:\\fakepath\\huge.fa", files: [badFile] };
  await drawer.onFastaFileChange({ target: errFastaInput });
  assert.equal(errFastaInput.value, "");
  assert.ok(drawer.fastaError.length > 0);
});

// ── Task 3: zoom floor without 0.15 upward snap ────────────────────────────

test("handleWheel, zoomOut, and pinch do not snap upward to 0.15 when tree fits at smaller scale", () => {
  withGlobals({
    requestAnimationFrame: () => 1,
    cancelAnimationFrame: () => {},
  }, () => {
    const vm = createComponentInstance(AppOptions);
    vm._cam = { scale: 0.06, tx: 0, ty: 0 };
    vm.view = { scale: 0.06, tx: 0, ty: 0 };
    vm._fitScale = 0.06;
    vm.graphGroup = { setAttribute() {} };
    vm.$refs = {
      svg: {
        viewBox: { baseVal: { width: 1400, height: 900 } },
        querySelector: () => null,
      },
    };
    vm._drawScaleBar = () => {};
    vm._scheduleSemanticZoomLOD = () => {};
    vm._scheduleZoomSettle = () => {};
    vm.clientPointToSvg = () => ({ x: 700, y: 450 });

    // Wheel zoom out from 0.06 should decrease scale, never snap up to 0.15
    vm.handleWheel({ preventDefault() {}, deltaY: 100, clientX: 700, clientY: 450 });
    assert.ok(vm._cam.scale < 0.06, `expected wheel-out scale < 0.06, got ${vm._cam.scale}`);

    // zoomOut button from 0.06 should decrease scale
    vm._cam.scale = 0.06;
    vm.view.scale = 0.06;
    vm.zoomOut();
    assert.ok(vm.view.scale < 0.06, `expected zoomOut scale < 0.06, got ${vm.view.scale}`);

    // Pinch zoom out from 0.06 should decrease scale
    vm._gesture = {
      kind: "pinch",
      start: { dist: 100, scale: 0.06, tx: 0, ty: 0, cx: 700, cy: 450 },
    };
    vm.onTouchMove({
      preventDefault() {},
      touches: [{ clientX: 660, clientY: 450 }, { clientX: 740, clientY: 450 }],
    });
    assert.ok(vm._cam.scale < 0.06, `expected pinch-out scale < 0.06, got ${vm._cam.scale}`);
  });
});

// ── Task 3: exportPng error handling ───────────────────────────────────────

test("exportPng handles zero canvas dimensions, Image load errors, and null toBlob cleanly", async () => {
  const fakeDoc = makeFakeDocument();

  // 1) Zero dimensions
  await withGlobals({ document: fakeDoc }, async () => {
    const vm = createComponentInstance(AppOptions);
    vm.$refs = {
      svg: { getBoundingClientRect: () => ({ width: 0, height: 0 }) },
    };
    await assert.doesNotReject(() => vm.exportPng());
    assert.equal(vm.statusKind, "error");
    assert.match(vm.statusMessage, /dimensions/i);
  });

  // 2) Image.onerror rejection caught cleanly
  class FailingImage {
    set src(_v) {
      queueMicrotask(() => this.onerror?.(new Error("decode fail")));
    }
  }
  await withGlobals({
    document: fakeDoc,
    XMLSerializer: class { serializeToString() { return "<svg/>"; } },
    Image: FailingImage,
  }, async () => {
    const vm = createComponentInstance(AppOptions);
    vm.$refs = {
      svg: { getBoundingClientRect: () => ({ width: 400, height: 300 }) },
    };
    await assert.doesNotReject(() => vm.exportPng());
    assert.equal(vm.statusKind, "error");
    assert.match(vm.statusMessage, /PNG export failed/i);
  });

  // 3) Null toBlob reported as error status
  class SucceedingImage {
    set src(_v) {
      queueMicrotask(() => this.onload?.());
    }
  }
  const nullBlobDoc = {
    ...fakeDoc,
    createElement: (tag) => {
      if (tag === "canvas") {
        return {
          width: 0,
          height: 0,
          getContext: () => ({ fillStyle: "", fillRect() {}, drawImage() {} }),
          toBlob: (cb) => cb(null),
        };
      }
      return fakeDoc.createElement(tag);
    },
  };
  await withGlobals({
    document: nullBlobDoc,
    XMLSerializer: class { serializeToString() { return "<svg/>"; } },
    Image: SucceedingImage,
    getComputedStyle: () => ({ getPropertyValue: () => "#ffffff" }),
  }, async () => {
    const vm = createComponentInstance(AppOptions);
    vm.$refs = {
      svg: { getBoundingClientRect: () => ({ width: 400, height: 300 }) },
    };
    await assert.doesNotReject(() => vm.exportPng());
    assert.equal(vm.statusKind, "error");
    assert.match(vm.statusMessage, /encode/i);
  });
});

// ── Task 3: SummaryView & StatsView unique outlier keys ────────────────────

function collectVNodeKeysByClass(vnode, className, out = []) {
  if (!vnode || typeof vnode !== "object") return out;
  if (typeof vnode.props?.class === "string" && vnode.props.class.split(/\s+/).includes(className)) {
    out.push(vnode.key);
  }
  if (Array.isArray(vnode.children)) {
    for (const child of vnode.children) {
      collectVNodeKeysByClass(child, className, out);
    }
  }
  return out;
}

test("SummaryView and StatsView assign unique VNode keys when multiple outlier edges share a source or concatenated id", () => {
  const outliers = [
    { source: "S1", target: "S2", weight: 50 },
    { source: "S1", target: "S3", weight: 60 },
    { source: "A1", target: "2", weight: 70 },
    { source: "A", target: "12", weight: 70 },
  ];

  const summaryRender = compileSfcRender(path.join(COMPONENTS_DIR, "SummaryView.vue"));
  const summaryVNode = summaryRender({
    summary: {
      sample_count: 5,
      mst_summary: { edges: 4, weight_median: 50 },
      cluster_count: 2,
      outliers,
      top_variable_nodes: [],
      suggested_analysis: [],
    },
    formatNumber: (n) => String(n),
    t: (k) => k,
  }, []);
  const summaryKeys = collectVNodeKeysByClass(summaryVNode, "summary-outlier-row");
  assert.equal(summaryKeys.length, 4);
  assert.equal(new Set(summaryKeys).size, 4, `Duplicate SummaryView keys: ${summaryKeys}`);

  const statsRender = compileSfcRender(path.join(COMPONENTS_DIR, "StatsView.vue"));
  const statsVNode = statsRender({
    stats: {
      nodeCount: 5,
      edgeCount: 4,
      clusterCount: 2,
      zeroWeightCount: 0,
      weightMin: 1,
      weightQ25: 10,
      weightMedian: 50,
      weightQ75: 65,
      weightMax: 70,
      histogram: [],
      topDegree: [],
      outliers,
    },
    formatNumber: (n) => String(n),
    t: (k) => k,
  }, []);
  const statsKeys = collectVNodeKeysByClass(statsVNode, "stats-outlier");
  assert.equal(statsKeys.length, 4);
  assert.equal(new Set(statsKeys).size, 4, `Duplicate StatsView keys: ${statsKeys}`);
});

test("all Vue SFCs keep <style> tags absent or empty per AGENTS.md", () => {
  const vueFiles = [
    path.join(SRC_DIR, "App.vue"),
    ...fs.readdirSync(COMPONENTS_DIR)
      .filter((f) => f.endsWith(".vue"))
      .map((f) => path.join(COMPONENTS_DIR, f)),
  ];
  for (const file of vueFiles) {
    const { descriptor } = parseSfc(fs.readFileSync(file, "utf8"), { filename: file });
    for (const styleBlock of descriptor.styles) {
      assert.equal(styleBlock.content.trim(), "", `${path.basename(file)} must keep <style> empty`);
    }
  }
});

test("edge weight threshold slider preserves MST topology and edgeWeightMax across drags including below min weight", () => {
  const vm = createComponentInstance(AppOptions);
  const graph = {
    nodes: [
      { id: 0, label: "S1", member_count: 1, cluster_id: 1, meta: { region: "CN" }, meta_breakdown: { region: { CN: 1 } } },
      { id: 1, label: "S2", member_count: 1, cluster_id: 1, meta: { region: "JP" }, meta_breakdown: { region: { JP: 1 } } },
      { id: 2, label: "S3", member_count: 1, cluster_id: 2, meta: { region: "CN" }, meta_breakdown: { region: { CN: 1 } } },
    ],
    edges: [
      { source: 0, target: 1, weight: 5 },
      { source: 1, target: 2, weight: 20 },
    ],
    metadata_fields: ["region"],
    layout: { root_id: 0 },
  };
  vm.graphData = graph;
  vm.lastData = graph;
  vm.analysisView = "stats";
  vm.$refs = {};

  vm.redrawFromLastData();
  assert.equal(vm.edgeWeightMax, 20);
  assert.equal(vm.currentRenderedGraph.edges.length, 2);
  const basePositions = new Map(
    vm.currentRenderedGraph.nodes.map((n) => [n.id, [n.x, n.y]]),
  );

  // Drag below minimum edge weight (1 < 5): edges hide, topology and edgeWeightMax stay intact.
  vm.edgeWeightThreshold = 1;
  vm.maxWeight = "1";
  vm.redrawFromLastData();
  assert.equal(vm.edgeWeightMax, 20);
  assert.equal(vm.edgeWeightThreshold, 1);
  assert.equal(vm.maxWeight, "1");
  assert.equal(vm.currentRenderedGraph.edges.length, 0);
  assert.equal(vm.totalEdgeCount, 2);
  assert.equal(vm.filteredEdgeCount, 0);
  for (const node of vm.currentRenderedGraph.nodes) {
    assert.deepEqual([node.x, node.y], basePositions.get(node.id));
  }

  // Drag up to 10: weight-5 edge reappears without toggling other switches.
  vm.edgeWeightThreshold = 10;
  vm.maxWeight = "10";
  vm.redrawFromLastData();
  assert.equal(vm.edgeWeightMax, 20);
  assert.equal(vm.currentRenderedGraph.edges.length, 1);
  assert.equal(vm.currentRenderedGraph.edges[0].weight, 5);
  assert.equal(vm.filteredEdgeCount, 1);
  for (const node of vm.currentRenderedGraph.nodes) {
    assert.deepEqual([node.x, node.y], basePositions.get(node.id));
  }

  // Drag back to 0 (All): both edges visible again.
  vm.edgeWeightThreshold = 0;
  vm.maxWeight = "";
  vm.redrawFromLastData();
  assert.equal(vm.currentRenderedGraph.edges.length, 2);
});

test("onColorByChange clears stale legend filters and recolors nodes immediately", () => {
  const vm = createComponentInstance(AppOptions);
  const graph = {
    nodes: [
      { id: 0, label: "S1", member_count: 1, cluster_id: 1, meta: { ST: "1", Country: "CN" }, meta_breakdown: { ST: { "1": 1 }, Country: { CN: 1 } } },
      { id: 1, label: "S2", member_count: 1, cluster_id: 1, meta: { ST: "2", Country: "JP" }, meta_breakdown: { ST: { "2": 1 }, Country: { JP: 1 } } },
    ],
    edges: [{ source: 0, target: 1, weight: 3 }],
    metadata_fields: ["ST", "Country"],
    layout: { root_id: 0 },
  };
  vm.graphData = graph;
  vm.lastData = graph;
  vm.metadataFields = ["ST", "Country"];
  vm.colorBy = "ST";
  vm.hiddenLegendValues = { "1": true };
  vm.legendSelectValue = "1";
  vm.analysisView = "stats";
  vm.$refs = {};

  vm.colorBy = "Country";
  vm.onColorByChange();

  assert.deepEqual(vm.hiddenLegendValues, {});
  assert.equal(vm.legendSelectValue, "");
  assert.deepEqual(
    vm.legendItems.map((i) => i.value).sort(),
    ["CN", "JP"],
  );
  const colors = vm.currentRenderedGraph.nodes.map((n) => n.color);
  assert.notEqual(colors[0], colors[1]);
  assert.equal(vm.currentRenderedGraph.nodes.every((n) => !n.legendDimmed), true);
});

test("_drawSvgLegend embeds metadata legend into <svg> for static exports and respects toggle & dragged position", () => {
  const makeFakeEl = (tag) => {
    const attrs = new Map();
    const children = [];
    const el = {
      tagName: tag,
      attributes: attrs,
      children,
      textContent: "",
      classList: {
        add() {},
        remove() {},
      },
      setAttribute(k, v) { attrs.set(k, String(v)); },
      getAttribute(k) { return attrs.has(k) ? attrs.get(k) : null; },
      addEventListener() {},
      remove() {
        if (el._parent) {
          const idx = el._parent.children.indexOf(el);
          if (idx >= 0) el._parent.children.splice(idx, 1);
        }
      },
      appendChild(child) {
        child._parent = el;
        children.push(child);
        return child;
      },
      querySelector(sel) {
        const cls = sel.startsWith(".") ? sel.slice(1) : null;
        for (const c of children) {
          if (cls && (c.getAttribute("class") || "").split(/\s+/).includes(cls)) return c;
          const found = c.querySelector(sel);
          if (found) return found;
        }
        return null;
      },
      collectText() {
        const out = [];
        if (el.textContent) out.push(el.textContent);
        for (const c of children) out.push(...c.collectText());
        return out;
      },
    };
    return el;
  };

  const fakeDoc = {
    ...makeFakeDocument(),
    createElementNS(_ns, tag) {
      return makeFakeEl(tag);
    },
  };
  const fakeSvg = makeFakeEl("svg");
  fakeSvg.ownerDocument = fakeDoc;
  fakeSvg.viewBox = { baseVal: { width: 1400, height: 900 } };

  withGlobals({
    document: fakeDoc,
    getComputedStyle: () => ({ getPropertyValue: () => "" }),
  }, () => {
    const vm = createComponentInstance(AppOptions);
    vm.graphData = SAMPLE_GRAPH;
    vm.lastData = SAMPLE_GRAPH;
    vm.graphGroup = makeFakeEl("g");
    vm.metadataFields = ["region"];
    vm.colorBy = "region";
    vm.legendItems = [
      { value: "North", color: "#1b9e77", count: "1/1" },
      { value: "South", color: "#d95f02", count: "1/1" },
    ];
    vm.shapeBy = "region";
    vm.showSvgLegend = true;

    // 1) Renders <g class="svg-legend"> with color + shape metadata into <svg>
    vm._drawSvgLegend(fakeSvg);
    const legendG = fakeSvg.querySelector(".svg-legend");
    assert.ok(legendG, "expected .svg-legend inside <svg>");
    const texts = legendG.collectText();
    assert.ok(texts.includes("region"));
    assert.ok(texts.includes("North"));
    assert.ok(texts.includes("South"));

    // 2) Preserves custom dragged position across redraws & onColorByChange
    vm.svgLegendPos = { x: 40, y: 55 };
    vm._drawSvgLegend(fakeSvg);
    assert.equal(fakeSvg.querySelector(".svg-legend").getAttribute("transform"), "translate(40, 55)");

    // 3) Turning off showSvgLegend removes it from <svg>
    vm.showSvgLegend = false;
    vm._drawSvgLegend(fakeSvg);
    assert.equal(fakeSvg.querySelector(".svg-legend"), null);

    // 4) _resetViewState resets dragged svgLegendPos
    vm._resetViewState({ metadata_fields: [], table_rows: [] }, "graph");
    assert.equal(vm.svgLegendPos, null);
  });
});

test("SampleProfileDrawer paginates large cgMLST profiles and App.vue keeps table columns compact and toggleable", async () => {
  const DrawerOptions = await loadSfcOptions(path.join(COMPONENTS_DIR, "SampleProfileDrawer.vue"));
  const cgAlleles = Array.from({ length: 1500 }, (_, i) => (i % 100 === 0 ? "" : String(i + 1)));
  const cgRow = {
    id: 0,
    sample_id: "SAL_001",
    cluster_id: 2,
    member_count: 1,
    members: ["SAL_001"],
    profile_key: cgAlleles.join("|"),
    meta: { ST: "11", Country: "CN" },
  };
  const locusNames = Array.from({ length: 1500 }, (_, i) => `CG_${String(i + 1).padStart(4, "0")}`);

  const drawer = createComponentInstance(DrawerOptions, {
    open: true,
    row: cgRow,
    locusNames,
    metadataFields: ["ST", "Country"],
    locale: "zh",
  });
  assert.equal(drawer.profileSummary.total, 1500);
  assert.equal(drawer.profileSummary.missing, 15);
  assert.equal(drawer.profileSummary.isCompact, false);
  // Initially paginates to 120 rows instead of rendering all 1,500 loci at once
  assert.equal(drawer.visibleEntries.length, 120);
  assert.equal(drawer.visibleEntries[0].locus, "CG_0001");
  assert.equal(drawer.remainingCount, 1380);

  drawer.statusFilter = "missing";
  assert.equal(drawer.filteredEntries.length, 15);
  drawer.statusFilter = "all";
  drawer.alleleQuery = "CG_1499";
  assert.equal(drawer.filteredEntries.length, 1);
  assert.equal(drawer.filteredEntries[0].allele, "1499");

  // App.vue table column ordering, column toggling, drawer open/close & reset
  const vm = createComponentInstance(AppOptions);
  vm.metadataFields = ["ST", "Country"];
  vm.tableRows = [cgRow];
  vm.tsvText = `FILE\tST\tCountry\t${locusNames.join("\t")}\nSAL_001\t11\tCN\t${cgAlleles.join("\t")}\n`;

  assert.equal(vm.profileLocusNames.length, 1500);
  assert.equal(vm.displayTableColumns[vm.displayTableColumns.length - 1].key, "profile_key");
  assert.equal(vm.profileSummaryFor(cgRow).compactLabel, "1485/1500 (99%)");

  vm.toggleTableColumn("member_count");
  assert.equal(vm.hiddenTableColumnCount, 1);
  assert.equal(vm.displayTableColumns.some((c) => c.key === "member_count"), false);
  vm.toggleTableColumn("sample_id");
  assert.equal(vm.displayTableColumns[0].key, "sample_id");

  vm.openSampleProfile(cgRow);
  assert.equal(vm.profileDrawerRow.sample_id, "SAL_001");
  vm.closeSampleProfile();
  assert.equal(vm.profileDrawerRow, null);

  vm.openSampleProfile(cgRow);
  vm.tableExpandedModalOpen = true;
  vm._resetViewState({ metadata_fields: [], table_rows: [] }, "graph");
  assert.equal(vm.profileDrawerRow, null);
  assert.equal(vm.tableExpandedModalOpen, false);
});
