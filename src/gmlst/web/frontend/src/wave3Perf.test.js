import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";

import { parse as parseSfc } from "@vue/compiler-sfc";

import { summarizeProfileKey } from "./sampleProfile.js";

const SRC_DIR = path.dirname(fileURLToPath(import.meta.url));
const COMPONENTS_DIR = path.join(SRC_DIR, "components");

async function loadSfcOptions(sfcPath) {
  const source = fs.readFileSync(sfcPath, "utf8");
  const { descriptor } = parseSfc(source, { filename: sfcPath });
  const baseDir = path.dirname(sfcPath);
  let code = descriptor.script?.content || "";

  code = code.replace(
    /^import\s+(\w+)\s+from\s+["']([^"']+\.vue)["'];?\s*$/gm,
    "const $1 = {};",
  );
  code = code.replace(
    /(from\s+["'])(\.\.?\/[^"']+)(["'])/g,
    (_, prefix, relPath, suffix) => {
      const absUrl = pathToFileURL(path.resolve(baseDir, relPath)).href;
      return `${prefix}${absUrl}${suffix}`;
    },
  );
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

function createComponentInstance(options, extra = {}) {
  const prevDoc = globalThis.document;
  if (!globalThis.document) {
    globalThis.document = {
      querySelector: () => null,
      documentElement: {
        lang: "en",
        attributes: {},
        setAttribute() {},
        removeAttribute() {},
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

test("App.vue showTooltip and showEdgeTooltip decouple 60Hz hover from inspectedItem", async () => {
  const appOptions = await loadSfcOptions(path.join(SRC_DIR, "App.vue"));
  let focusCalls = 0;
  const vm = createComponentInstance(appOptions, {
    $refs: {
      canvas: {
        getBoundingClientRect: () => ({ left: 0, top: 0, width: 1000, height: 800 }),
      },
    },
  });
  vm.focusSelectedTableRow = () => {
    focusCalls += 1;
  };
  vm.inspectedItem = { kind: "node", nodeId: 99, title: "Pinned", lines: [] };
  vm.pinnedInspection = false;

  const node = { id: 1, label: "S1", member_count: 1, cluster_id: 0, meta: { Country: "CN" } };
  vm.showTooltip(node, { clientX: 120, clientY: 140 });
  assert.equal(vm.tooltip.visible, true);
  assert.equal(vm.tooltip.title, "S1");
  // Hover must NOT overwrite inspectedItem or scroll the table
  assert.equal(vm.inspectedItem.nodeId, 99);
  assert.equal(focusCalls, 0);

  // Moving on same node reuses cached title/lines object
  const prevLines = vm.tooltip.lines;
  vm.showTooltip(node, { clientX: 150, clientY: 160 });
  assert.equal(vm.tooltip.lines, prevLines);

  // Edge hover also updates tooltip without mutating inspectedItem
  vm.showEdgeTooltip(
    { source: 1, target: 2, source_label: "S1", target_label: "S2", weight: 3, mismatch_loci: ["L1"] },
    { clientX: 200, clientY: 220 },
  );
  assert.equal(vm.tooltip.visible, true);
  assert.match(vm.tooltip.title, /S1.*S2/);
  assert.equal(vm.inspectedItem.nodeId, 99);
});

test("App.vue computePositions caches base layout across style, click, and drag updates", async () => {
  const appOptions = await loadSfcOptions(path.join(SRC_DIR, "App.vue"));
  const vm = createComponentInstance(appOptions);
  const origBase = vm._computeBasePositions;
  let baseCalls = 0;
  vm._computeBasePositions = (...args) => {
    baseCalls += 1;
    return origBase(...args);
  };

  const nodes = [
    { id: 0, label: "S0", member_count: 2, cluster_id: 0, meta: { Country: "CN" } },
    { id: 1, label: "S1", member_count: 1, cluster_id: 0, meta: { Country: "JP" } },
    { id: 2, label: "S2", member_count: 1, cluster_id: 1, meta: { Country: "US" } },
  ];
  const edges = [
    { source: 0, target: 1, weight: 1 },
    { source: 0, target: 2, weight: 5 },
  ];
  vm.graphData = { nodes, edges, layout: { root_id: 0 } };

  // Initial prepare computes base layout once
  vm._prepareGraphData(nodes, edges);
  assert.equal(baseCalls, 1);

  // Changing colorBy, maxWeight, search, or nodePositionOverrides (drag) reuses base layout!
  vm.colorBy = "Country";
  vm.maxWeight = "2";
  vm.nodeSearchQuery = "S1";
  vm.nodeSearchActive = true;
  vm._prepareGraphData(nodes, edges);
  assert.equal(baseCalls, 1);

  vm.nodePositionOverrides = { 1: [333, 444] };
  const dragged = vm._prepareGraphData(nodes, edges);
  assert.equal(baseCalls, 1);
  assert.deepEqual(dragged.layoutData.positions.get(1), [333, 444]);

  // Changing layoutMode or edgeLengthScale invalidates base layout cache
  vm.layoutMode = "tree";
  vm._prepareGraphData(nodes, edges);
  assert.equal(baseCalls, 2);

  vm.edgeLengthScale = 80;
  vm._prepareGraphData(nodes, edges);
  assert.equal(baseCalls, 3);
});

test("PairDetailDrawer effectLabel handles in-frame indel effects", async () => {
  const drawerOptions = await loadSfcOptions(path.join(COMPONENTS_DIR, "PairDetailDrawer.vue"));
  const vm = createComponentInstance(drawerOptions, { locale: "en" });
  const inFrameLabel = vm.t("pair.indelInFrame");
  assert.ok(inFrameLabel.length > 0);
  assert.equal(vm.effectLabel("inframe_deletion"), inFrameLabel);
  assert.equal(vm.effectLabel("inframe_insertion"), inFrameLabel);
});

test("DistanceMatrix canvas defaults to renderLimit 500 and maps coordinates cleanly", async () => {
  const dmOptions = await loadSfcOptions(path.join(COMPONENTS_DIR, "DistanceMatrix.vue"));
  assert.equal(dmOptions.props.renderLimit.default, 500);

  const emitted = [];
  const vm = createComponentInstance(dmOptions, {
    labels: ["S1", "S2", "S3"],
    matrix: [
      [0, 2, 5],
      [2, 0, 4],
      [5, 4, 0],
    ],
    tableRows: [],
    renderLimit: 500,
    locale: "en",
    $emit: (name, ...args) => emitted.push([name, ...args]),
  });
  vm.orderMode = "original";
  vm.density = "standard"; // 36px cells

  assert.deepEqual(vm.canvasCoordsToCell(40, 10), { row: 0, col: 1 });
  assert.equal(vm.canvasCoordsToCell(-1, 10), null);
  assert.equal(vm.canvasCoordsToCell(500, 10), null);

  // Lower triangle mode hides upper cells
  vm.triangleMode = "lower";
  assert.equal(vm.canvasCoordsToCell(40, 10), null);
  assert.deepEqual(vm.canvasCoordsToCell(10, 40), { row: 1, col: 0 });

  vm.onCellClick(1, 0);
  assert.deepEqual(emitted, [["select-pair", "S2", "S1"]]);
});

test("summarizeProfileKey allocation-free scan matches split parity across large keys", () => {
  const tokens = Array.from({ length: 3002 }, (_, i) => (i % 17 === 0 ? "" : String((i * 13) % 999 + 1)));
  const key = tokens.join("|");
  const s = summarizeProfileKey(key);
  assert.equal(s.total, 3002);
  assert.equal(s.called, tokens.filter((t) => t !== "").length);
  assert.equal(summarizeProfileKey(key), s);
});
