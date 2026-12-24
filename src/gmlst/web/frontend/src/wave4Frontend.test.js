import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";

import { parse as parseSfc } from "@vue/compiler-sfc";

const SRC_DIR = path.dirname(fileURLToPath(import.meta.url));
const APP_VUE_PATH = path.join(SRC_DIR, "App.vue");

async function loadAppOptions() {
  const source = fs.readFileSync(APP_VUE_PATH, "utf8");
  const { descriptor } = parseSfc(source, { filename: APP_VUE_PATH });
  const baseDir = path.dirname(APP_VUE_PATH);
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

function createInstance(options, extra = {}) {
  const prevDoc = globalThis.document;
  if (!globalThis.document) {
    globalThis.document = {
      querySelector: () => null,
      documentElement: { lang: "en" },
    };
  }
  let state;
  try {
    state = options.data.call(extra);
  } finally {
    if (!prevDoc) {
      delete globalThis.document;
    }
  }
  const instance = Object.assign(state, {
    $refs: {},
    $nextTick: (fn) => Promise.resolve().then(() => fn?.()),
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

test("Wave 4 App.vue modularization trims >1,400 lines while keeping all spread methods", async () => {
  const source = fs.readFileSync(APP_VUE_PATH, "utf8");
  const lineCount = source.split("\n").length;
  assert.ok(lineCount < 6600, `Expected App.vue < 6600 lines, got ${lineCount}`);

  const options = await loadAppOptions();
  for (const name of [
    "fitView",
    "panToGraphNode",
    "handleWheel",
    "exportSvg",
    "exportNewick",
    "inspectPairDetail",
    "_drawScaleBar",
    "_drawSvgLegend",
    "_computeBasePositions",
    "filterRenderedGraph",
    "focusNextSearchMatch",
    "onNodeSearchEnter",
  ]) {
    assert.equal(
      typeof options.methods[name],
      "function",
      `Missing expected method ${name} on VisualApp`,
    );
  }
});

test("Wave 4 Enter / Shift+Enter cycles search matches and pans viewport to matched node", async () => {
  const options = await loadAppOptions();
  let transformCalls = 0;
  let redrawCalls = 0;
  const nodes = [
    { id: 1, label: "outbreak_A", x: 100, y: 200, member_count: 2, members: ["outbreak_A", "outbreak_A2"], cluster_id: 1, meta: {} },
    { id: 2, label: "control_B", x: 300, y: 400, member_count: 1, members: ["control_B"], cluster_id: 2, meta: {} },
    { id: 3, label: "outbreak_C", x: 500, y: 250, member_count: 1, members: ["outbreak_C"], cluster_id: 1, meta: {} },
  ];
  const vm = createInstance(options, {
    $refs: { svg: { viewBox: { baseVal: { width: 1400, height: 900 } } } },
  });
  vm.currentRenderedGraph = { nodes, edges: [] };
  vm.view = { scale: 1.5, tx: 0, ty: 0 };
  vm.applyViewTransform = () => {
    transformCalls += 1;
  };
  vm.redrawFromLastData = () => {
    redrawCalls += 1;
  };

  vm.nodeSearchQuery = "outbreak";
  vm.onNodeSearch();
  assert.equal(vm.nodeSearchMatchCount, 2);
  assert.equal(vm.nodeSearchFocusIndex, -1);

  const first = vm.onNodeSearchEnter({ shiftKey: false });
  assert.equal(first.id, 1);
  assert.equal(vm.nodeSearchFocusIndex, 0);
  assert.equal(vm.view.tx, 700 - 100 * 1.5);
  assert.equal(vm.view.ty, 450 - 200 * 1.5);
  assert.equal(vm.inspectedItem.nodeId, 1);

  const second = vm.onNodeSearchEnter({ shiftKey: false });
  assert.equal(second.id, 3);
  assert.equal(vm.nodeSearchFocusIndex, 1);
  assert.equal(vm.view.tx, 700 - 500 * 1.5);
  assert.equal(vm.view.ty, 450 - 250 * 1.5);
  assert.equal(vm.inspectedItem.nodeId, 3);

  // Shift+Enter steps backward to the first match
  const back = vm.onNodeSearchEnter({ shiftKey: true });
  assert.equal(back.id, 1);
  assert.equal(vm.nodeSearchFocusIndex, 0);
  assert.equal(transformCalls, 3);
  assert.ok(redrawCalls >= 4);

  vm.clearNodeSearch();
  assert.equal(vm.nodeSearchFocusIndex, -1);
  assert.equal(vm.nodeSearchActive, false);
});
