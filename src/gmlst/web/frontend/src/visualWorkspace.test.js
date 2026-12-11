import test from "node:test";
import assert from "node:assert/strict";

import {
  serializeViewStateParams,
  parseViewStateParams,
  resolveRestoredView,
  resolveLongBranchThreshold,
  buildViewSubtitle,
  buildOverviewMetrics,
} from "./visualWorkspace.js";

test("URL view state round-trips shareable options and rejects invalid values", () => {
  const query = serializeViewStateParams({
    colorBy: "country",
    shapeBy: "serovar",
    nodeScale: 1.5,
    edgeLengthScale: 80,
    layoutMode: "radial",
    theme: "dark",
    aggregateProfiles: false,
  });
  const parsed = parseViewStateParams(`?${query}`);
  assert.deepEqual(parsed, {
    colorBy: "country",
    shapeBy: "serovar",
    nodeScale: 1.5,
    edgeLengthScale: 80,
    layoutMode: "radial",
    theme: "dark",
    aggregateProfiles: false,
  });

  const invalid = parseViewStateParams("?layout=bogus&theme=neon&node_scale=99&method=bogus&label_mode=bogus");
  assert.deepEqual(invalid, {});

  const extraQuery = serializeViewStateParams({
    nodeScale: 1,
    edgeLengthScale: 50,
    mstMethod: "grapetree_v2",
    labelMode: "all",
  });
  assert.deepEqual(parseViewStateParams(`?${extraQuery}`), {
    mstMethod: "grapetree_v2",
    labelMode: "all",
    showNodeLabels: true,
  });
});

test("resolveRestoredView falls back to graph when restored tab has no artifact", () => {
  assert.equal(resolveRestoredView("stats", { graphData: null }), "graph");
  assert.equal(resolveRestoredView("summary", { graphData: null }), "graph");
  assert.equal(
    resolveRestoredView("matrix", {
      graphData: { nodes: [{ id: 1 }] },
      distanceMatrix: [],
    }),
    "graph",
  );
  assert.equal(
    resolveRestoredView("matrix", {
      graphData: { nodes: [{ id: 1 }] },
      distanceMatrix: [[0]],
    }),
    "matrix",
  );
});

test("resolveLongBranchThreshold activates a non-zero default when switching from normal", () => {
  assert.equal(resolveLongBranchThreshold("normal", 0, 20), 0);
  assert.equal(resolveLongBranchThreshold("shorten", 0, 20), 10);
  assert.equal(resolveLongBranchThreshold("hide", 7, 20), 7);
  assert.equal(resolveLongBranchThreshold("hide", 0, 0), 5);
});

test("buildViewSubtitle and buildOverviewMetrics surface errors and view-specific metrics", () => {
  const errSub = buildViewSubtitle({
    buildJob: { status: "error", error: "bad input" },
    analysisView: "graph",
    hasGraphData: false,
    statsLine: "No graph",
  });
  assert.equal(errSub, "Error: bad input");

  const metrics = buildOverviewMetrics({
    analysisView: "heatmap",
    metadataFields: ["country"],
    matrixLabels: ["a", "b", "c"],
    hasMatrixData: true,
    heatmapLabels: ["a", "b"],
    heatmapLoci: ["L1", "L2", "L3"],
    compareResultsSummary: null,
    statsData: null,
    summary: { nodes: "-", edges: "-", metaFields: "-" },
  });
  assert.deepEqual(metrics, [
    { label: "Samples", value: 2 },
    { label: "Loci", value: 3 },
    { label: "Meta", value: 1 },
  ]);

  const langQuery = serializeViewStateParams({
    nodeScale: 1,
    edgeLengthScale: 50,
    locale: "zh",
  });
  assert.deepEqual(parseViewStateParams(`?${langQuery}`), { locale: "zh" });
  assert.deepEqual(parseViewStateParams("?lang=mars"), {});

  const zhSub = buildViewSubtitle({
    buildJob: { status: "idle", error: "" },
    analysisView: "matrix",
    hasMatrixData: true,
    matrixLabels: ["a", "b"],
    locale: "zh",
  });
  assert.equal(zhSub, "已渲染 2 × 2 距离矩阵。");
  const zhMetrics = buildOverviewMetrics({
    analysisView: "graph",
    metadataFields: ["Region"],
    matrixLabels: [],
    hasMatrixData: false,
    heatmapLabels: [],
    heatmapLoci: [],
    compareResultsSummary: null,
    statsData: null,
    summary: { nodes: 10, edges: 9, metaFields: 1 },
    locale: "zh",
  });
  assert.deepEqual(zhMetrics, [
    { label: "节点", value: 10 },
    { label: "边数", value: 9 },
    { label: "元数据", value: 1 },
  ]);
});
