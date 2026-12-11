import test from "node:test";
import assert from "node:assert/strict";

import {
  analyzeHeatmapLoci,
  buildHeatmapLegend,
  buildSampleAnnotationMap,
  computeHeatmapCellColor,
  filterMatrixByThreshold,
  formatAlignmentBlocks,
  matrixCellVisual,
  orderMatrixIndices,
  parseThresholdInput,
  prepareHeatmapView,
} from "./matrixHeatmapUtils.js";

test("parseThresholdInput accepts non-negative integers and clears empty/invalid inputs", () => {
  assert.equal(parseThresholdInput(""), null);
  assert.equal(parseThresholdInput(null), null);
  assert.equal(parseThresholdInput("-1"), null);
  assert.equal(parseThresholdInput("0"), 0);
  assert.equal(parseThresholdInput("5"), 5);
  assert.equal(parseThresholdInput(5.9), 5);
});

test("filterMatrixByThreshold retains only samples participating in pairs <= threshold", () => {
  const labels = ["A1", "A2", "B1", "OUT"];
  const matrix = [
    [0, 2, 14, 45],
    [2, 0, 15, 46],
    [14, 15, 0, 42],
    [45, 46, 42, 0],
  ];
  const res = filterMatrixByThreshold(labels, matrix, 5);
  assert.deepEqual(res.labels, ["A1", "A2"]);
  assert.deepEqual(res.matrix, [
    [0, 2],
    [2, 0],
  ]);
  assert.equal(res.pairCount, 1);
  assert.equal(res.matchingPairs[0].distance, 2);
});

test("orderMatrixIndices clusters closely related blocks contiguously via UPGMA", () => {
  const labels = ["A1", "B1", "A2", "B2"];
  const matrix = [
    [0, 20, 1, 21],
    [20, 0, 21, 1],
    [1, 21, 0, 20],
    [21, 1, 20, 0],
  ];
  const order = orderMatrixIndices(labels, matrix, "cluster");
  const orderedLabels = order.map((i) => labels[i]);
  // A1 and A2 must be adjacent; B1 and B2 must be adjacent
  const idxA1 = orderedLabels.indexOf("A1");
  const idxA2 = orderedLabels.indexOf("A2");
  const idxB1 = orderedLabels.indexOf("B1");
  const idxB2 = orderedLabels.indexOf("B2");
  assert.equal(Math.abs(idxA1 - idxA2), 1);
  assert.equal(Math.abs(idxB1 - idxB2), 1);
});

test("matrixCellVisual distinguishes diagonal, within-threshold, dimmed, and masked cells", () => {
  const diag = matrixCellVisual(0, 40, { isDiagonal: true });
  assert.equal(diag.withinThreshold, false);

  const within = matrixCellVisual(3, 40, { threshold: 5, aboveThresholdMode: "dim" });
  assert.equal(within.withinThreshold, true);
  assert.equal(within.dimmed, false);

  const aboveDim = matrixCellVisual(12, 40, { threshold: 5, aboveThresholdMode: "dim" });
  assert.equal(aboveDim.dimmed, true);
  assert.equal(aboveDim.masked, false);

  const aboveMask = matrixCellVisual(12, 40, { threshold: 5, aboveThresholdMode: "mask" });
  assert.equal(aboveMask.masked, true);
});

test("buildSampleAnnotationMap handles pipe-delimited aggregated metadata", () => {
  const rows = [
    { label: "OB_01 (+9)", sample_id: "OB_01", member_count: 10, meta: { Region: "East | North" } },
  ];
  const cmap = new Map([
    ["East", "#ef4444"],
    ["North", "#f59e0b"],
  ]);
  const map = buildSampleAnnotationMap(["OB_01 (+9)"], rows, "Region", cmap);
  const ann = map.get("OB_01 (+9)");
  assert.equal(ann.segments.length, 2);
  assert.equal(ann.segments[0].color, "#ef4444");
  assert.equal(ann.segments[1].color, "#f59e0b");
});

test("prepareHeatmapView filters monomorphic loci before maxLoci truncation", () => {
  const labels = ["S1", "S2", "S3"];
  const loci = ["L_MONO_1", "L_MONO_2", "L_POLY_1", "L_POLY_2"];
  const cells = [
    [
      { value: "1", state: "present_allele" },
      { value: "1", state: "present_allele" },
      { value: "1", state: "present_allele" },
      { value: "1", state: "present_allele" },
    ],
    [
      { value: "1", state: "present_allele" },
      { value: "1", state: "present_allele" },
      { value: "2", state: "present_allele" },
      { value: "1", state: "present_allele" },
    ],
    [
      { value: "1", state: "present_allele" },
      { value: "1", state: "present_allele" },
      { value: "3", state: "present_allele" },
      { value: "2", state: "present_allele" },
    ],
  ];
  const view = prepareHeatmapView({
    labels,
    loci,
    cells,
    hideMonomorphic: true,
    maxLoci: 2,
    rowOrder: "original",
    colOrder: "polymorphism_desc",
  });
  assert.deepEqual(view.loci, ["L_POLY_1", "L_POLY_2"]);
  assert.equal(view.hiddenMonomorphicCount, 2);
  assert.equal(view.lociTruncated, false);
});

test("computeHeatmapCellColor differentiates consensus, variant, and missing cells", () => {
  const stats = analyzeHeatmapLoci(
    ["L1"],
    [
      [{ value: "1", state: "present_allele" }],
      [{ value: "1", state: "present_allele" }],
      [{ value: "2", state: "present_allele" }],
      [{ value: "-", state: "missing_token" }],
    ],
  );
  const cMajor = computeHeatmapCellColor({ value: "1", state: "present_allele" }, stats[0], {
    mode: "consensus",
    palette: "viridis",
  });
  const cVar = computeHeatmapCellColor({ value: "2", state: "present_allele" }, stats[0], {
    mode: "consensus",
    palette: "viridis",
  });
  const cMiss = computeHeatmapCellColor({ value: "-", state: "missing_token" }, stats[0], {
    mode: "consensus",
    palette: "viridis",
  });
  assert.notEqual(cMajor.bg, cVar.bg);
  assert.equal(cMiss.isMissing, true);
});

test("formatAlignmentBlocks wraps full alignments and extracts variant context windows", () => {
  const left = "A".repeat(80) + "C" + "A".repeat(80);
  const right = "A".repeat(80) + "T" + "A".repeat(80);
  const mid = "|".repeat(80) + "." + "|".repeat(80);

  const full = formatAlignmentBlocks(left, mid, right, { lineWidth: 60, windowsOnly: false });
  assert.equal(full.length, 3);

  const win = formatAlignmentBlocks(left, mid, right, {
    lineWidth: 60,
    windowsOnly: true,
    contextBp: 10,
  });
  assert.equal(win.length, 1);
  assert.equal(win[0].alignStart, 71);
  assert.equal(win[0].alignEnd, 91);
  assert.equal(win[0].cols.filter((c) => c.kind === "transition").length, 1);
});

test("buildHeatmapLegend localizes legend labels for zh and en", () => {
  const zhConsensus = buildHeatmapLegend("consensus", "viridis", false, "zh");
  const enConsensus = buildHeatmapLegend("consensus", "viridis", false, "en");
  assert.equal(zhConsensus.items[0].label, "主等位基因");
  assert.equal(enConsensus.items[0].label, "Consensus");
  assert.equal(/[\u4e00-\u9fff]/.test(enConsensus.items.map((i) => i.label).join(" ")), false);

  const enFreq = buildHeatmapLegend("frequency", "viridis", false, "en");
  assert.equal(enFreq.startLabel, "100% (Core)");
  assert.equal(enFreq.endLabel, "Rare variant");
});
