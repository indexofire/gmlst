import test from "node:test";
import assert from "node:assert/strict";

import { parseSessionState } from "./sessionPersistence.js";

test("parseSessionState returns defaults for empty payload", () => {
  const state = parseSessionState({});
  assert.equal(state.tsvText, "");
  assert.equal(state.metadataText, "");
  assert.equal(state.layoutMode, "grapetree");
  assert.equal(state.edgeLengthMode, "linear");
  assert.equal(state.edgeLengthScale, 50);
  assert.equal(state.showEdgeLabels, true);
  assert.equal(state.lastData, null);
});

test("parseSessionState extracts inputs from payload", () => {
  const state = parseSessionState({
    inputs: { tsv: "data", metadata_tsv: "meta" },
  });
  assert.equal(state.tsvText, "data");
  assert.equal(state.metadataText, "meta");
});

test("parseSessionState maps snake_case options to camelCase state", () => {
  const state = parseSessionState({
    options: {
      include_missing: true,
      aggregate_profiles: false,
      layout_mode: "radial",
      edge_length_scale: 75,
      color_by: "species",
      max_weight: "100",
    },
  });
  assert.equal(state.includeMissing, true);
  assert.equal(state.aggregateProfiles, false);
  assert.equal(state.layoutMode, "radial");
  assert.equal(state.edgeLengthScale, 75);
  assert.equal(state.colorBy, "species");
  assert.equal(state.edgeWeightThreshold, 100);
});

test("parseSessionState extracts response data", () => {
  const state = parseSessionState({
    response: {
      metadata_fields: ["country"],
      matrix: [[0, 5], [5, 0]],
      labels: ["s1", "s2"],
      loci: ["abc", "def"],
      cells: [[{ value: "1" }, { value: "2" }]],
    },
  });
  assert.deepEqual(state.metadataFields, ["country"]);
  assert.deepEqual(state.matrixLabels, ["s1", "s2"]);
  assert.deepEqual(state.distanceMatrix, [[0, 5], [5, 0]]);
  assert.deepEqual(state.heatmapLoci, ["abc", "def"]);
  assert.equal(state.heatmapCells.length, 1);
});

test("parseSessionState handles null response gracefully", () => {
  const state = parseSessionState({ response: null });
  assert.deepEqual(state.metadataFields, []);
  assert.deepEqual(state.tableRows, []);
  assert.equal(state.lastData, null);
});


test("parseSessionState restores color scheme, theme, table and timeline state", () => {
  const state = parseSessionState({
    options: {
      color_scheme: "vivid",
      theme: "dark",
      table_query: "K12",
      table_sort_key: "ST",
      table_sort_direction: "desc",
      table_selection_only: true,
      timeline_field: "year",
      timeline_value: 2024,
    },
  });
  assert.equal(state.colorScheme, "vivid");
  assert.equal(state.theme, "dark");
  assert.equal(state.tableQuery, "K12");
  assert.equal(state.tableSortKey, "ST");
  assert.equal(state.tableSortDirection, "desc");
  assert.equal(state.tableSelectionOnly, true);
  assert.equal(state.timelineField, "year");
  assert.equal(state.timelineValue, 2024);
});

test("parseSessionState restores view options and the graph payload", () => {
  const response = { nodes: [{ id: 1 }], edges: [] };
  const state = parseSessionState({
    options: {
      node_scale: 1.5,
      show_node_labels: false,
      label_mode: "off",
      show_node_counts: false,
      show_directed_arrows: true,
      mst_method: "grapetree_v2",
      cluster_threshold: 5,
      node_label_field: "country",
      shape_by: "serovar",
      edge_length_mode_auto: false,
    },
    response,
  });
  assert.equal(state.nodeScale, 1.5);
  assert.equal(state.showNodeLabels, false);
  assert.equal(state.labelMode, "off");
  assert.equal(state.showNodeCounts, false);
  assert.equal(state.showDirectedArrows, true);
  assert.equal(state.mstMethod, "grapetree_v2");
  assert.equal(state.clusterThreshold, 5);
  assert.equal(state.nodeLabelField, "country");
  assert.equal(state.shapeBy, "serovar");
  assert.equal(state.edgeLengthModeAuto, false);
  assert.deepEqual(state.graphData, response);
});

test("parseSessionState restores valid locale and omits it when absent", () => {
  const withoutLocale = parseSessionState({ options: {} });
  assert.equal("locale" in withoutLocale, false);

  const withZh = parseSessionState({ options: { locale: "zh" } });
  assert.equal(withZh.locale, "zh");

  const withInvalid = parseSessionState({ options: { locale: "fr" } });
  assert.equal("locale" in withInvalid, false);
});
