/**
 * Session persistence helpers for the VisualApp.
 *
 * parseSessionState extracts a plain state object from a session payload
 * (the reverse of buildSessionJsonPayload in tableExport.js).
 * applySessionState then writes that object onto a Vue instance.
 */

/**
 * Parse a session restore payload into a plain state object.
 *
 * @param {object} payload - the session JSON object
 * @returns {object} a partial state object ready to apply
 */
export function parseSessionState(payload) {
  const options = payload.options || {};
  const inputs = payload.inputs || {};
  const response = payload.response || null;

  return {
    tsvText: inputs.tsv || "",
    metadataText: inputs.metadata_tsv || "",
    includeMissing: Boolean(options.include_missing),
    aggregateProfiles: options.aggregate_profiles !== false,
    mstMethod: options.mst_method || "grapetree_classic",
    clusterThreshold: Number.isFinite(Number(options.cluster_threshold))
      ? Math.max(0, Math.floor(Number(options.cluster_threshold)))
      : 1,
    layoutMode: options.layout_mode || "grapetree",
    edgeLengthMode: options.edge_length_mode || "linear",
    edgeLengthScale: Number(options.edge_length_scale ?? 50) || 50,
    longBranchMode: options.long_branch_mode || "normal",
    longBranchThreshold: Number(options.long_branch_threshold ?? 0) || 0,
    colorBy: options.color_by || "",
    colorScheme: options.color_scheme || "default",
    theme: options.theme || "auto",
    ...(options.locale === "zh" || options.locale === "en" ? { locale: options.locale } : {}),
    tableQuery: options.table_query || "",
    tableSortKey: options.table_sort_key || "sample_id",
    tableSortDirection: options.table_sort_direction || "asc",
    tableSelectionOnly: Boolean(options.table_selection_only),
    nodeScale: Number(options.node_scale ?? 1) || 1,
    showNodeLabels: options.show_node_labels !== false,
    labelMode: options.label_mode || (options.show_node_labels === false ? "off" : "auto"),
    showNodeCounts: options.show_node_counts !== false,
    showDirectedArrows: Boolean(options.show_directed_arrows),
    nodeLabelField: options.node_label_field || "",
    shapeBy: options.shape_by || "",
    edgeLengthModeAuto: options.edge_length_mode_auto !== false,
    timelineField: options.timeline_field || "",
    timelineValue: Number(options.timeline_value ?? 0) || 0,
    maxWeight: options.max_weight ?? "",
    showEdgeLabels: options.show_edge_labels !== false,
    scaleNodeSize: options.scale_node_size !== false,
    aggregateNodes: Boolean(options.aggregate_nodes),
    correctnessOverlay: options.correctness_overlay !== false,
    viewFilterMode: options.view_filter_mode || "all",
    manualRootId: options.manual_root_id ?? null,
    overlapRelief: Boolean(options.overlap_relief),
    nodePositionOverrides: options.node_position_overrides || {},
    nodeSearchQuery: options.node_search_query || "",
    collapsedNodes: options.collapsed_nodes || {},
    collapseThreshold: options.collapse_threshold || 0,
    hiddenLegendValues: options.hidden_legend_values || {},
    hiddenNodeIds: options.hidden_node_ids || {},
    customNodeColors: options.custom_node_colors || {},
    lastData: response,
    graphData: Array.isArray(response?.nodes) ? response : null,
    currentLayout: null,
    currentRenderedGraph: null,
    currentEdgeWeightGraph: null,
    currentCollapseSourceGraph: null,
    metadataFields: response?.metadata_fields || [],
    tableRows: response?.table_rows || [],
    clusterSummary: response?.cluster_summary || [],
    clusterFilter: options.cluster_filter ?? "",
    analysisView: options.analysis_view || "graph",
    distanceMatrix: response?.matrix || [],
    matrixLabels: response?.matrix ? response?.labels || [] : [],
    matrixTableRows: response?.matrix ? response?.table_rows || [] : [],
    heatmapLabels: response?.loci ? response?.labels || [] : [],
    heatmapTableRows: response?.loci ? response?.table_rows || [] : [],
    heatmapLoci: response?.loci || [],
    heatmapCells: response?.cells || [],
    compareLeftLabel: options.compare_left_label || "",
    compareRightLabel: options.compare_right_label || "",
    locusDiff: response?.locus_diff || null,
    suggestedColorFields: response?.suggested_color_fields || [],
    edgeWeightThreshold: options.max_weight ? Number(options.max_weight) : 0,
  };
}
