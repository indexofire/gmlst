/**
 * Pure workspace, URL query sync, view subtitle/metrics, and control
 * state helpers extracted from App.vue.
 */

const VALID_LAYOUTS = new Set(["tree", "radial", "grapetree"]);
const VALID_THEMES = new Set(["light", "dark"]);
const VALID_MST_METHODS = new Set(["grapetree_classic", "grapetree_v2", "edmonds"]);
const VALID_LABEL_MODES = new Set(["auto", "all", "off"]);
const VALID_LOCALES = new Set(["zh", "en"]);

/**
 * Serialize shareable view options into a URL query string (without leading '?').
 */
export function serializeViewStateParams(state) {
  const params = new URLSearchParams();
  if (state.colorBy) params.set("color", state.colorBy);
  if (state.shapeBy) params.set("shape", state.shapeBy);
  if (state.nodeScale !== 1) params.set("node_scale", String(state.nodeScale));
  if (state.edgeLengthScale !== 50) {
    params.set("branch_scale", String(state.edgeLengthScale));
  }
  if (state.layoutMode && state.layoutMode !== "grapetree") {
    params.set("layout", state.layoutMode);
  }
  if (state.theme && state.theme !== "auto") params.set("theme", state.theme);
  if (state.aggregateProfiles === false) params.set("agg", "0");
  if (state.mstMethod && state.mstMethod !== "grapetree_classic" && VALID_MST_METHODS.has(state.mstMethod)) {
    params.set("method", state.mstMethod);
  }
  if (state.labelMode && state.labelMode !== "auto" && VALID_LABEL_MODES.has(state.labelMode)) {
    params.set("label_mode", state.labelMode);
  }
  if (state.locale && VALID_LOCALES.has(state.locale)) {
    params.set("lang", state.locale);
  }
  return params.toString();
}

/**
 * Parse shareable URL query parameters into a partial state patch.
 */
export function parseViewStateParams(search) {
  const params = new URLSearchParams(search || "");
  const patch = {};
  const color = params.get("color");
  const shape = params.get("shape");
  const layout = params.get("layout");
  const theme = params.get("theme");
  const agg = params.get("agg");
  const method = params.get("method");
  const labelMode = params.get("label_mode");
  const lang = params.get("lang");

  if (color) patch.colorBy = color;
  if (shape) patch.shapeBy = shape;
  if (layout && VALID_LAYOUTS.has(layout)) patch.layoutMode = layout;
  if (theme && VALID_THEMES.has(theme)) patch.theme = theme;
  if (agg === "0") patch.aggregateProfiles = false;
  if (method && VALID_MST_METHODS.has(method)) patch.mstMethod = method;
  if (labelMode && VALID_LABEL_MODES.has(labelMode)) {
    patch.labelMode = labelMode;
    patch.showNodeLabels = labelMode !== "off";
  }
  if (lang && VALID_LOCALES.has(lang)) patch.locale = lang;

  const nodeScale = Number(params.get("node_scale"));
  if (Number.isFinite(nodeScale) && nodeScale >= 0.5 && nodeScale <= 2) {
    patch.nodeScale = nodeScale;
  }
  const branchScale = Number(params.get("branch_scale"));
  if (Number.isFinite(branchScale) && branchScale >= 10 && branchScale <= 100) {
    patch.edgeLengthScale = branchScale;
  }
  return patch;
}

/**
 * Resolve a safe active tab when restoring a saved session so the user
 * never lands on a disabled or unpopulated tab.
 */
export function resolveRestoredView(requestedView, state) {
  const hasGraph = Boolean(state?.graphData?.nodes?.length);
  const hasMatrix = Boolean(state?.distanceMatrix?.length);
  const hasHeatmap = Boolean(state?.heatmapLoci?.length);
  const view = requestedView || "graph";

  if ((view === "stats" || view === "summary") && !hasGraph) {
    return "graph";
  }
  if (view === "matrix" && !hasMatrix && hasGraph) {
    return "graph";
  }
  if (view === "heatmap" && !hasHeatmap && hasGraph) {
    return "graph";
  }
  return view;
}

/**
 * Compute an active threshold when enabling shorten/hide long-branch mode.
 */
export function resolveLongBranchThreshold(mode, currentThreshold, edgeWeightMax) {
  if (mode === "normal") {
    return currentThreshold;
  }
  const existing = Number(currentThreshold) || 0;
  if (existing > 0) {
    return existing;
  }
  const maxWeight = Number(edgeWeightMax) || 0;
  return Math.max(1, Math.round((maxWeight || 10) * 0.5));
}

/**
 * Build the view-contextual subtitle string for the Result Overview panel.
 */
export function buildViewSubtitle({
  buildJob,
  analysisView,
  hasGraphData,
  hasMatrixData,
  hasHeatmapData,
  hasCompareData,
  matrixLabels,
  heatmapLabels,
  heatmapLoci,
  compareResultRows,
  summaryData,
  statsData,
  statsLine,
  locale = "en",
}) {
  const isZh = locale === "zh";
  if (buildJob?.status === "error" && buildJob.error) {
    return isZh ? `错误：${buildJob.error}` : `Error: ${buildJob.error}`;
  }
  switch (analysisView) {
    case "matrix":
      return hasMatrixData
        ? isZh
          ? `已渲染 ${matrixLabels.length} × ${matrixLabels.length} 距离矩阵。`
          : `Rendered ${matrixLabels.length} × ${matrixLabels.length} distance matrix.`
        : isZh
          ? "尚未构建距离矩阵 — 请从左侧分型表构建。"
          : "No distance matrix yet — build one from your profile table.";
    case "heatmap":
      return hasHeatmapData
        ? isZh
          ? `已渲染 ${heatmapLabels.length} × ${heatmapLoci.length} 等位基因热图。`
          : `Rendered ${heatmapLabels.length} × ${heatmapLoci.length} allele heatmap.`
        : isZh
          ? "尚未构建等位基因热图 — 请从左侧分型表构建。"
          : "No allele heatmap yet — build one from your profile table.";
    case "compare":
      return hasCompareData
        ? isZh
          ? `已完成 ${compareResultRows.length} 株样本的两组结果比对。`
          : `Compared ${compareResultRows.length} samples across two result sets.`
        : isZh
          ? "尚未运行比对 — 请粘贴两组结果 TSV 进行差异分析。"
          : "No comparison yet — compare two result TSVs to see differences.";
    case "summary":
      return summaryData
        ? isZh
          ? `${summaryData.sample_count} 样本 · ${summaryData.mst_summary.edges} 条边 · ${summaryData.cluster_count} 个分簇`
          : `${summaryData.sample_count} samples · ${summaryData.mst_summary.edges} edges · ${summaryData.cluster_count} clusters`
        : isZh
          ? "请先构建 MST 以查看分析摘要。"
          : "Build an MST first to see the analysis summary.";
    case "stats":
      return statsData
        ? isZh
          ? `${statsData.nodeCount} 样本 · ${statsData.edgeCount} 条边 · 中位边权 ${statsData.weightMedian}`
          : `${statsData.nodeCount} samples · ${statsData.edgeCount} edges · median weight ${statsData.weightMedian}`
        : isZh
          ? "请先构建 MST 以查看统计分布。"
          : "Build an MST first to see statistics.";
    default:
      return hasGraphData
        ? statsLine
        : isZh
          ? "尚未渲染拓扑图 — 构建 MST 即可查看样本间进化关系。"
          : "No graph rendered yet — build an MST to see sample relationships.";
  }
}

/**
 * Build the 3 summary metric tiles for the active view.
 */
export function buildOverviewMetrics({
  analysisView,
  metadataFields,
  matrixLabels,
  hasMatrixData,
  heatmapLabels,
  heatmapLoci,
  compareResultsSummary,
  statsData,
  summary,
  locale = "en",
}) {
  const isZh = locale === "zh";
  const metaFields = metadataFields.length;
  switch (analysisView) {
    case "matrix":
      return [
        { label: isZh ? "样本" : "Samples", value: matrixLabels.length || "-" },
        { label: isZh ? "单元格" : "Cells", value: hasMatrixData ? matrixLabels.length ** 2 : "-" },
        { label: isZh ? "元数据" : "Meta", value: metaFields },
      ];
    case "heatmap":
      return [
        { label: isZh ? "样本" : "Samples", value: heatmapLabels.length || "-" },
        { label: isZh ? "位点" : "Loci", value: heatmapLoci.length || "-" },
        { label: isZh ? "元数据" : "Meta", value: metaFields },
      ];
    case "compare":
      return [
        { label: isZh ? "匹配" : "Matched", value: compareResultsSummary?.matched_samples ?? "-" },
        { label: isZh ? "ST 差异" : "Different ST", value: compareResultsSummary?.different_st ?? "-" },
        {
          label: isZh ? "位点差异" : "Locus diff",
          value: compareResultsSummary?.samples_with_locus_differences ?? "-",
        },
      ];
    case "summary":
    case "stats":
      return [
        { label: isZh ? "样本" : "Samples", value: statsData?.nodeCount ?? "-" },
        { label: isZh ? "边数" : "Edges", value: statsData?.edgeCount ?? "-" },
        { label: isZh ? "元数据" : "Meta", value: metaFields },
      ];
    default:
      return [
        { label: isZh ? "节点" : "Nodes", value: summary.nodes },
        { label: isZh ? "边数" : "Edges", value: summary.edges },
        { label: isZh ? "元数据" : "Meta", value: summary.metaFields },
      ];
  }
}
