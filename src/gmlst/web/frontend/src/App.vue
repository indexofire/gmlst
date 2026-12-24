<script>
import { markRaw } from "vue";
import * as d3 from "d3";

import {
  availableClusterOptions,
  buildNodeInspection,
  comparePayloadToJson,
  compareStatusOptions,
  compareRequestFromSelection,
  compareSelectionFromPair,
  filterAlleleHeatmap,
  filterAlleleHeatmapLoci,
  filterCompareRows,
  filterDistanceMatrix,
  filterRowsByCluster,
  filterTableRows,
  filterRowsForSelection,
  heatmapPayloadToJson,
  heatmapToTsv,
  heatmapAnnotations,
  heatmapCellClass,
  matrixCellTitle,
  nextCompareSelection,
  selectedNodeId,
  sortTableRows,
  tableRowsToTsv,
  valueForColumn,
  visibleTableColumns,
} from "./visualSelection.js";

import {
  aggregateGraph,
  colorMapFor,
  colorValueForNode,
  computeGrapeTreePositions,
  computeNodeLabelPlacement,
  edgeKey,
  edgeLength,
  effectiveBranchWeight,
  filteredEdges,
  getDescendants,
  graphBounds,
  grapetreeGap,
  LAYOUT_CENTER_X,
  LAYOUT_CENTER_Y,
  LAYOUT_MAX_RADIUS,
  highlightedPathEdges,
  highlightedPathNodes,
  legendItemStyle,
  autoNodeScale,
  nodeCategoryCounts,
  nodeRadius,
  nodeShapePath,
  parseMaxWeight,
  resolveCollapsedNodeSet,
  selectVisibleLabels,
} from "./visualLayout.js";
import { DEMO_ALLELE_FASTA, DEMO_METADATA_TSV, DEMO_PROFILE_TSV } from "./demoDataset.js";

import {
  parseSessionPayload,
  readFileWithSizeCheck,
} from "./fileInput.js";

import {
  buildGraphJsonPayload,
  buildNewickString,
  buildSessionJsonPayload,
  compareJsonBlob,
  downloadBlob,
  downloadJson as downloadJsonBlob,
  heatmapJsonBlob,
  heatmapTsvBlob,
  newickBlob,
  tableTsvBlob,
} from "./tableExport.js";

import EmptyState from "./components/EmptyState.vue";
import BuildPrompt from "./components/BuildPrompt.vue";
import DistanceMatrix from "./components/DistanceMatrix.vue";
import CompareTable from "./components/CompareTable.vue";
import AlleleHeatmap from "./components/AlleleHeatmap.vue";
import LegendBar from "./components/LegendBar.vue";
import SummaryView from "./components/SummaryView.vue";
import StatsView from "./components/StatsView.vue";
import SampleProfileDrawer from "./components/SampleProfileDrawer.vue";
import { formatNumber } from "./format.js";
import { appendSvgLegendElement, computeSvgLegendLayout } from "./svgLegend.js";
import {
  extractLocusNamesFromTsv,
  orderDisplayTableColumns,
  summarizeProfileKey,
} from "./sampleProfile.js";
import {
  fetchMst,
  fetchDistanceMatrix,
  fetchAlleleHeatmap,
  fetchCompareResults,
  fetchCompareLoci,
  fetchAvailableSchemes,
  fetchPairDetail,
  parseClusterThreshold,
} from "./mstApi.js";
import { parseSessionState } from "./sessionPersistence.js";
import { buildGraphStats } from "./mstStats.js";
import {
  beginPanGesture,
  beginPinchGesture,
  createGestureState,
  createJobState,
  dismissJobError,
  endGesture,
  extractTimelineSteps,
  failJob,
  finishJob,
  isAbortError,
  nextTimelineValue,
  resolveNodeHighlight,
  shouldRefreshLayoutInspection,
  startJob,
} from "./visualState.js";

import {
  buildOverviewMetrics,
  buildViewSubtitle,
  parseViewStateParams,
  resolveLongBranchThreshold,
  resolveRestoredView,
  serializeViewStateParams,
} from "./visualWorkspace.js";
import {
  LOCALE_STORAGE_KEY,
  detectInitialLocale,
  translate,
} from "./i18n.js";

const VISUAL_TITLE_FALLBACK = "gmlst visual web";

const VIEW_TITLE_KEYS = {
  graph: "views.graphTitle",
  matrix: "views.matrixTitle",
  heatmap: "views.heatmapTitle",
  stats: "views.statsTitle",
  summary: "views.summaryTitle",
  compare: "views.compareTitle",
};

const TABLE_COL_KEYS = {
  sample_id: "studio.colSample",
  ST: "studio.colSt",
  cluster_id: "studio.colCluster",
  member_count: "studio.colMembers",
  profile_key: "studio.colProfile",
};

export default {
  name: "VisualApp",
  components: {
    EmptyState,
    BuildPrompt,
    DistanceMatrix,
    CompareTable,
    AlleleHeatmap,
    LegendBar,
    SummaryView,
    StatsView,
    SampleProfileDrawer,
  },
  data() {
    return {
      title:
        document.querySelector('meta[name="gmlst-visual-title"]')?.content ||
        VISUAL_TITLE_FALLBACK,
      buildJob: createJobState(),
      locusDiffJob: createJobState(),
      pairDetailJob: createJobState(),
      sidebarCollapsed: false,
      isFullscreen: false,
      theme: "auto",
      locale: "en",
      tsvText: "",
      // Large files are kept in memory but never mirrored into the textarea:
      // a 4 MB TSV in a DOM <textarea> costs ~15 s of layout on first paint.
      tsvFromFile: false,
      tsvFileName: "",
      metadataText: "",
      metadataFromFile: false,
      metadataFileName: "",
      includeMissing: false,
      aggregateProfiles: true,
      mstMethod: "grapetree_classic",
      clusterThreshold: 1,
      showEdgeLabels: true,
      scaleNodeSize: true,
      overlapRelief: false,
      showNodeLabels: true,
      labelMode: "auto",
      showNodeCounts: true,
      showDirectedArrows: false,
      nodeLabelField: "",
      nodeScale: 1,
      hiddenNonTreeEdges: 0,
      analysisView: "graph",
      sidebarTab: "data",
      dataSubTab: "profile",
      samplesSubTab: "table",
      layoutMode: "grapetree",
      edgeLengthMode: "linear",
      edgeLengthModeAuto: true,
      edgeLengthScale: 50,
      longBranchMode: "normal",
      longBranchThreshold: 0,
      legendSelectValue: "",
      hiddenNodeIds: {},
      customNodeColors: {},
      nodeColorPickerTarget: null,
      nodeColorPickerValue: "#2563eb",
      colorScheme: "default",
      colorBy: "",
      shapeBy: "",
      suggestedColorFields: [],
      maxWeight: "",
      edgeWeightMax: 0,
      edgeWeightThreshold: 0,
      aggregateNodes: false,
      correctnessOverlay: true,
      viewFilterMode: "all",
      statusMessage: "",
      statusKey: "status.idleLoadPrompt",
      statusParams: {},
      buildError: "",
      statusKind: "",
      metadataFields: [],
      tableRows: [],
      tableQuery: "",
      tableSelectionOnly: false,
      tableSortKey: "sample_id",
      tableSortDirection: "asc",
      tableHiddenColumns: {},
      tableColumnsPopoverOpen: false,
      tableExpandedModalOpen: false,
      profileDrawerRow: null,
      clusterSummary: [],
      clusterFilter: "",
      distanceMatrix: [],
      matrixLabels: [],
      matrixTableRows: [],
      heatmapLabels: [],
      heatmapTableRows: [],
      heatmapLoci: [],
      heatmapCells: [],
      heatmapLocusQuery: "",
      compareLeftTsv: "",
      compareRightTsv: "",
      compareResultsSummary: null,
      compareResultRows: [],
      compareStatusFilter: "",
      compareLeftLabel: "",
      compareRightLabel: "",
      locusDiff: null,
      alleleFastaText: "",
      alleleFastaFileName: "",
      isDemoAlleleFasta: false,
      availableSchemes: [],
      selectedSequenceScheme: "auto",
      pairDetail: null,
      pairDetailOpen: false,
      systemPrefersDark: false,
      summary: {
        nodes: "-",
        edges: "-",
        metaFields: "-",
      },
      statsLine: "",
      statsMeta: null,
      legendItems: [],
      showSvgLegend: true,
      svgLegendPos: null,
      hiddenLegendValues: {},
      hoveredLegendValue: null,
      lastData: null,
      graphData: null,
      view: {
        scale: 1,
        tx: 0,
        ty: 0,
      },
      hasFittedCamera: false,
      dragging: false,
      dragStart: null,
      graphGroup: null,
      tooltip: {
        visible: false,
        title: "",
        lines: [],
        x: 0,
        y: 0,
      },
      inspectedItem: null,
      pinnedInspection: false,
      multiSelectedNodeIds: [],
      timelineField: "",
      timelineValue: 0,
      timelinePlaying: false,
      timelineTimer: null,
      manualRootId: null,
      currentLayout: null,
      currentRenderedGraph: null,
      currentEdgeWeightGraph: null,
      currentCollapseSourceGraph: null,
      nodeSearchQuery: "",
      nodeSearchActive: false,
      collapsedNodes: {},
      collapseThreshold: 0,
      nodePositionOverrides: {},
    };
  },
  computed: {
    viewTabs() {
      return [
        { id: "graph", label: this.t("views.graph") },
        { id: "matrix", label: this.t("views.matrix") },
        { id: "heatmap", label: this.t("views.heatmap") },
        { id: "stats", label: this.t("views.stats") },
        { id: "summary", label: this.t("views.summary") },
        { id: "compare", label: this.t("views.compare") },
      ];
    },
    displayStatusMessage() {
      if (this.statusKey) {
        return this.t(this.statusKey, this.statusParams);
      }
      return this.statusMessage;
    },
    localizedStatsLine() {
      const m = this.statsMeta;
      if (!m) return this.t("status.statsEmpty");
      if (m.kind === "mst") {
        return m.samples
          ? this.t("status.statsMstWithSamples", { nodes: m.nodes, edges: m.edges, samples: m.samples })
          : this.t("status.statsMst", { nodes: m.nodes, edges: m.edges });
      }
      if (m.kind === "matrix") return this.t("status.statsMatrix", { size: m.size });
      if (m.kind === "heatmap") {
        return this.t("status.statsHeatmap", { samples: m.samples, loci: m.loci });
      }
      if (m.kind === "compare") return this.t("status.statsCompare", { count: m.count });
      return this.t("status.statsEmpty");
    },
    themeLabel() {
      if (this.theme === "light") return this.t("topbar.themeLight");
      if (this.theme === "dark") return this.t("topbar.themeDark");
      return this.t("topbar.themeAuto");
    },
    labelModeText() {
      if (this.labelMode === "all") return this.t("studio.labelAll");
      if (this.labelMode === "off") return this.t("studio.labelOff");
      return this.t("studio.labelAuto");
    },
    isBuilding() {
      return this.buildJob.status === "loading";
    },
    hasAnyResult() {
      return Boolean(this.lastData || this.hasCompareData);
    },
    hasProfileInput() {
      return this.tsvText.trim().length > 0;
    },
    tsvInputValue() {
      return this.tsvFromFile ? "" : this.tsvText;
    },
    tsvPlaceholder() {
      if (this.tsvFromFile) {
        const source = this.tsvFileName || "file";
        return this.t("studio.loadedFromFilePlaceholder", { source });
      }
      return this.t("studio.pasteTsvPlaceholder");
    },
    metadataInputValue() {
      return this.metadataFromFile ? "" : this.metadataText;
    },
    metadataPlaceholder() {
      if (this.metadataFromFile) {
        const source = this.metadataFileName || "file";
        return this.t("studio.loadedFromFilePlaceholder", { source });
      }
      return this.t("studio.metaPlaceholder");
    },
    profilePreview() {
      const text = this.tsvText.trim();
      if (!text) return "";
      const lines = text.split(/\r?\n/).filter((line) => line.trim().length > 0);
      if (lines.length === 0) return "";
      const header = lines[0];
      const delimiter = header.includes("\t") ? "\t" : ",";
      const columns = header.split(delimiter).length;
      const samples = Math.max(lines.length - 1, 0);
      return this.t("studio.profilePreview", { samples, columns });
    },
    hasGraphData() {
      return Boolean(this.graphSource?.nodes?.length);
    },
    graphSource() {
      // Graph payload survives later matrix/heatmap builds; lastData is the
      // most recently built payload (any view).
      if (Array.isArray(this.lastData?.nodes) && this.lastData.nodes.length) {
        return this.lastData;
      }
      return this.graphData;
    },
    hasMatrixData() {
      return this.distanceMatrix.length > 0;
    },
    hasHeatmapData() {
      return this.heatmapLoci.length > 0;
    },
    hasCompareData() {
      return Boolean(this.compareResultsSummary);
    },
    canCompare() {
      return Boolean(this.compareLeftTsv.trim() && this.compareRightTsv.trim());
    },
    vizTitle() {
      const key = VIEW_TITLE_KEYS[this.analysisView];
      return key ? this.t(key) : this.t("views.fallbackTitle");
    },
    viewSubtitle() {
      return buildViewSubtitle({
        buildJob: this.buildJob,
        analysisView: this.analysisView,
        hasGraphData: this.hasGraphData,
        hasMatrixData: this.hasMatrixData,
        hasHeatmapData: this.hasHeatmapData,
        hasCompareData: this.hasCompareData,
        matrixLabels: this.matrixLabels,
        heatmapLabels: this.heatmapLabels,
        heatmapLoci: this.heatmapLoci,
        compareResultRows: this.compareResultRows,
        summaryData: this.summaryData,
        statsData: this.statsData,
        statsLine: this.localizedStatsLine,
        locale: this.locale,
      });
    },
    overviewMetrics() {
      return buildOverviewMetrics({
        analysisView: this.analysisView,
        metadataFields: this.metadataFields,
        matrixLabels: this.matrixLabels,
        hasMatrixData: this.hasMatrixData,
        heatmapLabels: this.heatmapLabels,
        heatmapLoci: this.heatmapLoci,
        compareResultsSummary: this.compareResultsSummary,
        statsData: this.statsData,
        summary: this.summary,
        locale: this.locale,
      });
    },
    statusKindClass() {
      return {
        ok: this.statusKind === "ok",
        error: this.statusKind === "error",
      };
    },
    tooltipStyle() {
      return {
        left: `${this.tooltip.x}px`,
        top: `${this.tooltip.y}px`,
      };
    },
    selectedTableNodeId() {
      return selectedNodeId(this.inspectedItem);
    },
    tableRenderLimit() {
      return 500;
    },
    visibleTableRows() {
      return this.filteredTableRows.slice(0, this.tableRenderLimit);
    },
    tableTruncated() {
      return this.filteredTableRows.length > this.tableRenderLimit;
    },
    filteredTableRows() {
      const selectedId = this.tableSelectionOnly ? this.selectedTableNodeId : null;
      return sortTableRows(
        filterRowsForSelection(
          filterRowsByCluster(filterTableRows(this.tableRows, this.tableQuery), this.clusterFilter),
          selectedId,
          this.tableSelectionOnly,
        ),
        this.tableSortKey,
        this.tableSortDirection,
      );
    },
    tableColumns() {
      return visibleTableColumns(this.metadataFields);
    },
    profileLocusNames() {
      if (Array.isArray(this.heatmapLoci) && this.heatmapLoci.length > 0) {
        return this.heatmapLoci;
      }
      return extractLocusNamesFromTsv(this.tsvText, this.metadataFields);
    },
    displayTableColumns() {
      return orderDisplayTableColumns(this.tableColumns, this.tableHiddenColumns);
    },
    toggleableTableColumns() {
      return this.tableColumns.filter((col) => col.key !== "sample_id");
    },
    hiddenTableColumnCount() {
      return this.toggleableTableColumns.filter((col) => Boolean(this.tableHiddenColumns[col.key])).length;
    },
    shapeFieldOptions() {
      return this.metadataFields.filter((f) => f !== this.colorBy);
    },
    clusterOptions() {
      const options = availableClusterOptions(this.clusterSummary);
      if (options.length) {
        return options;
      }
      const clusterIds = Array.from(
        new Set(
          this.tableRows
            .map((row) => row.cluster_id)
            .filter(
              (clusterId) =>
                clusterId !== undefined &&
                clusterId !== null &&
                clusterId !== "" &&
                String(clusterId) !== "-1",
            ),
        ),
      ).sort((left, right) => String(left).localeCompare(String(right), undefined, { numeric: true }));
      return clusterIds.map((clusterId) => ({
        value: String(clusterId),
        label: `Cluster ${clusterId}`,
      }));
    },
    statsData() {
      const graph = this.currentRenderedGraph || this.graphSource;
      const clusters = Array.isArray(this.graphSource?.cluster_summary)
        ? this.graphSource.cluster_summary
        : this.clusterSummary;
      const metadataFields = Array.isArray(this.graphSource?.metadata_fields)
        ? this.graphSource.metadata_fields
        : this.metadataFields;
      return buildGraphStats(
        graph?.nodes,
        graph?.edges,
        {
          clusterCount: clusters.length,
          metadataFields,
        },
      );
    },
    summaryData() {
      if (!this.statsData) return null;
      const s = this.statsData;
      const suggestions = [];
      if (s.outliers.length > 0) {
        suggestions.push(this.t("summary.suggestOutliers", { count: s.outliers.length }));
      }
      suggestions.push(this.t("summary.suggestMetadata"));
      if (s.zeroWeightCount > 0) {
        suggestions.push(this.t("summary.suggestZeroWeight", { count: s.zeroWeightCount }));
      }
      suggestions.push(this.t("summary.suggestHubs"));
      return {
        sample_count: s.nodeCount,
        mst_summary: {
          edges: s.edgeCount,
          weight_median: s.weightMedian,
          weight_max: s.weightMax,
          zero_weight_pairs: s.zeroWeightCount,
        },
        cluster_count: s.clusterCount,
        top_variable_nodes: s.topDegree.slice(0, 5),
        outliers: s.outliers,
        suggested_analysis: suggestions,
      };
    },
    isDarkTheme() {
      return this.theme === "dark" || (this.theme === "auto" && this.systemPrefersDark);
    },
    pairDetailLoading() {
      return this.pairDetailJob.status === "loading";
    },
    pairDetailError() {
      return this.pairDetailJob.error || "";
    },
    matrixTableRowsEffective() {
      return this.matrixTableRows.length ? this.matrixTableRows : this.tableRows;
    },
    heatmapTableRowsEffective() {
      return this.heatmapTableRows.length ? this.heatmapTableRows : this.tableRows;
    },
    filteredDistanceMatrixView() {
      const limit = this.matrixRenderLimit;
      const view = this.filteredDistanceMatrixBaseView;
      if (view.labels.length <= limit) {
        return view;
      }
      return {
        labels: view.labels.slice(0, limit),
        matrix: view.matrix.slice(0, limit).map((row) => row.slice(0, limit)),
      };
    },
    filteredDistanceMatrixBaseView() {
      const rows = this.matrixTableRows.length ? this.matrixTableRows : this.tableRows;
      return filterDistanceMatrix(
        this.matrixLabels,
        this.distanceMatrix,
        rows,
        this.clusterFilter,
      );
    },
    matrixRenderLimit() {
      return 200;
    },
    lociRenderLimit() {
      return 300;
    },
    matrixTruncated() {
      return this.filteredDistanceMatrixBaseView.labels.length > this.matrixRenderLimit;
    },
    matrixTruncatedCount() {
      return this.filteredDistanceMatrixBaseView.labels.length;
    },
    matrixMaxValue() {
      let max = 0;
      for (const row of this.filteredDistanceMatrixView.matrix) {
        for (const entry of row) {
          const n = Number(entry) || 0;
          if (n > max) max = n;
        }
      }
      return max || 1;
    },
    filteredHeatmapView() {
      const limit = this.matrixRenderLimit;
      const view = this.filteredHeatmapBaseView;
      if (view.labels.length <= limit) {
        return view;
      }
      return {
        labels: view.labels.slice(0, limit),
        loci: view.loci,
        cells: view.cells.slice(0, limit),
      };
    },
    filteredHeatmapBaseView() {
      const labels = this.heatmapLabels.length ? this.heatmapLabels : this.matrixLabels;
      const rows = this.heatmapTableRows.length ? this.heatmapTableRows : this.tableRows;
      return filterAlleleHeatmap(
        labels,
        this.heatmapLoci,
        this.heatmapCells,
        rows,
        this.clusterFilter,
      );
    },
    heatmapTruncated() {
      return this.filteredHeatmapBaseView.labels.length > this.matrixRenderLimit;
    },
    heatmapTruncatedCount() {
      return this.filteredHeatmapBaseView.labels.length;
    },
    heatmapAnnotationRows() {
      const rows = this.heatmapTableRows.length ? this.heatmapTableRows : this.tableRows;
      const colorMap = colorMapFor(rows, this.colorBy, this.colorScheme);
      return heatmapAnnotations(
        this.filteredHeatmapView.labels,
        rows,
        this.colorBy,
        colorMap,
      );
    },
    filteredHeatmapLociBaseView() {
      return filterAlleleHeatmapLoci(
        this.filteredHeatmapView.loci,
        this.filteredHeatmapView.cells,
        this.heatmapLocusQuery,
      );
    },
    filteredHeatmapLociView() {
      const raw = this.filteredHeatmapLociBaseView;
      const limit = this.lociRenderLimit;
      if (raw.loci.length <= limit) {
        return raw;
      }
      return {
        loci: raw.loci.slice(0, limit),
        cells: raw.cells.map((row) => row.slice(0, limit)),
      };
    },
    heatmapLociTruncated() {
      return this.filteredHeatmapLociBaseView.loci.length > this.lociRenderLimit;
    },
    heatmapLociTruncatedCount() {
      return this.filteredHeatmapLociBaseView.loci.length;
    },
    compareStatusOptions() {
      return compareStatusOptions(this.compareResultRows);
    },
    filteredCompareRows() {
      return filterCompareRows(this.compareResultRows, this.compareStatusFilter);
    },
    minEdgeWeightLabel() {
      if (!this.graphSource?.edges?.length) return "0";
      let min = Infinity;
      for (const edge of this.graphSource.edges) {
        const w = Number(edge.weight);
        if (w < min) min = w;
      }
      return String(min === Infinity ? 0 : min);
    },
    filteredEdgeCount() {
      const edges = this.currentEdgeWeightGraph?.edges || this.currentRenderedGraph?.edges || [];
      if (this.edgeWeightThreshold <= 0) {
        return edges.length;
      }
      return edges.filter((edge) => (Number(edge.weight) || 0) <= this.edgeWeightThreshold).length;
    },
    totalEdgeCount() {
      return (this.currentEdgeWeightGraph?.edges || this.currentRenderedGraph?.edges || []).length;
    },
    nodeSearchMatchCount() {
      const nodes = Array.isArray(this.currentRenderedGraph?.nodes)
        ? this.currentRenderedGraph.nodes
        : [];
      const query = this.nodeSearchQuery.trim().toLowerCase();
      const legendVal = this.legendSelectValue;
      if (!query && !legendVal) {
        return nodes.length;
      }
      return nodes.filter((node) => {
        const label = String(node.label || "").toLowerCase();
        const shown = String(this.nodeLabelText(node) || "").toLowerCase();
        const matchesQuery = !query || label.includes(query) || shown.includes(query);
        const matchesLegend = !legendVal
          || nodeCategoryCounts(node, this.colorBy).some(([k]) => k === legendVal);
        return matchesQuery && matchesLegend;
      }).length;
    },
    zoomPercent() {
      return Math.round((Number(this.view.scale) || 1) * 100);
    },
    timelineFields() {
      const nodes = this.graphSource?.nodes;
      if (!nodes?.length) return [];
      return this.metadataFields.filter((f) =>
        nodes.some((nd) => {
          const v = nd.meta?.[f];
          return v && /^\d{4}([-.]\d{1,2})?$/.test(String(v).trim());
        }),
      );
    },
    timelineMax() {
      if (!this.timelineField || !this.graphSource?.nodes?.length) return 0;
      let max = 0;
      for (const nd of this.graphSource.nodes) {
        const val = parseInt(String(nd.meta?.[this.timelineField] || "0"), 10) || 0;
        if (val > max) max = val;
      }
      return max;
    },
    comparedSelectedNodes() {
      if (!this.graphSource?.nodes || this.multiSelectedNodeIds.length < 2) return [];
      const idSet = new Set(this.multiSelectedNodeIds);
      return this.graphSource.nodes.filter((n) => idSet.has(String(n.id)));
    },
    comparedPairDistances() {
      const nodes = this.comparedSelectedNodes;
      if (nodes.length < 2 || !this.graphSource?.edges) return [];
      const idSet = new Set(nodes.map((n) => String(n.id)));
      const relevant = this.graphSource.edges.filter(
        (e) => idSet.has(String(e.source)) && idSet.has(String(e.target)),
      );
      const nodeMap = new Map(nodes.map((n) => [String(n.id), n]));
      return relevant.map((e) => {
        const loci = (e.mismatch_loci || []).join(", ");
        const count = Number(e.mismatch_count ?? (e.mismatch_loci || []).length);
        return {
          a: nodeMap.get(String(e.source))?.label || "?",
          b: nodeMap.get(String(e.target))?.label || "?",
          weight: e.weight,
          loci: loci || (count > 0 ? "omitted for large trees — use Compare loci" : ""),
        };
      });
    },
    isDirectedMethod() {
      return this.mstMethod === "grapetree_v2" || this.mstMethod === "edmonds";
    },
    pinnedNode() {
      if (!this.pinnedInspection || this.inspectedItem?.kind !== "node") {
        return null;
      }
      const targetId = this.inspectedItem.nodeId;
      const rendered = this.currentRenderedGraph?.nodes || [];
      const found = rendered.find((n) => n.id === targetId);
      if (found) return found;
      return (this.graphSource?.nodes || []).find((n) => n.id === targetId) || null;
    },
    pinnedNodeBreakdown() {
      const node = this.pinnedNode;
      if (!node || !this.colorBy) {
        return [];
      }
      const counts = nodeCategoryCounts(node, this.colorBy);
      if (!counts.length) return [];
      const total = counts.reduce((sum, [, c]) => sum + c, 0) || 1;
      const colorMap = colorMapFor(
        this.currentCollapseSourceGraph?.nodes || this.graphSource?.nodes || [],
        this.colorBy,
        this.colorScheme,
      );
      return counts.map(([value, count]) => ({
        value,
        count,
        pct: Math.round((count / total) * 100),
        color: colorMap.get(value) || "#2563eb",
      }));
    },
    pinnedNodeMetaEntries() {
      const node = this.pinnedNode;
      if (!node?.meta) return [];
      return Object.entries(node.meta)
        .filter(([key, val]) => key !== "duplicates" && String(val ?? "").trim() !== "")
        .slice(0, 8);
    },
    activeCanvasBadges() {
      const badges = [];
      if (this.clusterFilter) {
        badges.push({
          key: "cluster",
          label: this.t("hud.badgeCluster", { id: this.clusterFilter }),
          clear: () => { this.clusterFilter = ""; this.redrawFromLastData(); },
        });
      }
      if (this.manualRootId !== null) {
        badges.push({
          key: "root",
          label: this.t("hud.badgeManualRoot"),
          clear: () => this.clearManualRoot(),
        });
      }
      if (this.viewFilterMode !== "all") {
        const modeLabel =
          this.viewFilterMode === "component"
            ? this.t("studio.focusComponent")
            : this.viewFilterMode === "path"
              ? this.t("studio.focusPath")
              : this.viewFilterMode;
        badges.push({
          key: "focus",
          label: this.t("hud.badgeFocus", { mode: modeLabel }),
          clear: () => { this.viewFilterMode = "all"; this.redrawFromLastData(); },
        });
      }
      if (this.legendSelectValue) {
        badges.push({
          key: "legend",
          label: `${this.colorBy}: ${this.legendSelectValue}`,
          clear: () => this.clearNodeSearch(),
        });
      }
      const hiddenCount = Object.keys(this.hiddenNodeIds).length;
      if (hiddenCount > 0) {
        badges.push({
          key: "hidden",
          label: this.t("hud.badgeHidden", { count: hiddenCount }),
          clear: () => this.showAllHiddenNodes(),
        });
      }
      if (this.edgeWeightThreshold > 0) {
        badges.push({
          key: "weight",
          label: this.t("hud.badgeDistLe", { value: this.edgeWeightThreshold }),
          clear: () => { this.edgeWeightThreshold = 0; this.maxWeight = ""; this.redrawFromLastData(); },
        });
      }
      return badges;
    },
    nodeSearchTotal() {
      return Array.isArray(this.currentRenderedGraph?.nodes)
        ? this.currentRenderedGraph.nodes.length
        : 0;
    },
    collapsedNodeSet() {
      const graph = this.currentCollapseSourceGraph || this.currentRenderedGraph;
      return resolveCollapsedNodeSet(
        graph?.nodes || [],
        graph?.edges || [],
        this.currentLayout?.parent,
        this.collapsedNodes,
        this.collapseThreshold,
        edgeKey,
      );
    },
    thresholdHistogramBars() {
      const edges = this.currentEdgeWeightGraph?.edges || [];
      if (!edges.length) {
        return [];
      }
      if (this.edgeWeightMax <= 0) {
        return [{ key: 0, height: "100%", active: true }];
      }
      const binCount = Math.min(20, Math.max(8, this.edgeWeightMax + 1));
      const bins = Array.from({ length: binCount }, (_, index) => ({
        key: index,
        count: 0,
        lowerBound: (index / binCount) * this.edgeWeightMax,
        upperBound: ((index + 1) / binCount) * this.edgeWeightMax,
      }));
      edges.forEach((edge) => {
        const weight = Math.max(0, Math.min(this.edgeWeightMax, Number(edge.weight) || 0));
        const scaledIndex = Math.floor((weight / this.edgeWeightMax) * binCount);
        const index = Math.min(binCount - 1, scaledIndex);
        bins[index].count += 1;
      });
      const maxCount = Math.max(...bins.map((bin) => bin.count), 1);
      return bins.map((bin) => ({
        key: bin.key,
        height: `${Math.max(14, (bin.count / maxCount) * 100)}%`,
        active: this.edgeWeightThreshold <= 0 || bin.lowerBound <= this.edgeWeightThreshold,
      }));
    },
    studioPaneMeta() {
      const map = {
        data: { title: this.t("studio.paneDataTitle"), subtitle: this.t("studio.paneDataSub") },
        style: { title: this.t("studio.paneStyleTitle"), subtitle: this.t("studio.paneStyleSub") },
        topology: { title: this.t("studio.paneTopologyTitle"), subtitle: this.t("studio.paneTopologySub") },
        samples: { title: this.t("studio.paneSamplesTitle"), subtitle: this.t("studio.paneSamplesSub") },
        export: { title: this.t("studio.paneExportTitle"), subtitle: this.t("studio.paneExportSub") },
      };
      return map[this.sidebarTab] || map.data;
    },
    maxClusterSamples() {
      let max = 1;
      for (const c of this.clusterSummary || []) {
        const n = Number(c.sample_count) || 0;
        if (n > max) max = n;
      }
      return max;
    },
  },
  watch: {
    analysisView() {
      this.syncCanvasInteraction();
    },
    "multiSelectedNodeIds.length"(nextLen, prevLen) {
      if (nextLen >= 2 && prevLen < 2 && this.analysisView === "graph") {
        this.samplesSubTab = "inspect";
      }
    },
    hoveredLegendValue() {
      this._applyLegendHover();
    },
    timelineField(nextField) {
      if (!nextField) {
        this.stopTimeline();
        this.timelineValue = 0;
      }
    },
    colorBy() {
      if (!this._suppressUrlSync) {
        this.hiddenLegendValues = {};
        this.legendSelectValue = "";
        this.hoveredLegendValue = null;
      }
      this.syncViewStateToUrl();
    },
    shapeBy() { this.syncViewStateToUrl(); },
    layoutMode() { this.syncViewStateToUrl(); },
    mstMethod() { this.syncViewStateToUrl(); },
    labelMode() { this.syncViewStateToUrl(); },
    aggregateProfiles() { this.syncViewStateToUrl(); },
    nodeScale() { this.syncViewStateToUrl(); },
    edgeLengthScale() { this.syncViewStateToUrl(); },
    locale(next) {
      document.documentElement.lang = next === "zh" ? "zh-CN" : "en";
      this.syncViewStateToUrl();
      if (this.hasGraphData && this.analysisView === "graph") {
        this.$nextTick(() => this.redrawFromLastData());
      }
    },
  },
  created() {
    this.initLocale();
  },
  mounted() {
    this._boundCanvas = null;
    this._pendingNodeClick = null;
    this._debounceTimer = null;
    this._dragRaf = null;
    this._zoomRaf = null;
    this._zoomSettleTimer = null;
    this._lodRaf = null;
    this._isInteracting = false;
    this._cam = { scale: 1, tx: 0, ty: 0 };
    this._cachedInvCtm = null;
    this._cachedInvCtmAt = 0;
    this._cachedCanvasRect = null;
    this._cachedCanvasRectAt = 0;
    this._labelLodItems = [];
    this._labelLodCircles = [];
    this._labelDomEntries = [];
    this._edgeLabelDomEntries = [];
    this._gesture = createGestureState();
    this._buildAbort = null;
    this._locusDiffAbort = null;
    this._pairDetailAbort = null;
    this._suppressUrlSync = false;
    this._fitScale = null;
    this._datasetRevision = 0;
    this._graphInputKey = "";
    this._graphBaseInputKey = "";
    this._matrixInputKey = "";
    this._matrixBaseInputKey = "";
    this._heatmapInputKey = "";
    this.initTheme();
    this.loadAvailableSchemes();
    if (window.innerWidth <= 700) {
      this.sidebarCollapsed = true;
    }
    this._suppressUrlSync = true;
    try {
      this.loadViewStateFromUrl();
    } finally {
      this._suppressUrlSync = false;
    }
    this._onFullscreenChange = () => {
      this.isFullscreen = Boolean(document.fullscreenElement);
    };
    document.addEventListener("fullscreenchange", this._onFullscreenChange);
    this.syncCanvasInteraction();
    window.addEventListener("mousemove", this.onMouseMove);
    window.addEventListener("mouseup", this.onMouseUp);
    window.addEventListener("touchmove", this.onTouchMove, { passive: false });
    window.addEventListener("touchend", this.onTouchEnd);
    this._boundKeydown = (event) => this.handleGlobalKeydown(event);
    window.addEventListener("keydown", this._boundKeydown);
    this._themeMedia = window.matchMedia("(prefers-color-scheme: dark)");
    this.systemPrefersDark = Boolean(this._themeMedia.matches);
    this._onThemeMediaChange = () => {
      this.systemPrefersDark = Boolean(this._themeMedia?.matches);
      if (this.theme === "auto" && this.hasGraphData) {
        this.$nextTick(() => this.redrawFromLastData());
      }
    };
    this._themeMedia.addEventListener("change", this._onThemeMediaChange);
    this._beforeUnload = (event) => {
      if (this.graphSource && Object.keys(this.nodePositionOverrides).length > 0) {
        event.preventDefault();
      }
    };
    window.addEventListener("beforeunload", this._beforeUnload);
  },
  beforeUnmount() {
    this.stopTimeline();
    if (this._buildAbort) {
      this._buildAbort.abort();
      this._buildAbort = null;
    }
    if (this._locusDiffAbort) {
      this._locusDiffAbort.abort();
      this._locusDiffAbort = null;
    }
    if (this._pairDetailAbort) {
      this._pairDetailAbort.abort();
      this._pairDetailAbort = null;
    }
    if (this._redrawRaf) {
      cancelAnimationFrame(this._redrawRaf);
      this._redrawRaf = null;
    }
    if (this._dragRaf) {
      cancelAnimationFrame(this._dragRaf);
      this._dragRaf = null;
    }
    if (this._zoomRaf) {
      cancelAnimationFrame(this._zoomRaf);
      this._zoomRaf = null;
    }
    if (this._zoomSettleTimer) {
      clearTimeout(this._zoomSettleTimer);
      this._zoomSettleTimer = null;
    }
    if (this._lodRaf) {
      cancelAnimationFrame(this._lodRaf);
      this._lodRaf = null;
    }
    if (this._debounceTimer) {
      clearTimeout(this._debounceTimer);
      this._debounceTimer = null;
    }
    if (this._onFullscreenChange) {
      document.removeEventListener("fullscreenchange", this._onFullscreenChange);
      this._onFullscreenChange = null;
    }
    this.detachCanvasListeners();
    window.removeEventListener("mousemove", this.onMouseMove);
    window.removeEventListener("mouseup", this.onMouseUp);
    window.removeEventListener("touchmove", this.onTouchMove);
    window.removeEventListener("touchend", this.onTouchEnd);
    if (this._boundKeydown) {
      window.removeEventListener("keydown", this._boundKeydown);
      this._boundKeydown = null;
    }
    if (this._themeMedia && this._onThemeMediaChange) {
      this._themeMedia.removeEventListener("change", this._onThemeMediaChange);
      this._themeMedia = null;
      this._onThemeMediaChange = null;
    }
    if (this._pendingNodeClick) {
      window.clearTimeout(this._pendingNodeClick);
      this._pendingNodeClick = null;
    }
    if (this._beforeUnload) {
      window.removeEventListener("beforeunload", this._beforeUnload);
    }
  },
  methods: {
    t(key, params) {
      return translate(this.locale, key, params);
    },
    initLocale() {
      let saved = "";
      try {
        saved = localStorage.getItem(LOCALE_STORAGE_KEY) || "";
      } catch {
        saved = "";
      }
      const next = detectInitialLocale({
        search: typeof location !== "undefined" ? location.search : "",
        storageLocale: saved,
        navigatorLanguage: typeof navigator !== "undefined" ? navigator.language : "",
      });
      this.locale = next;
      if (typeof document !== "undefined") {
        document.documentElement.lang = next === "zh" ? "zh-CN" : "en";
      }
    },
    setLocale(nextLocale) {
      if (nextLocale !== "zh" && nextLocale !== "en") return;
      this.locale = nextLocale;
      try {
        localStorage.setItem(LOCALE_STORAGE_KEY, nextLocale);
      } catch {
        // Ignore storage quota / private mode errors
      }
      if (typeof document !== "undefined") {
        document.documentElement.lang = nextLocale === "zh" ? "zh-CN" : "en";
      }
    },
    tableColumnLabel(column) {
      const key = TABLE_COL_KEYS[column.key];
      return key ? this.t(key) : column.label;
    },
    clusterOptionLabel(option) {
      if (this.locale !== "zh") return option.label;
      return String(option.label || "").replace(/^Cluster\s+/i, "分簇 ");
    },
    inspectKindLabel(kind) {
      if (kind === "node") return this.t("studio.kindNode");
      if (kind === "edge") return this.t("studio.kindEdge");
      if (kind === "layout") return this.t("studio.kindLayout");
      return kind;
    },
    formatInspectLine(line) {
      const text = String(line || "");
      if (this.locale !== "zh") return text;
      if (text.startsWith("members: ")) {
        return this.t("inspector.lineMembers", { value: text.slice(9) });
      }
      if (text.startsWith("samples: ")) {
        return this.t("inspector.lineSamples", { value: text.slice(9) });
      }
      const moreMatch = text.match(/^… \+(\d+) more$/);
      if (moreMatch) {
        return this.t("inspector.lineMore", { count: moreMatch[1] });
      }
      return text;
    },
    formatDiffType(diffType) {
      if (diffType === "allele_difference") return this.t("studio.diffTypeAllele");
      if (diffType === "left_missing") return this.t("studio.diffTypeLeftMissing");
      if (diffType === "right_missing") return this.t("studio.diffTypeRightMissing");
      if (diffType === "both_missing") return this.t("studio.diffTypeBothMissing");
      return diffType;
    },
    toggleFullscreen() {
      if (!document.fullscreenElement) {
        document.documentElement.requestFullscreen().then(() => {
          this.isFullscreen = true;
        }).catch(() => {});
      } else {
        document.exitFullscreen().then(() => {
          this.isFullscreen = false;
        }).catch(() => {});
      }
    },
    syncViewStateToUrl() {
      if (this._suppressUrlSync) {
        return;
      }
      const query = serializeViewStateParams(this);
      const url = query ? `${location.pathname}?${query}` : location.pathname;
      history.replaceState(null, "", url);
    },
    loadViewStateFromUrl() {
      const patch = parseViewStateParams(location.search);
      Object.assign(this, patch);
      if (patch.theme) {
        document.documentElement.setAttribute("data-theme", patch.theme);
      }
      if (patch.locale) {
        document.documentElement.lang = patch.locale === "zh" ? "zh-CN" : "en";
      }
    },
    onLongBranchModeChange() {
      this.longBranchThreshold = resolveLongBranchThreshold(
        this.longBranchMode,
        this.longBranchThreshold,
        this.edgeWeightMax,
      );
      this.debouncedRedraw();
    },
    initTheme() {
      let saved = null;
      try {
        saved = localStorage.getItem("gmlst-theme");
      } catch {
        saved = null;
      }
      if (saved === "light" || saved === "dark") {
        this.theme = saved;
        document.documentElement.setAttribute("data-theme", saved);
      } else {
        this.theme = "auto";
        document.documentElement.removeAttribute("data-theme");
      }
    },
    toggleMultiSelect(nodeId) {
      const id = String(nodeId);
      const idx = this.multiSelectedNodeIds.indexOf(id);
      if (idx >= 0) {
        this.multiSelectedNodeIds.splice(idx, 1);
      } else {
        this.multiSelectedNodeIds.push(id);
      }
      this.redrawFromLastData();
    },
    clearMultiSelect() {
      this.multiSelectedNodeIds = [];
      this.redrawFromLastData();
    },
    timelineFieldOptions() {
      if (!this.graphSource?.nodes?.length) return [];
      const fields = this.metadataFields.filter((f) => {
        return this.graphSource.nodes.some((nd) => {
          const v = nd.meta?.[f];
          return v && /^\d{4}([-.]\d{1,2})?$/.test(String(v).trim());
        });
      });
      return fields;
    },
    timelineMaxValue() {
      if (!this.timelineField || !this.graphSource?.nodes) return 0;
      return Math.max(
        ...this.graphSource.nodes.map((nd) =>
          parseInt(String(nd.meta?.[this.timelineField] || "0"), 10) || 0,
        ),
      );
    },
    timelineNodeVisible(node) {
      if (!this.timelineField || this.timelineValue <= 0) return true;
      const year = parseInt(String(node.meta?.[this.timelineField] || "0"), 10) || 0;
      return year <= this.timelineValue;
    },
    toggleTimelinePlay() {
      if (this.timelinePlaying) {
        this.stopTimeline();
      } else {
        this.startTimeline();
      }
    },
    startTimeline() {
      if (!this.timelineField) return;
      this.stopTimeline();
      const steps = extractTimelineSteps(this.graphSource?.nodes || [], this.timelineField);
      if (!steps.length) {
        return;
      }
      this.timelinePlaying = true;
      const advance = () => {
        const next = nextTimelineValue(steps, this.timelineValue);
        this.timelineValue = next.value;
        if (next.done) {
          this.stopTimeline();
        }
        this.redrawFromLastData();
      };
      advance();
      if (this.timelinePlaying) {
        this.timelineTimer = window.setInterval(advance, 400);
      }
    },
    stopTimeline() {
      this.timelinePlaying = false;
      if (this.timelineTimer) {
        window.clearInterval(this.timelineTimer);
        this.timelineTimer = null;
      }
    },
    resetTimeline() {
      this.stopTimeline();
      this.timelineValue = 0;
      this.redrawFromLastData();
    },
    selectedNodesForCompare() {
      if (!this.graphSource?.nodes) return [];
      const idSet = new Set(this.multiSelectedNodeIds);
      return this.graphSource.nodes.filter((n) => idSet.has(String(n.id)));
    },
    comparePairsDistance() {
      const nodes = this.selectedNodesForCompare();
      if (nodes.length < 2 || !this.graphSource?.edges) return [];
      const idSet = new Set(nodes.map((n) => String(n.id)));
      const relevant = this.graphSource.edges.filter(
        (e) => idSet.has(String(e.source)) && idSet.has(String(e.target)),
      );
      const nodeMap = new Map(nodes.map((n) => [String(n.id), n]));
      return relevant.map((e) => {
        const loci = (e.mismatch_loci || []).join(", ");
        const count = Number(e.mismatch_count ?? (e.mismatch_loci || []).length);
        return {
          a: nodeMap.get(String(e.source))?.label || "?",
          b: nodeMap.get(String(e.target))?.label || "?",
          weight: e.weight,
          loci: loci || (count > 0 ? "omitted for large trees — use Compare loci" : ""),
        };
      });
    },
    shapeIndexFor(value) {
      const str = String(value);
      let hash = 0;
      for (let i = 0; i < str.length; i++) {
        hash = ((hash << 5) - hash + str.charCodeAt(i)) & 0xffffffff;
      }
      return Math.abs(hash) % 5;
    },
    cycleTheme() {
      const order = ["auto", "light", "dark"];
      const next = order[(order.indexOf(this.theme) + 1) % order.length];
      this.theme = next;
      if (next === "auto") {
        document.documentElement.removeAttribute("data-theme");
        try {
          localStorage.removeItem("gmlst-theme");
        } catch {
          // Ignore storage access / private mode errors
        }
      } else {
        document.documentElement.setAttribute("data-theme", next);
        try {
          localStorage.setItem("gmlst-theme", next);
        } catch {
          // Ignore storage quota / private mode errors
        }
      }
      this.syncViewStateToUrl();
      if (this.hasGraphData) {
        this.$nextTick(() => this.redrawFromLastData());
      }
    },
    toggleSidebar() {
      this.sidebarCollapsed = !this.sidebarCollapsed;
    },
    selectSidebarTab(tabId) {
      if (!this.sidebarCollapsed && this.sidebarTab === tabId) {
        this.sidebarCollapsed = true;
        return;
      }
      this.sidebarTab = tabId;
      this.sidebarCollapsed = false;
    },
    onNodeSearch() {
      this.legendSelectValue = "";
      this.nodeSearchActive = Boolean(this.nodeSearchQuery.trim());
      this.redrawFromLastData();
    },
    clearNodeSearch() {
      this.nodeSearchQuery = "";
      this.nodeSearchActive = false;
      this.legendSelectValue = "";
      this.redrawFromLastData();
    },
    focusNodeSearchInput() {
      this.sidebarCollapsed = false;
      this.sidebarTab = "style";
      this.$nextTick(() => {
        const input = document.getElementById("node-search");
        if (input && typeof input.focus === "function") {
          input.focus();
          if (typeof input.select === "function") {
            input.select();
          }
        }
      });
    },
    handleGlobalKeydown(event) {
      const tag = event.target?.tagName;
      const editable = tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT"
        || event.target?.isContentEditable;
      const mod = event.ctrlKey || event.metaKey;
      if (mod && !event.altKey && String(event.key || "").toLowerCase() === "f") {
        if (this.analysisView === "graph" && !editable) {
          event.preventDefault();
          if (this.sidebarCollapsed) {
            this.sidebarCollapsed = false;
          }
          this.focusNodeSearchInput();
        }
        return;
      }
      if (mod && String(event.key || "").toLowerCase() === "s") {
        if (editable) return;
        event.preventDefault();
        if (this.analysisView === "graph") {
          this.exportGraphJson();
        }
        return;
      }
      if (mod && String(event.key || "").toLowerCase() === "e") {
        if (editable) return;
        event.preventDefault();
        if (this.analysisView === "graph") {
          this.exportNewick();
        }
        return;
      }
      if (!mod && event.key === "/") {
        if (editable) {
          return;
        }
        event.preventDefault();
        if (this.analysisView === "graph" && this.hasGraphData) {
          this.focusNodeSearchInput();
        } else {
          this.sidebarCollapsed = false;
          this.sidebarTab = "data";
          this.dataSubTab = "profile";
          this.$nextTick(() => document.getElementById("tsv-input")?.focus());
        }
        return;
      }
      if (!mod && String(event.key || "").toLowerCase() === "f" && !event.altKey) {
        if (!editable && this.analysisView === "graph" && this.hasGraphData) {
          event.preventDefault();
          this.fitView();
        }
        return;
      }
      if (!mod && event.key === "Escape") {
        if (this.profileDrawerRow) {
          this.closeSampleProfile();
          return;
        }
        if (this.tableExpandedModalOpen) {
          this.tableExpandedModalOpen = false;
          return;
        }
        if (this.tableColumnsPopoverOpen) {
          this.tableColumnsPopoverOpen = false;
          return;
        }
        if (this.buildError) {
          this.dismissBuildError();
        }
        if (this.pinnedInspection) {
          this.closeInspector();
        }
        if (this.legendSelectValue || this.nodeSearchActive) {
          this.clearNodeSearch();
        }
        return;
      }
      if (!mod && (event.key === "+" || event.key === "=")) {
        if (editable) return;
        if (this.analysisView === "graph") {
          event.preventDefault();
          this.zoomIn();
        }
        return;
      }
      if (!mod && event.key === "-") {
        if (editable) return;
        if (this.analysisView === "graph") {
          event.preventDefault();
          this.zoomOut();
        }
        return;
      }
    },
    attachCanvasListeners() {
      const canvas = this.$refs.canvas;
      if (!canvas || canvas === this._boundCanvas) {
        return;
      }
      this.detachCanvasListeners();
      canvas.addEventListener("wheel", this.handleWheel, { passive: false });
      canvas.addEventListener("mousedown", this.onMouseDown);
      canvas.addEventListener("touchstart", this.onTouchStart, { passive: false });
      this._boundCanvas = canvas;
    },
    detachCanvasListeners() {
      if (!this._boundCanvas) {
        return;
      }
      this._boundCanvas.removeEventListener("wheel", this.handleWheel);
      this._boundCanvas.removeEventListener("mousedown", this.onMouseDown);
      this._boundCanvas.removeEventListener("touchstart", this.onTouchStart);
      this._boundCanvas = null;
    },
    syncCanvasInteraction() {
      if (this._pendingNodeClick) {
        window.clearTimeout(this._pendingNodeClick);
        this._pendingNodeClick = null;
      }
      if (this.analysisView !== "graph") {
        this.detachCanvasListeners();
        this.graphGroup = null;
        this._gesture = endGesture();
        this.dragging = false;
        this.dragStart = null;
        if (this._dragRaf) {
          cancelAnimationFrame(this._dragRaf);
          this._dragRaf = null;
        }
        return;
      }
      this.$nextTick(() => {
        this.attachCanvasListeners();
        if (Array.isArray(this.graphSource?.nodes) && Array.isArray(this.graphSource?.edges)) {
          this.redrawFromLastData();
          if (!this.hasFittedCamera) {
            this.$nextTick(() => this.fitView());
          }
        }
      });
    },
    viewAvailable(_viewId) {
      return true;
    },
    isViewBuilt(viewId) {
      switch (viewId) {
        case "matrix":
          return this.hasMatrixData;
        case "heatmap":
          return this.hasHeatmapData;
        case "compare":
          return this.hasCompareData;
        case "summary":
        case "stats":
        case "graph":
          return this.hasGraphData;
        default:
          return true;
      }
    },
    viewBuildHint(viewId) {
      switch (viewId) {
        case "matrix":
          return this.hasMatrixData
            ? this.t("views.hintMatrixBuilt")
            : this.t("views.hintMatrixUnbuilt");
        case "heatmap":
          return this.hasHeatmapData
            ? this.t("views.hintHeatmapBuilt")
            : this.t("views.hintHeatmapUnbuilt");
        case "compare":
          if (this.hasCompareData) return this.t("views.hintCompareBuilt");
          return this.canCompare
            ? this.t("views.hintCompareReady")
            : this.t("views.hintCompareUnbuilt");
        case "summary":
          return this.hasGraphData
            ? this.t("views.hintSummaryBuilt")
            : this.t("views.hintSummaryUnbuilt");
        case "stats":
          return this.hasGraphData
            ? this.t("views.hintStatsBuilt")
            : this.t("views.hintStatsUnbuilt");
        default: {
          const key = VIEW_TITLE_KEYS[viewId];
          return key ? this.t(key) : viewId;
        }
      }
    },
    switchAnalysisView(viewId) {
      this.analysisView = viewId;
      if (
        (viewId === "stats" || viewId === "summary") &&
        !this.hasGraphData &&
        this.hasProfileInput &&
        !this.isBuilding
      ) {
        this.buildMst(viewId);
      }
    },
    _abortPendingAnalysisRequests() {
      if (this._buildAbort) {
        this._buildAbort.abort();
        this._buildAbort = null;
      }
      if (this._locusDiffAbort) {
        this._locusDiffAbort.abort();
        this._locusDiffAbort = null;
      }
      if (this._pairDetailAbort) {
        this._pairDetailAbort.abort();
        this._pairDetailAbort = null;
      }
    },
    _currentBuildSignature(kind) {
      const rev = this._datasetRevision || 0;
      const base = `${rev}|${Boolean(this.aggregateProfiles)}`;
      if (kind === "heatmap") {
        return base;
      }
      const parsedThreshold = parseClusterThreshold(this.clusterThreshold);
      const thresholdKey = parsedThreshold === null ? "default" : String(parsedThreshold);
      return `${base}|${Boolean(this.includeMissing)}|${thresholdKey}`;
    },
    _clearCrossViewArtifacts({ keepGraph = false, keepMatrix = false, keepHeatmap = false } = {}) {
      if (!keepGraph) {
        this.graphData = null;
        this.currentLayout = null;
        this.currentRenderedGraph = null;
        this.currentEdgeWeightGraph = null;
        this.currentCollapseSourceGraph = null;
        this.legendItems = [];
        this.hasFittedCamera = false;
        this._graphInputKey = "";
        this._graphBaseInputKey = "";
        this.clearSvg();
      }
      if (!keepMatrix) {
        this.distanceMatrix = [];
        this.matrixLabels = [];
        this.matrixTableRows = [];
        this._matrixInputKey = "";
        this._matrixBaseInputKey = "";
      }
      if (!keepHeatmap) {
        this.heatmapLabels = [];
        this.heatmapTableRows = [];
        this.heatmapLoci = [];
        this.heatmapCells = [];
        this.heatmapLocusQuery = "";
        this._heatmapInputKey = "";
      }
    },
    _invalidateDatasetArtifacts() {
      this.stopTimeline();
      if (this._pendingNodeClick) {
        window.clearTimeout(this._pendingNodeClick);
        this._pendingNodeClick = null;
      }
      this._abortPendingAnalysisRequests();
      this.buildJob = createJobState();
      this.locusDiffJob = createJobState();
      this.pairDetailJob = createJobState();
      this.buildError = "";
      this.lastData = null;
      this._clearCrossViewArtifacts();
      this.tableRows = [];
      this.tableQuery = "";
      this.tableSelectionOnly = false;
      this.clusterSummary = [];
      this.clusterFilter = "";
      this.metadataFields = [];
      this.suggestedColorFields = [];
      this.compareLeftLabel = "";
      this.compareRightLabel = "";
      this.locusDiff = null;
      this.pairDetail = null;
      this.pairDetailOpen = false;
      this.manualRootId = null;
      this.nodePositionOverrides = {};
      this.collapsedNodes = {};
      this.collapseThreshold = 0;
      this.maxWeight = "";
      this.edgeWeightThreshold = 0;
      this.edgeWeightMax = 0;
      this.longBranchMode = "normal";
      this.longBranchThreshold = 0;
      this.viewFilterMode = "all";
      this.hiddenNodeIds = {};
      this.customNodeColors = {};
      this.nodeColorPickerTarget = null;
      this.nodeSearchQuery = "";
      this.nodeSearchActive = false;
      this.timelineField = "";
      this.timelineValue = 0;
      this.hiddenNonTreeEdges = 0;
      this.inspectedItem = null;
      this.pinnedInspection = false;
      this.multiSelectedNodeIds = [];
      this.legendSelectValue = "";
      this.hiddenLegendValues = {};
      this.hoveredLegendValue = null;
      this.summary = { nodes: "-", edges: "-", metaFields: "-" };
      this.statsMeta = null;
    },
    onTsvInput(event) {
      const nextValue = event.target.value;
      const changed = nextValue !== this.tsvText;
      this.tsvFromFile = false;
      this.tsvFileName = "";
      this.tsvText = nextValue;
      if (changed) {
        this._datasetRevision = (this._datasetRevision || 0) + 1;
        this._invalidateDatasetArtifacts();
      }
      if (this.isDemoAlleleFasta) {
        this.alleleFastaText = "";
        this.alleleFastaFileName = "";
        this.isDemoAlleleFasta = false;
      }
    },
    onMetadataInput(event) {
      const nextValue = event.target.value;
      const changed = nextValue !== this.metadataText;
      this.metadataFromFile = false;
      this.metadataFileName = "";
      this.metadataText = nextValue;
      if (changed) {
        this._datasetRevision = (this._datasetRevision || 0) + 1;
        this._invalidateDatasetArtifacts();
      }
    },
    async onFileChange(event) {
      const input = event.target;
      const file = input?.files?.[0];
      if (!file) {
        return;
      }
      try {
        const text = await readFileWithSizeCheck(file);
        const changed = text !== this.tsvText;
        this.tsvText = text;
        this.tsvFromFile = true;
        this.tsvFileName = file.name;
        if (changed) {
          this._datasetRevision = (this._datasetRevision || 0) + 1;
          this._invalidateDatasetArtifacts();
        }
        if (this.isDemoAlleleFasta) {
          this.alleleFastaText = "";
          this.alleleFastaFileName = "";
          this.isDemoAlleleFasta = false;
        }
        this.setStatusKey("ok", "status.profileLoaded");
      } catch (error) {
        this.setStatus("error", error.message);
      } finally {
        if (input) {
          input.value = "";
        }
      }
    },
    async onAlleleFastaFileChange(event) {
      const input = event.target;
      const file = input?.files?.[0];
      if (!file) return;
      try {
        const text = await readFileWithSizeCheck(file);
        this.onPairUploadFasta(text, file.name);
        this.setStatusKey("ok", "status.fastaLoaded", { name: file.name });
      } catch (error) {
        this.setStatus("error", error.message);
      } finally {
        if (input) {
          input.value = "";
        }
      }
    },
    async loadAvailableSchemes() {
      try {
        const data = await fetchAvailableSchemes();
        this.availableSchemes = Array.isArray(data?.schemes) ? data.schemes : [];
      } catch {
        this.availableSchemes = [];
      }
    },
    async onMetadataFileChange(event) {
      const input = event.target;
      const file = input?.files?.[0];
      if (!file) {
        return;
      }
      try {
        const text = await readFileWithSizeCheck(file);
        const changed = text !== this.metadataText;
        this.metadataText = text;
        this.metadataFromFile = true;
        this.metadataFileName = file.name;
        if (changed) {
          this._datasetRevision = (this._datasetRevision || 0) + 1;
          this._invalidateDatasetArtifacts();
        }
        this.setStatusKey("ok", "status.metadataLoaded");
      } catch (error) {
        this.setStatus("error", error.message);
      } finally {
        if (input) {
          input.value = "";
        }
      }
    },
    async onSessionFileChange(event) {
      const input = event.target;
      const file = input?.files?.[0];
      if (!file) {
        return;
      }
      try {
        const payload = parseSessionPayload(await readFileWithSizeCheck(file));
        this.applySessionPayload(payload);
        this.setStatusKey("ok", "status.sessionRestored");
      } catch (error) {
        this.setStatusKey("error", "status.sessionLoadFailed", { error: error.message });
      } finally {
        if (input) {
          input.value = "";
        }
      }
    },
    nodeLabelText(node) {
      const field = this.nodeLabelField;
      if (!field) {
        return node.label;
      }
      if (field === "cluster_id") {
        const cluster = node.cluster_id;
        return cluster === undefined || cluster === null || String(cluster) === "-1"
          ? node.label
          : String(cluster);
      }
      const raw = node.meta?.[field];
      if (raw === undefined || raw === null || String(raw).trim() === "") {
        return node.label;
      }
      // Aggregated nodes join differing member values with " | "; keep the
      // first value so labels stay compact.
      return String(raw).split(" | ")[0];
    },
    _autoEdgeLengthMode(data) {
      // Linear branch lengths only make sense when the allele-distance
      // range is narrow (classical MLST). cgMLST distances reach tens to
      // hundreds of alleles, which would compress dense clusters into a
      // hairball; logarithmic scaling keeps the tree readable.
      const weights = (data?.edges || [])
        .map((edge) => Number(edge.weight) || 0)
        .filter((weight) => weight > 0);
      if (!weights.length) {
        return "linear";
      }
      return Math.max(...weights) >= 20 ? "log" : "linear";
    },
    onEdgeLengthModeChange() {
      this.edgeLengthModeAuto = false;
      this.redrawFromLastData();
    },
    graphTheme() {
      const styles = getComputedStyle(document.documentElement);
      const read = (name, fallback) => styles.getPropertyValue(name).trim() || fallback;
      return {
        edgeMin: read("--graph-edge-min", "#cbd5e1"),
        edgeMax: read("--graph-edge-max", "#334155"),
        edgeWeak: read("--graph-edge-weak", "#d5dee9"),
        edgeLabel: read("--graph-edge-label", "#475569"),
        labelHalo: read("--graph-label-halo", "#ffffff"),
        nodeStroke: read("--graph-node-stroke", "#ffffff"),
        ring: read("--graph-node-ring", "rgba(15, 23, 42, 0.35)"),
        ringStroke: read("--graph-node-ring-stroke", "rgba(15, 23, 42, 0.5)"),
        labelBg: read("--graph-label-bg", "rgba(255, 255, 255, 0.9)"),
        labelStroke: read("--graph-label-stroke", "rgba(203, 213, 225, 0.9)"),
        labelText: read("--graph-label-text", "#1f2937"),
        labelTextStrong: read("--graph-label-text-strong", "#0f172a"),
        scaleBg: read("--graph-scale-bg", "rgba(255, 255, 255, 0.88)"),
        scaleStroke: read("--graph-scale-stroke", "rgba(203, 213, 225, 0.65)"),
        edgeConnector: read("--graph-edge-connector", "rgba(100, 116, 139, 0.55)"),
      };
    },
    async loadDemoDataset() {
      this._datasetRevision = (this._datasetRevision || 0) + 1;
      this._invalidateDatasetArtifacts();
      this.tsvText = DEMO_PROFILE_TSV;
      this.tsvFromFile = false;
      this.tsvFileName = "";
      this.metadataText = DEMO_METADATA_TSV;
      this.metadataFromFile = false;
      this.metadataFileName = "";
      this.alleleFastaText = DEMO_ALLELE_FASTA;
      this.alleleFastaFileName = "demo_cgmlst_alleles.fasta";
      this.isDemoAlleleFasta = true;
      await this.buildMst();
    },
    setLayoutMode(mode) {
      if (this.layoutMode === mode) return;
      this.layoutMode = mode;
      this.changeLayoutMode();
    },
    setEdgeLengthMode(mode) {
      if (this.edgeLengthMode === mode && !this.edgeLengthModeAuto) return;
      this.edgeLengthMode = mode;
      this.onEdgeLengthModeChange();
    },
    setLabelMode(mode) {
      this.labelMode = mode;
      this.showNodeLabels = mode !== "off";
      this.redrawFromLastData();
    },
    onShowNodeLabelsToggle() {
      this.labelMode = this.showNodeLabels ? (this.labelMode === "off" ? "auto" : this.labelMode) : "off";
      this.redrawFromLastData();
    },
    toggleShowNodeCounts() {
      this.showNodeCounts = !this.showNodeCounts;
      this.redrawFromLastData();
    },
    toggleDirectedArrows() {
      this.showDirectedArrows = !this.showDirectedArrows;
      this.redrawFromLastData();
    },
    closeInspector() {
      this.pinnedInspection = false;
      if (this.inspectedItem?.kind === "node") {
        this.inspectedItem = null;
        this.redrawFromLastData();
      }
    },
    focusInspectedComponent() {
      if (!this.pinnedNode) return;
      this.viewFilterMode = this.viewFilterMode === "component" ? "all" : "component";
      this.redrawFromLastData();
      this.fitView();
    },
    formatNumber,
    setStatus(kind, message) {
      this.statusKind = kind;
      this.statusKey = "";
      this.statusParams = {};
      this.statusMessage = message;
    },
    setStatusKey(kind, key, params = {}) {
      this.statusKind = kind;
      this.statusKey = key;
      this.statusParams = params;
      this.statusMessage = "";
    },
    clearSvg() {
      this._graphBounds = null;
      this._fitScale = null;
      const svg = this.$refs.svg;
      if (!svg) {
        this.graphGroup = null;
        return;
      }
      svg.querySelector(".scale-bar")?.remove();
      svg.querySelector(".svg-legend")?.remove();
      while (svg.firstChild) {
        svg.removeChild(svg.firstChild);
      }
      this.graphGroup = null;
    },
    updateSummary(nodeCount, edgeCount, sampleCount) {
      this.summary.nodes = nodeCount;
      this.summary.edges = edgeCount;
      this.summary.metaFields = this.metadataFields.length;
      this.statsMeta = {
        kind: "mst",
        nodes: nodeCount,
        edges: edgeCount,
        samples: sampleCount || 0,
      };
    },
    onThresholdChange() {
      this.maxWeight = this.edgeWeightThreshold > 0 ? String(this.edgeWeightThreshold) : "";
      this.debouncedRedraw();
    },
    updateLegend(colorMap, nodes, colorField) {
      if (!colorField) {
        this.legendItems = [];
        return;
      }
      const counts = new Map();
      for (const node of nodes) {
        for (const [value, count] of nodeCategoryCounts(node, colorField)) {
          counts.set(value, (counts.get(value) || 0) + count);
        }
      }
      this.legendItems = Array.from(colorMap.entries()).map(([value, color]) => {
        const total = Math.round(counts.get(value) || 0);
        const visible = this.hiddenLegendValues[value] ? 0 : total;
        return {
          value,
          color,
          count: `${visible}/${total}`,
        };
      });
    },
    toggleLegendValue(value) {
      const updated = { ...this.hiddenLegendValues };
      if (updated[value]) {
        delete updated[value];
      } else {
        updated[value] = true;
      }
      this.hiddenLegendValues = updated;
      this.redrawFromLastData();
    },
    showAllLegendValues() {
      this.hiddenLegendValues = {};
      this.redrawFromLastData();
    },
    selectNodesByLegendValue(value) {
      if (!this.currentLayout || !this.colorBy) return;
      const nodes = this.graphSource?.nodes || [];
      let count = 0;
      for (const node of nodes) {
        if (nodeCategoryCounts(node, this.colorBy).some(([k]) => k === value)) {
          count += 1;
        }
      }
      this.nodeSearchActive = true;
      this.nodeSearchQuery = "";
      this.legendSelectValue = value;
      this.redrawFromLastData();
      this.setStatusKey("ok", "status.selectedLegendNodes", {
        count,
        field: this.colorBy,
        value,
      });
    },
    legendItemStyle(item) {
      return legendItemStyle(item, this.hiddenLegendValues);
    },
    _setInteracting(active) {
      const next = Boolean(active);
      if (this._isInteracting === next) return;
      this._isInteracting = next;
      const canvas = this.$refs.canvas;
      if (canvas) {
        canvas.classList.toggle("is-interacting", next);
      }
    },
    _writeTransformImmediate(tx, ty, scale) {
      if (!this.graphGroup) return;
      this.graphGroup.setAttribute(
        "transform",
        `translate(${tx} ${ty}) scale(${scale})`,
      );
      const readout = this.$refs.zoomReadout;
      if (readout) {
        readout.textContent = `${Math.round((Number(scale) || 1) * 100)}%`;
      }
    },
    applyViewTransform() {
      const svg = this.$refs.svg;
      this._cam = {
        scale: Number(this.view.scale) || 1,
        tx: Number(this.view.tx) || 0,
        ty: Number(this.view.ty) || 0,
      };
      if (!this.graphGroup) {
        if (svg) {
          this._drawScaleBar(svg);
        }
        return;
      }
      this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
      if (svg) {
        this._drawScaleBar(svg);
      }
      this._scheduleSemanticZoomLOD();
    },
    _scheduleSemanticZoomLOD() {
      if (this._lodRaf) return;
      this._lodRaf = requestAnimationFrame(() => {
        this._lodRaf = null;
        this._applySemanticZoomLOD();
      });
    },
    _applySemanticZoomLOD() {
      const svg = this.$refs.svg;
      if (!svg || !this.graphGroup) return;
      const scale = Number(this._cam?.scale || this.view.scale) || 1;

      if (this._labelLodItems?.length && this._labelDomEntries?.length) {
        const visibleIds = selectVisibleLabels(
          this._labelLodItems,
          this._labelLodCircles || [],
          scale,
          this.showNodeLabels ? this.labelMode : "off",
        );
        for (let i = 0; i < this._labelDomEntries.length; i += 1) {
          const entry = this._labelDomEntries[i];
          const show = visibleIds.has(entry.idKey);
          if (entry.visible !== show) {
            entry.visible = show;
            entry.el.style.display = show ? "" : "none";
          }
        }
      }

      if (this.showEdgeLabels && this._edgeLabelDomEntries?.length) {
        for (let i = 0; i < this._edgeLabelDomEntries.length; i += 1) {
          const entry = this._edgeLabelDomEntries[i];
          const show = entry.forceShow || entry.gapPx * scale >= 18;
          if (entry.visible !== show) {
            entry.visible = show;
            entry.el.style.display = show ? "" : "none";
          }
        }
      }
    },
    eventClientPoint(event) {
      const nativeEvent = event?.sourceEvent || event;
      if (nativeEvent?.touches?.length) {
        return {
          x: nativeEvent.touches[0].clientX,
          y: nativeEvent.touches[0].clientY,
        };
      }
      if (nativeEvent?.changedTouches?.length) {
        return {
          x: nativeEvent.changedTouches[0].clientX,
          y: nativeEvent.changedTouches[0].clientY,
        };
      }
      if (
        typeof nativeEvent?.clientX !== "number" ||
        typeof nativeEvent?.clientY !== "number"
      ) {
        return null;
      }
      return {
        x: nativeEvent.clientX,
        y: nativeEvent.clientY,
      };
    },
    clientPointToSvg(point, useCachedCtm = false) {
      const svg = this.$refs.svg;
      if (!svg) {
        return null;
      }
      let invMatrix = null;
      const now = performance.now();
      if (useCachedCtm && this._cachedInvCtm && now - this._cachedInvCtmAt < 250) {
        invMatrix = this._cachedInvCtm;
      } else {
        const matrix = svg.getScreenCTM();
        if (!matrix) {
          return null;
        }
        invMatrix = matrix.inverse();
        this._cachedInvCtm = invMatrix;
        this._cachedInvCtmAt = now;
      }
      const svgPoint = svg.createSVGPoint();
      svgPoint.x = point.x;
      svgPoint.y = point.y;
      return svgPoint.matrixTransform(invMatrix);
    },
    clientPointToGraph(point) {
      const svgPoint = this.clientPointToSvg(point, true);
      if (!svgPoint) {
        return null;
      }
      const tx = this._cam?.tx ?? this.view.tx;
      const ty = this._cam?.ty ?? this.view.ty;
      const scale = this._cam?.scale ?? this.view.scale;
      return {
        x: (svgPoint.x - tx) / scale,
        y: (svgPoint.y - ty) / scale,
      };
    },
    fitView() {
      const svg = this.$refs.svg;
      if (!svg) {
        return;
      }
      if (!this.graphGroup) {
        this._fitScale = 1;
        this.view.scale = 1;
        this.view.tx = 0;
        this.view.ty = 0;
        this.applyViewTransform();
        return;
      }
      // Use the drawn node bounds instead of graphGroup.getBBox(): measuring
      // a 600-node MST with hundreds of text labels takes ~6s in Chromium.
      const bounds = this._graphBounds;
      const labelPad = this.showNodeLabels && this.labelMode !== "off"
        ? Math.min(110, Math.max(24, Number(this._graphLabelWidth) || 0))
        : 16;
      const leftPad = this.layoutMode === "tree" ? 36 : labelPad;
      const rightPad = labelPad;
      const topPad = this.layoutMode === "tree" ? 28 : 42;
      const bottomPad = this.layoutMode === "tree" ? 28 : 42;
      const bbox = bounds
        ? {
            x: bounds.minX - leftPad,
            y: bounds.minY - topPad,
            width: bounds.maxX - bounds.minX + leftPad + rightPad,
            height: bounds.maxY - bounds.minY + topPad + bottomPad,
          }
        : this.graphGroup.getBBox();
      if (!bbox.width || !bbox.height) {
        this._fitScale = 1;
        this.view.scale = 1;
        this.view.tx = 0;
        this.view.ty = 0;
        this.applyViewTransform();
        return;
      }
      const vb = svg.viewBox.baseVal;
      const svgW = vb.width || 1400;
      const svgH = vb.height || 900;
      const paddingX = 56;
      const paddingTop = 64;
      const paddingBottom = 56;
      const scaleX = (svgW - 2 * paddingX) / bbox.width;
      const scaleY = (svgH - paddingTop - paddingBottom) / bbox.height;
      const scale = Math.min(scaleX, scaleY, 2.2);
      const cx = bbox.x + bbox.width / 2;
      const cy = bbox.y + bbox.height / 2;
      this._fitScale = scale;
      this.view.scale = scale;
      this.view.tx = svgW / 2 - cx * scale;
      this.view.ty = (svgH + paddingTop - paddingBottom) / 2 - cy * scale;
      this.applyViewTransform();
    },
    _getCachedCanvasRect() {
      const now = performance.now();
      if (this._cachedCanvasRect && now - this._cachedCanvasRectAt < 250) {
        return this._cachedCanvasRect;
      }
      const canvas = this.$refs.canvas;
      const rect = canvas ? canvas.getBoundingClientRect() : null;
      this._cachedCanvasRect = rect;
      this._cachedCanvasRectAt = now;
      return rect;
    },
    showTooltip(node, event) {
      if (this.dragging || this._isInteracting) {
        return;
      }
      const point = this.eventClientPoint(event);
      if (!point) {
        return;
      }
      const hoverKey = `node:${node.id}`;
      let cached = this._hoverTooltipCache;
      if (!cached || cached.key !== hoverKey || cached.nodeRef !== node) {
        const inspection = buildNodeInspection(node);
        cached = {
          key: hoverKey,
          nodeRef: node,
          title: inspection.title,
          lines: inspection.lines,
        };
        this._hoverTooltipCache = cached;
      }

      const canvasRect = this._getCachedCanvasRect();
      const tooltipWidth = 280;
      const tooltipHeight = cached.lines.length * 20 + 40;
      const maxX = canvasRect ? canvasRect.width - tooltipWidth : Infinity;
      const maxY = canvasRect ? canvasRect.height - tooltipHeight : Infinity;
      const x = canvasRect ? point.x - canvasRect.left + 12 : point.x + 12;
      const y = canvasRect ? point.y - canvasRect.top + 12 : point.y + 12;
      this.tooltip = {
        visible: true,
        title: cached.title,
        lines: cached.lines,
        x: Math.max(4, Math.min(x, maxX)),
        y: Math.max(4, Math.min(y, maxY)),
      };
    },
    showEdgeTooltip(edge, event) {
      if (this.dragging || this._isInteracting) {
        return;
      }
      const point = this.eventClientPoint(event);
      if (!point) {
        return;
      }
      const hoverKey = `edge:${edge.source}:${edge.target}:${edge.weight}`;
      let cached = this._hoverTooltipCache;
      if (!cached || cached.key !== hoverKey || cached.edgeRef !== edge) {
        const mismatchLoci = edge.mismatch_loci || [];
        const mismatchCount = Number(edge.mismatch_count ?? mismatchLoci.length);
        const lines = [
          this.t("inspector.lineDistance", { value: edge.weight }),
          this.t("inspector.lineSource", { value: edge.source_label }),
          this.t("inspector.lineTarget", { value: edge.target_label }),
          this.t("inspector.lineMismatchLoci", { value: mismatchCount }),
        ];
        if (mismatchLoci.length) {
          lines.push(this.t("inspector.lineLoci", { value: mismatchLoci.join(", ") }));
        } else if (mismatchCount > 0) {
          lines.push(this.t("inspector.lineLociOmitted"));
        }
        cached = {
          key: hoverKey,
          edgeRef: edge,
          title: `${edge.source_label} ↔ ${edge.target_label}`,
          lines,
        };
        this._hoverTooltipCache = cached;
      }
      const canvasRect = this._getCachedCanvasRect();
      const tooltipWidth = 280;
      const tooltipHeight = cached.lines.length * 20 + 40;
      const maxX = canvasRect ? canvasRect.width - tooltipWidth : Infinity;
      const maxY = canvasRect ? canvasRect.height - tooltipHeight : Infinity;
      const x = canvasRect ? point.x - canvasRect.left + 12 : point.x + 12;
      const y = canvasRect ? point.y - canvasRect.top + 12 : point.y + 12;
      this.tooltip = {
        visible: true,
        title: cached.title,
        lines: cached.lines,
        x: Math.max(4, Math.min(x, maxX)),
        y: Math.max(4, Math.min(y, maxY)),
      };
    },
    hideTooltip() {
      this._hoverTooltipCache = null;
      this.tooltip.visible = false;
    },
    _applyLegendHover() {
      const svg = this.$refs.svg;
      if (!svg) return;
      svg.querySelectorAll(".legend-hover-ring-dynamic").forEach((el) => el.remove());
      const value = this.hoveredLegendValue;
      if (!value || !this.colorBy) return;
      const groups = svg.querySelectorAll(".node, .pie-node");
      for (const g of groups) {
        const legendVals = (g.getAttribute("data-legend-values") || "").split("\u001f");
        const dimmed = g.getAttribute("data-dimmed") === "1";
        if (legendVals.includes(value) && !dimmed) {
          const color = g.getAttribute("data-node-color") || "#2563eb";
          const radius = Number(g.getAttribute("data-radius")) || 8;
          const ring = document.createElementNS("http://www.w3.org/2000/svg", "circle");
          ring.setAttribute("class", "legend-hover-ring-dynamic");
          ring.setAttribute("r", String(radius + 6));
          ring.setAttribute("fill", "none");
          ring.setAttribute("stroke", color);
          ring.setAttribute("stroke-width", "3");
          ring.setAttribute("stroke-opacity", "0.75");
          g.insertBefore(ring, g.firstChild);
        }
      }
    },
    toggleEdgeLabels() {
      // Labels may never have been built (auto-hidden large graphs), so a
      // show/hide pass is not enough: redraw when the flag changes.
      this.redrawFromLastData();
    },
    onColorByChange() {
      this.hiddenLegendValues = {};
      this.legendSelectValue = "";
      this.hoveredLegendValue = null;
      this.redrawFromLastData();
    },
    applySuggestedColor(field) {
      this.colorBy = field;
      this.onColorByChange();
    },
    clearManualRoot() {
      this.manualRootId = null;
      this.redrawFromLastData();
    },
    clearDraggedLayout() {
      if (Object.keys(this.nodePositionOverrides).length > 0 && !confirm(this.t("studio.resetDragConfirm"))) return;
      this.nodePositionOverrides = {};
      this.redrawFromLastData();
    },
    toggleNodeCollapse(nodeId) {
      const newCollapsed = { ...this.collapsedNodes };
      const key = String(nodeId);
      if (newCollapsed[key]) {
        delete newCollapsed[key];
      } else {
        newCollapsed[key] = true;
      }
      this.collapsedNodes = newCollapsed;
      this.redrawFromLastData();
    },
    expandAllNodes() {
      this.collapsedNodes = {};
      this.collapseThreshold = 0;
      this.redrawFromLastData();
    },
    collapseAllLeaves() {
      const graph = this.currentCollapseSourceGraph || this.currentRenderedGraph;
      if (!graph || !this.currentLayout?.parent) {
        return;
      }
      const childMap = new Map();
      for (const [nodeId, parentId] of this.currentLayout.parent.entries()) {
        if (parentId === undefined || parentId === -1) {
          continue;
        }
        if (!childMap.has(parentId)) {
          childMap.set(parentId, []);
        }
        childMap.get(parentId).push(nodeId);
      }
      const collapsed = {};
      for (const node of graph.nodes) {
        const childIds = childMap.get(node.id) || [];
        if (!childIds.length) {
          continue;
        }
        const hasGrandchild = childIds.some((childId) => (childMap.get(childId) || []).length > 0);
        if (!hasGrandchild) {
          collapsed[String(node.id)] = true;
        }
      }
      this.collapsedNodes = collapsed;
      this.redrawFromLastData();
    },
    hideNode(nodeId) {
      this.hiddenNodeIds = {
        ...this.hiddenNodeIds,
        [String(nodeId)]: true,
      };
      this.redrawFromLastData();
    },
    showAllHiddenNodes() {
      this.hiddenNodeIds = {};
      this.redrawFromLastData();
    },
    openNodeColorPicker(nodeId, currentColor) {
      this.nodeColorPickerTarget = nodeId;
      this.nodeColorPickerValue = currentColor || "#2563eb";
      this.$nextTick(() => {
        const picker = this.$refs.nodeColorPicker;
        if (picker) picker.click();
      });
    },
    applyCustomNodeColor(color) {
      if (this.nodeColorPickerTarget == null) return;
      this.customNodeColors = {
        ...this.customNodeColors,
        [String(this.nodeColorPickerTarget)]: color,
      };
      this.redrawFromLastData();
    },
    resetNodeColor(nodeId) {
      const next = { ...this.customNodeColors };
      delete next[String(nodeId)];
      this.customNodeColors = next;
      this.redrawFromLastData();
    },
    resetAllNodeColors() {
      this.customNodeColors = {};
      this.redrawFromLastData();
    },
    selectGraphNode(node) {
      // Single click inspects/pins the floating Inspector Card; re-rooting
      // the tree is an explicit action so the layout never jumps underneath.
      const members = Array.isArray(node.members) ? node.members : [];
      const row = {
        id: node.id,
        label: node.label,
        sample_id: members[0] || node.label,
        member_count: node.member_count || 1,
        members: members.length ? members : [node.label],
        cluster_id: node.cluster_id,
        meta: node.meta || {},
      };
      this.inspectedItem = buildNodeInspection(row);
      this.pinnedInspection = true;
      this.focusSelectedTableRow();
      this.redrawFromLastData();
    },
    setManualRoot(nodeId) {
      this.manualRootId = nodeId;
      this.redrawFromLastData();
    },
    selectTableRow(row) {
      this.inspectedItem = buildNodeInspection(row);
      this.pinnedInspection = true;
      const next = nextCompareSelection(
        this.compareLeftLabel,
        this.compareRightLabel,
        row.sample_id,
      );
      this.compareLeftLabel = next.left;
      this.compareRightLabel = next.right;
      this.focusSelectedTableRow();
      this.redrawFromLastData();
    },
    selectClusterFilter(clusterId) {
      this.clusterFilter = String(clusterId);
      this.redrawFromLastData();
    },
    focusSelectedTableRow() {
      this.$nextTick(() => {
        const panel = this.$refs.tablePanel;
        if (!panel) {
          return;
        }
        const selectedRow = panel.querySelector("tbody tr.selected");
        if (selectedRow) {
          selectedRow.scrollIntoView({ block: "nearest" });
        }
      });
    },
    toggleTableSort(sortKey) {
      if (this.tableSortKey === sortKey) {
        this.tableSortDirection = this.tableSortDirection === "asc" ? "desc" : "asc";
        return;
      }
      this.tableSortKey = sortKey;
      this.tableSortDirection = "asc";
    },
    tableCellValue(row, key) {
      return valueForColumn(row, key) || "-";
    },
    profileSummaryFor(row) {
      return summarizeProfileKey(row?.profile_key || "");
    },
    tableCellTooltip(row, key) {
      if (key === "profile_key") {
        const s = this.profileSummaryFor(row);
        if (!s.total) return "-";
        return this.t("studio.profilePillTooltip", {
          called: s.called,
          total: s.total,
          pct: s.completenessPct,
        });
      }
      return String(this.tableCellValue(row, key));
    },
    openSampleProfile(row) {
      if (!row) return;
      this.profileDrawerRow = row;
    },
    closeSampleProfile() {
      this.profileDrawerRow = null;
    },
    openInspectedNodeProfile() {
      const nodeId = this.selectedTableNodeId;
      if (nodeId == null) return;
      const row = this.tableRows.find((r) => r.id === nodeId);
      if (row) {
        this.openSampleProfile(row);
      }
    },
    toggleTableColumn(key) {
      if (key === "sample_id") return;
      const next = { ...this.tableHiddenColumns };
      if (next[key]) {
        delete next[key];
      } else {
        next[key] = true;
      }
      this.tableHiddenColumns = next;
    },
    resetTableColumns() {
      this.tableHiddenColumns = {};
    },
    selectSampleForDiffFromDrawer(sampleId) {
      if (!sampleId) return;
      const next = nextCompareSelection(
        this.compareLeftLabel,
        this.compareRightLabel,
        sampleId,
      );
      this.compareLeftLabel = next.left;
      this.compareRightLabel = next.right;
      this.profileDrawerRow = null;
      this.tableExpandedModalOpen = false;
      this.sidebarCollapsed = false;
      this.sidebarTab = "samples";
      this.samplesSubTab = "inspect";
    },
    applySessionPayload(payload) {
      this.stopTimeline();
      if (this._pendingNodeClick) {
        window.clearTimeout(this._pendingNodeClick);
        this._pendingNodeClick = null;
      }
      this._abortPendingAnalysisRequests();
      this._suppressUrlSync = true;
      try {
        const restored = parseSessionState(payload);
        restored.analysisView = resolveRestoredView(restored.analysisView, restored);
        Object.assign(this, restored);
        this.buildError = "";
        this.buildJob = createJobState();
        this.locusDiffJob = createJobState();
        this.pairDetailJob = createJobState();
        this.pairDetail = null;
        this.pairDetailOpen = false;
        this.alleleFastaText = "";
        this.alleleFastaFileName = "";
        this.isDemoAlleleFasta = false;
        this.multiSelectedNodeIds = [];
        this.inspectedItem = null;
        this.pinnedInspection = false;
        this.legendSelectValue = "";
        this.nodeColorPickerTarget = null;
        this.compareResultsSummary = null;
        this.compareResultRows = [];
        this.compareStatusFilter = "";
        this.heatmapLocusQuery = "";
        this.hiddenNonTreeEdges = 0;
        this.edgeWeightMax = 0;
        this.legendItems = [];
        this.hasFittedCamera = false;
        this._fitScale = null;
        this._datasetRevision = (this._datasetRevision || 0) + 1;
        const baseSig = this._currentBuildSignature("heatmap");
        const fullSig = this._currentBuildSignature("mst");
        this._graphInputKey = Array.isArray(this.graphData?.nodes) ? fullSig : "";
        this._graphBaseInputKey = Array.isArray(this.graphData?.nodes) ? baseSig : "";
        this._matrixInputKey = this.distanceMatrix.length ? fullSig : "";
        this._matrixBaseInputKey = this.distanceMatrix.length ? baseSig : "";
        this._heatmapInputKey = this.heatmapLoci.length ? baseSig : "";
        this.summary = { nodes: "-", edges: "-", metaFields: "-" };
        this.statsMeta = null;
        if (Array.isArray(this.graphData?.nodes) && this.graphData.nodes.length) {
          this.updateSummary(
            this.graphData.nodes.length,
            (this.graphData.edges || []).length,
            this.graphData.sample_count || this.graphData.nodes.length,
          );
        } else if (this.distanceMatrix.length > 0) {
          this.updateSummary(this.matrixLabels.length, "-", this.matrixLabels.length);
          this.statsMeta = { kind: "matrix", size: this.matrixLabels.length };
        } else if (this.heatmapLoci.length > 0) {
          this.updateSummary(this.heatmapLabels.length, "-", this.heatmapLabels.length);
          this.statsMeta = {
            kind: "heatmap",
            samples: this.heatmapLabels.length,
            loci: this.heatmapLoci.length,
          };
        }
        // Restored sessions carry the full inputs; keep multi-megabyte text out
        // of the textareas (see the note on tsvFromFile).
        this.tsvFromFile = this.tsvText.length > 50_000;
        this.tsvFileName = this.tsvFromFile ? this.t("studio.savedSessionSource") : "";
        this.metadataFromFile = this.metadataText.length > 50_000;
        this.metadataFileName = this.metadataFromFile ? this.t("studio.savedSessionSource") : "";
        this.nodeSearchActive = Boolean(this.nodeSearchQuery.trim());
        this.hoveredLegendValue = null;
        if (this.edgeLengthModeAuto && this.graphSource) {
          this.edgeLengthMode = this._autoEdgeLengthMode(this.graphSource);
        }
        if (this.theme && this.theme !== "auto") {
          document.documentElement.setAttribute("data-theme", this.theme);
        } else {
          document.documentElement.removeAttribute("data-theme");
        }
        if (restored.locale === "zh" || restored.locale === "en") {
          this.setLocale(restored.locale);
        }
      } finally {
        this._suppressUrlSync = false;
      }
      this.syncViewStateToUrl();
      if (this.lastData) {
        this.$nextTick(() => {
          this.redrawFromLastData();
          if (this.analysisView === "graph") {
            this.$nextTick(() => this.fitView());
          }
        });
      } else {
        this.clearSvg();
      }
    },
    _drawScaleBar(svg) {
      svg?.querySelector(".scale-bar")?.remove();
      if (!svg || !this.graphGroup) {
        return;
      }

      const viewScale = Number(this.view.scale) || 1;
      const minBarPx = 40;
      const maxBarPx = 150;
      const targetBarPx = 100;
      const candidates = [];

      for (let exponent = 0; exponent <= 6; exponent += 1) {
        const base = 10 ** exponent;
        candidates.push(base, 2 * base, 5 * base);
      }

      // Never label the ruler with a weight the data does not contain:
      // at strong zoom-out the rendered lengths of huge candidates happen
      // to land in the pixel range (e.g. "1000000 alleles" on a cgMLST
      // tree whose longest edge is ~600).
      const dataMax = Number(this.edgeWeightMax) || 0;
      const pool = dataMax
        ? candidates.filter((value) => value <= dataMax)
        : candidates;
      const allowed = pool.length ? pool : [Math.max(1, dataMax)];

      let barWeight = allowed[0];
      let bestInRange = null;
      let bestFallback = null;

      for (const value of allowed) {
        const renderedLength = this._edgeUnitFor && Number(this._edgeUnitPx) > 0
          ? this._edgeUnitFor(value) * Number(this._edgeUnitPx) * viewScale
          : edgeLength(value, this.edgeLengthMode, this.edgeLengthScale) * viewScale;
        const candidate = {
          value,
          renderedLength,
          distanceToTarget: Math.abs(renderedLength - targetBarPx),
        };
        if (renderedLength >= minBarPx && renderedLength <= maxBarPx) {
          if (!bestInRange || candidate.distanceToTarget < bestInRange.distanceToTarget) {
            bestInRange = candidate;
          }
          continue;
        }
        if (!bestFallback || candidate.distanceToTarget < bestFallback.distanceToTarget) {
          bestFallback = candidate;
        }
      }

      if (bestInRange) {
        barWeight = bestInRange.value;
      } else if (bestFallback) {
        barWeight = bestFallback.value;
      }

      const unitFor = this._edgeUnitFor;
      const unitPx = Number(this._edgeUnitPx) || 0;
      const barLen = unitFor && unitPx > 0
        ? unitFor(barWeight) * unitPx * viewScale
        : edgeLength(barWeight, this.edgeLengthMode, this.edgeLengthScale) * viewScale;
      if (barLen < 12) {
        return;  // too small to read; omit instead of drawing a fake ruler
      }
      const vb = svg.viewBox.baseVal;
      const svgH = vb.height || 900;
      const x = 30;
      const y = svgH - 30;
      const ns = "http://www.w3.org/2000/svg";

      const g = document.createElementNS(ns, "g");
      g.setAttribute("class", "scale-bar");
      g.setAttribute("transform", `translate(${x}, ${y})`);

      const bg = document.createElementNS(ns, "rect");
      bg.setAttribute("x", "-8");
      bg.setAttribute("y", "-22");
      bg.setAttribute("width", String(barLen + 16));
      bg.setAttribute("height", "30");
      bg.setAttribute("rx", "6");
      const gtheme = this.graphTheme();
      bg.setAttribute("fill", gtheme.scaleBg);
      bg.setAttribute("stroke", gtheme.scaleStroke);
      bg.setAttribute("stroke-width", "0.8");
      g.appendChild(bg);

      const line = document.createElementNS(ns, "line");
      line.setAttribute("x1", "0");
      line.setAttribute("y1", "0");
      line.setAttribute("x2", String(barLen));
      line.setAttribute("y2", "0");
      line.setAttribute("stroke", gtheme.edgeLabel);
      line.setAttribute("stroke-width", "2");
      g.appendChild(line);

      const leftTick = document.createElementNS(ns, "line");
      leftTick.setAttribute("x1", "0");
      leftTick.setAttribute("y1", "-5");
      leftTick.setAttribute("x2", "0");
      leftTick.setAttribute("y2", "5");
      leftTick.setAttribute("stroke", gtheme.edgeLabel);
      leftTick.setAttribute("stroke-width", "2");
      g.appendChild(leftTick);

      const rightTick = document.createElementNS(ns, "line");
      rightTick.setAttribute("x1", String(barLen));
      rightTick.setAttribute("y1", "-5");
      rightTick.setAttribute("x2", String(barLen));
      rightTick.setAttribute("y2", "5");
      rightTick.setAttribute("stroke", gtheme.edgeLabel);
      rightTick.setAttribute("stroke-width", "2");
      g.appendChild(rightTick);

      const text = document.createElementNS(ns, "text");
      const modeSuffix =
        this.edgeLengthMode === "log"
          ? this.t("hud.scaleBarModeLog")
          : this.edgeLengthMode === "sqrt"
            ? this.t("hud.scaleBarModeSqrt")
            : "";
      const baseStr =
        barWeight === 1
          ? this.t("hud.scaleBarOneAllele")
          : this.t("hud.scaleBarAlleles", { n: barWeight });
      const labelStr = `${baseStr}${modeSuffix}`;
      const cjkCount = (labelStr.match(/[\u4e00-\u9fff]/g) || []).length;
      const estTextW = cjkCount * 11.5 + (labelStr.length - cjkCount) * 6.8;
      const bgWidth = Math.max(barLen + 20, estTextW + 20);
      bg.setAttribute("width", String(bgWidth));
      text.setAttribute("x", String(Math.max(barLen / 2, (bgWidth - 16) / 2)));
      text.setAttribute("y", "-7");
      text.setAttribute("text-anchor", "middle");
      text.setAttribute("font-size", "11");
      text.setAttribute("fill", gtheme.edgeLabel);
      text.setAttribute("font-family", '"IBM Plex Sans", sans-serif');
      text.setAttribute("font-weight", "600");
      text.textContent = labelStr;
      g.appendChild(text);

      svg.appendChild(g);
    },
    _buildShapeLegendItems() {
      if (!this.shapeBy) return [];
      const nodes = this.currentCollapseSourceGraph?.nodes || this.graphSource?.nodes || [];
      const counts = new Map();
      for (const node of nodes) {
        const raw = node.meta?.[this.shapeBy];
        if (raw === undefined || raw === null) continue;
        const val = String(raw).trim();
        if (!val) continue;
        counts.set(val, (counts.get(val) || 0) + Math.max(1, Number(node.member_count || 1)));
      }
      return Array.from(counts.entries())
        .sort((a, b) => (b[1] !== a[1] ? b[1] - a[1] : a[0].localeCompare(b[0])))
        .map(([value, count]) => ({
          value,
          count: Math.round(count),
          shapeIndex: this.shapeIndexFor(value),
        }));
    },
    _drawSvgLegend(svg) {
      svg?.querySelector(".svg-legend")?.remove();
      if (!svg || !this.graphGroup || !this.showSvgLegend) {
        return;
      }
      const vb = svg.viewBox?.baseVal;
      const svgW = (vb && vb.width) || 1400;
      const svgH = (vb && vb.height) || 900;
      const colorTitle =
        this.colorBy === "cluster_id" ? this.t("studio.colorCluster") : this.colorBy;
      const layout = computeSvgLegendLayout({
        colorBy: this.colorBy,
        colorTitle,
        legendItems: this.legendItems,
        hiddenLegendValues: this.hiddenLegendValues,
        shapeBy: this.shapeBy,
        shapeItems: this._buildShapeLegendItems(),
        svgWidth: svgW,
        svgHeight: svgH,
        position: this.svgLegendPos,
        moreLabelFn: (count) => this.t("legend.more", { count }),
      });
      if (!layout) {
        return;
      }
      const g = appendSvgLegendElement(svg, layout, {
        theme: this.graphTheme(),
        dragHint: this.t("legend.dragHint"),
      });
      g.addEventListener("dblclick", (event) => {
        event.stopPropagation();
        this.svgLegendPos = null;
        this._drawSvgLegend(svg);
      });
      g.addEventListener("mousedown", (event) => {
        if (event.button !== 0) return;
        event.stopPropagation();
        event.preventDefault();
        const rect = svg.getBoundingClientRect();
        if (!rect.width || !rect.height) return;
        const scaleX = svgW / rect.width;
        const scaleY = svgH / rect.height;
        const startClientX = event.clientX;
        const startClientY = event.clientY;
        const startX = layout.x;
        const startY = layout.y;
        const maxX = Math.max(8, svgW - layout.width - 8);
        const maxY = Math.max(8, svgH - layout.height - 8);
        g.classList.add("is-dragging");
        const onMove = (moveEvent) => {
          const nextX = Math.max(8, Math.min(maxX, Math.round(startX + (moveEvent.clientX - startClientX) * scaleX)));
          const nextY = Math.max(8, Math.min(maxY, Math.round(startY + (moveEvent.clientY - startClientY) * scaleY)));
          this.svgLegendPos = { x: nextX, y: nextY };
          g.setAttribute("transform", `translate(${nextX}, ${nextY})`);
        };
        const onUp = () => {
          g.classList.remove("is-dragging");
          window.removeEventListener("mousemove", onMove);
          window.removeEventListener("mouseup", onUp);
        };
        window.addEventListener("mousemove", onMove);
        window.addEventListener("mouseup", onUp);
      });
    },
    _getNodePosition(nodeId) {
      if (this.nodePositionOverrides[nodeId]) {
        return this.nodePositionOverrides[nodeId];
      }
      if (!this.currentLayout?.positions) {
        return null;
      }
      return this.currentLayout.positions.get(nodeId) || null;
    },
    applyOverlapRelief(nodes, edges, positions) {
      if (!this.overlapRelief || nodes.length <= 2) {
        return positions;
      }
      const simNodes = nodes
        .map((node) => {
          const point = positions.get(node.id);
          if (!point) {
            return null;
          }
          return {
            id: node.id,
            x: point[0],
            y: point[1],
            baseX: point[0],
            baseY: point[1],
            radius:
              nodeRadius(node, this.scaleNodeSize) *
              this.nodeScale *
              this._autoNodeScale,
          };
        })
        .filter(Boolean);
      const simNodeById = new Map(simNodes.map((node) => [node.id, node]));
      const simLinks = edges
        .filter((edge) => simNodeById.has(edge.source) && simNodeById.has(edge.target))
        .map((edge) => ({ source: edge.source, target: edge.target, weight: edge.weight }));

      const simulation = d3
        .forceSimulation(simNodes)
        .force(
          "x",
          d3
            .forceX((node) => node.baseX)
            .strength(0.18),
        )
        .force(
          "y",
          d3
            .forceY((node) => node.baseY)
            .strength(0.18),
        )
        .force(
          "link",
          d3
            .forceLink(simLinks)
            .id((node) => node.id)
            .distance((edge) => edgeLength(edge.weight, this.edgeLengthMode, this.edgeLengthScale) * 0.6)
            .strength(0.08),
        )
        .force(
          "collide",
          d3.forceCollide((node) => node.radius + 8).iterations(2),
        )
        .stop();

      const tickCount = Math.min(120, Math.max(30, nodes.length));
      for (let index = 0; index < tickCount; index += 1) {
        simulation.tick();
      }
      simulation.stop();

      const relaxed = new Map(positions);
      simNodes.forEach((node) => {
        if (!(node.id in this.nodePositionOverrides)) {
          relaxed.set(node.id, [node.x, node.y]);
        }
      });
      return relaxed;
    },
    computePositions(
      nodes,
      edges,
      layoutMode,
      rootId,
      cacheSlot = "default",
      cacheExtraKey = "",
    ) {
      const baseKey = [
        layoutMode,
        rootId ?? "",
        this.manualRootId ?? "",
        this.longBranchMode,
        this.longBranchThreshold,
        this.edgeLengthMode,
        this.edgeLengthScale,
        this.scaleNodeSize ? 1 : 0,
        this.nodeScale,
        this._autoNodeScale,
        this.overlapRelief ? 1 : 0,
      ].join("|");
      if (!this._baseLayoutCache) {
        this._baseLayoutCache = {};
      }
      const cached = this._baseLayoutCache[cacheSlot];
      let baseEntry = null;
      if (cached && cached.baseKey === baseKey) {
        const sameGraph = cacheExtraKey
          ? cached.extraKey === cacheExtraKey &&
            cached.nNodes === nodes.length &&
            cached.nEdges === edges.length
          : cached.nodesRef === nodes && cached.edgesRef === edges;
        if (sameGraph) {
          baseEntry = cached;
          this._edgeUnitFor = cached.edgeUnitFor;
          this._edgeUnitPx = cached.edgeUnitPx;
        }
      }
      if (!baseEntry) {
        const result = this._computeBasePositions(nodes, edges, layoutMode, rootId);
        baseEntry = {
          baseKey,
          extraKey: cacheExtraKey,
          nodesRef: nodes,
          edgesRef: edges,
          nNodes: nodes.length,
          nEdges: edges.length,
          result,
          edgeUnitFor: this._edgeUnitFor,
          edgeUnitPx: this._edgeUnitPx,
        };
        this._baseLayoutCache[cacheSlot] = baseEntry;
      }

      const overrides = this.nodePositionOverrides || {};
      const overrideEntries = Object.entries(overrides);
      if (!overrideEntries.length) {
        return baseEntry.result;
      }
      const positions = new Map(baseEntry.result.positions);
      for (const [nodeId, point] of overrideEntries) {
        const numId = Number(nodeId);
        if (positions.has(numId)) {
          positions.set(numId, point);
        }
      }
      return {
        ...baseEntry.result,
        positions:
          layoutMode === "radial" && this.overlapRelief
            ? this.applyOverlapRelief(nodes, edges, positions)
            : positions,
      };
    },
    _computeBasePositions(nodes, edges, layoutMode, rootId) {
      const nodeById = new Map(nodes.map((node) => [node.id, node]));
      const adjacency = new Map(nodes.map((node) => [node.id, []]));
      for (const edge of edges) {
        adjacency.get(edge.source)?.push({ id: edge.target, weight: edge.weight });
        adjacency.get(edge.target)?.push({ id: edge.source, weight: edge.weight });
      }

      const fallbackRoot = [...nodes].sort((left, right) => {
        const leftCount = Number(left.member_count || 1);
        const rightCount = Number(right.member_count || 1);
        if (rightCount !== leftCount) {
          return rightCount - leftCount;
        }
        return String(left.label).localeCompare(String(right.label));
      })[0]?.id;
      const requestedRoot = nodeById.has(this.manualRootId) ? this.manualRootId : rootId;
      const effectiveRoot = nodeById.has(requestedRoot) ? requestedRoot : fallbackRoot;

      const parent = new Map();
      const depth = new Map();
      const hop = new Map();
      const componentByNode = new Map();
      const children = new Map(nodes.map((node) => [node.id, []]));
      const componentRoots = [];
      const sortNeighbors = (left, right) => {
        const leftNode = nodeById.get(left.id);
        const rightNode = nodeById.get(right.id);
        const leftCount = Number(leftNode?.member_count || 1);
        const rightCount = Number(rightNode?.member_count || 1);
        if (rightCount !== leftCount) {
          return rightCount - leftCount;
        }
        if (left.weight !== right.weight) {
          return left.weight - right.weight;
        }
        return String(leftNode?.label || "").localeCompare(String(rightNode?.label || ""));
      };

      // Branch units: one global, monotonic mapping from allele distance to
      // drawn length. When longBranchMode === "shorten", excess weight beyond
      // longBranchThreshold is smoothly compressed so outlier clades pull in.
      const effWeight = (weight) =>
        effectiveBranchWeight(weight, this.longBranchMode, this.longBranchThreshold);
      const maxLink = Math.max(
        1,
        ...edges.map((edge) => effWeight(edge.weight)),
      );
      const unitFor = (weight) =>
        grapetreeGap(effWeight(weight), maxLink, this.edgeLengthMode, 1);
      // Branch-length scale slider: ratios in data units (fitView then
      // normalises the drawing, so this changes branches relative to nodes).
      const layoutScale = Math.max(0.2, Number(this.edgeLengthScale) / 50);
      this._edgeUnitFor = unitFor;

      const nodeRadiusById = new Map(
        nodes.map((node) => [
          node.id,
          nodeRadius(node, this.scaleNodeSize) *
            this.nodeScale *
            this._autoNodeScale,
        ]),
      );

      const linkWeightByChild = new Map();
      const visit = (startId, componentIndex) => {
        componentRoots.push(startId);
        const queue = [startId];
        parent.set(startId, -1);
        depth.set(startId, 0);
        hop.set(startId, 0);
        componentByNode.set(startId, componentIndex);
        while (queue.length) {
          const current = queue.shift();
          const neighbors = [...(adjacency.get(current) || [])].sort(sortNeighbors);
          for (const next of neighbors) {
            if (parent.has(next.id)) {
              continue;
            }
            parent.set(next.id, current);
            linkWeightByChild.set(next.id, Number(next.weight) || 0);
            depth.set(
              next.id,
              (depth.get(current) || 0) + unitFor(next.weight),
            );
            hop.set(next.id, (hop.get(current) || 0) + 1);
            componentByNode.set(next.id, componentIndex);
            children.get(current)?.push(next.id);
            queue.push(next.id);
          }
        }
      };

      if (effectiveRoot !== undefined) {
        visit(effectiveRoot, 0);
      }
      let componentIndex = componentRoots.length;
      for (const node of nodes) {
        if (!parent.has(node.id)) {
          visit(node.id, componentIndex);
          componentIndex += 1;
        }
      }

      const buildHierarchyNode = (rootId) => {
        const root = {
          id: rootId,
          label: nodeById.get(rootId)?.label || String(rootId),
          nodeRef: nodeById.get(rootId),
          children: [],
        };
        const pending = [root];
        while (pending.length > 0) {
          const current = pending.pop();
          for (const childId of children.get(current.id) || []) {
            const child = {
              id: childId,
              label: nodeById.get(childId)?.label || String(childId),
              nodeRef: nodeById.get(childId),
              children: [],
            };
            current.children.push(child);
            pending.push(child);
          }
        }
        return root;
      };

      const syntheticRoot = {
        id: "__root__",
        label: "__root__",
        children: componentRoots.map((nodeId) => buildHierarchyNode(nodeId)),
      };

      const hierarchy = d3.hierarchy(syntheticRoot);
      const separation = (left, right) => {
        const leftCount = Number(left.data.nodeRef?.member_count || 1);
        const rightCount = Number(right.data.nodeRef?.member_count || 1);
        const base = left.parent === right.parent ? 1 : 1.35;
        return base + Math.max(leftCount, rightCount) * 0.03;
      };

      const positions = new Map();
      if (layoutMode === "tree") {
        // Compact adaptive row pitch keeps medium trees readable near 1.0x
        // zoom instead of forcing fitView() down to microscopic text.
        const rowPitch = Math.max(24, Math.min(34, 720 / Math.max(nodes.length, 10)));
        d3.tree().nodeSize([rowPitch, 1]).separation(separation)(hierarchy);
        const descendants = hierarchy.descendants().filter((node) => node.data.id !== "__root__");
        const maxWeightedDepth = Math.max(
          ...descendants.map((node) => depth.get(node.data.id) || 0),
          1,
        );
        const rowYs = descendants.map((node) => node.x);
        const rowSpan = Math.max(...rowYs, 0) - Math.min(...rowYs, 0);
        const maxTreeWidth =
          Math.max(420, Math.min(920, Math.max(rowSpan * 0.92, 480))) * layoutScale;
        const unitPx = maxTreeWidth / maxWeightedDepth;
        // Guarantee even zero-weight duplicate leaves get a tiny readable stub
        // past their parent's circle radius.
        const treeX = new Map();
        const queueX = [...componentRoots];
        for (const rootItemId of componentRoots) {
          treeX.set(rootItemId, 0);
        }
        while (queueX.length > 0) {
          const currentId = queueX.shift();
          const curX = treeX.get(currentId) || 0;
          const parentR = nodeRadiusById.get(currentId) || 10;
          for (const childId of children.get(currentId) || []) {
            const w = linkWeightByChild.get(childId) || 0;
            const childR = nodeRadiusById.get(childId) || 8;
            const stepPx = w > 0
              ? Math.max(parentR + childR + 10, unitFor(w) * unitPx)
              : parentR + childR + 10;
            treeX.set(childId, curX + stepPx);
            queueX.push(childId);
          }
        }
        this._edgeUnitPx = unitPx;
        const minX = Math.min(...rowYs, 0);
        descendants.forEach((node) => {
          positions.set(node.data.id, [
            treeX.get(node.data.id) || 0,
            node.x - minX + 48,
          ]);
        });
        return {
          positions,
          rootId: effectiveRoot,
          parent,
          depth,
          children,
          componentByNode,
          componentCount: componentRoots.length,
        };
      }

      if (layoutMode === "grapetree") {
        // Strictly planar convex-cone GrapeTree layout (zero crossings
        // guaranteed for all spanning trees and forests, O(N) runtime).
        const gapScale = Math.max(0.2, Number(this.edgeLengthScale) / 50);
        const gapOf = (weight) => unitFor(weight) * gapScale;
        const graphPositions = computeGrapeTreePositions({
          componentRoots,
          children,
          linkWeightByChild,
          gapOf,
          nodeRadiusById,
        });

        this._edgeUnitFor = gapOf;
        this._edgeUnitPx = 1;
        return {
          positions: graphPositions,
          rootId: effectiveRoot,
          parent,
          depth,
          children,
          componentByNode,
          componentCount: componentRoots.length,
        };
      }

      // Radial layout derived from the tidy tree:
      // 1) Fix 2π wrap-around ray collision by adding a full leaf step to spanX.
      // 2) Enforce per-hop minimum radial clearance (parentR + childR + 16)
      //    so 1-allele outbreak bursts form a crisp outer ring around the hub.
      const radialRowPitch = 44;
      d3.tree().nodeSize([radialRowPitch, 1]).separation(separation)(hierarchy);
      const radialDescendants = hierarchy
        .descendants()
        .filter((node) => node.data.id !== "__root__");
      const radialMaxDepth = Math.max(
        ...radialDescendants.map((node) => depth.get(node.data.id) || 0),
        1,
      );
      const radialComponentCount = componentRoots.length;
      const radialUnitPx =
        (LAYOUT_MAX_RADIUS * layoutScale) / radialMaxDepth;
      this._edgeUnitPx = radialUnitPx;

      const radialNodeRadius = new Map();
      const radQueue = [...componentRoots];
      for (const rootItemId of componentRoots) {
        radialNodeRadius.set(rootItemId, 0);
      }
      while (radQueue.length > 0) {
        const currentId = radQueue.shift();
        const curRad = radialNodeRadius.get(currentId) || 0;
        const parentR = nodeRadiusById.get(currentId) || 10;
        const kidsOfCurrent = children.get(currentId) || [];
        const hubSpreadFloor =
          curRad === 0 && kidsOfCurrent.length >= 6
            ? Math.min(115, 22 + kidsOfCurrent.length * 6.5)
            : 0;
        for (const childId of kidsOfCurrent) {
          const w = linkWeightByChild.get(childId) || 0;
          const childR = nodeRadiusById.get(childId) || 8;
          const proportionalStep = unitFor(w) * radialUnitPx;
          const minClearStep = Math.max(parentR + childR + 18, hubSpreadFloor);
          radialNodeRadius.set(childId, curRad + Math.max(proportionalStep, minClearStep));
          radQueue.push(childId);
        }
      }
      const maxComputedRadial = Math.max(
        LAYOUT_MAX_RADIUS * layoutScale,
        ...radialNodeRadius.values(),
      );
      const radialComponentSpacing = maxComputedRadial * 2.3 + 120;
      const radialOffset = (componentIndex) =>
        radialComponentCount > 1
          ? (componentIndex - (radialComponentCount - 1) / 2) *
            radialComponentSpacing
          : 0;
      const radialXs = radialDescendants.map((node) => node.x);
      const radialMinX = Math.min(...radialXs);
      const radialMaxX = Math.max(...radialXs);
      const radialLeaves = radialDescendants.filter((node) => !node.children?.length);
      const leafStep =
        radialLeaves.length > 1
          ? Math.max(radialRowPitch * 0.75, (radialMaxX - radialMinX) / (radialLeaves.length - 1))
          : radialRowPitch;
      // Add a full leaf step so the last subtree stays cleanly separated from
      // the first subtree across the 12-o'clock wrap-around angle.
      const radialSpanX = Math.max(1, radialMaxX - radialMinX + leafStep * 1.15);
      const radialPositions = new Map();
      radialDescendants.forEach((node) => {
        const id = node.data.id;
        const angle =
          ((node.x - radialMinX) / radialSpanX) * 2 * Math.PI - Math.PI / 2;
        const radius = radialNodeRadius.get(id) || 0;
        const component = componentByNode.get(id) || 0;
        radialPositions.set(id, [
          LAYOUT_CENTER_X + radialOffset(component) + radius * Math.cos(angle),
          LAYOUT_CENTER_Y + radius * Math.sin(angle),
        ]);
      });
      const componentByNodeRadial = componentByNode;
      const componentCountRadial = componentRoots.length;
      return {
        positions: this.overlapRelief
          ? this.applyOverlapRelief(nodes, edges, radialPositions)
          : radialPositions,
        rootId: effectiveRoot,
        parent,
        depth,
        children,
        radialComponentSpacing,
        componentByNode: componentByNodeRadial,
        componentCount: componentCountRadial,
      };
    },
    filterRenderedGraph(nodes, edges, layoutData) {
      if (!this.inspectedItem?.nodeId || this.viewFilterMode === "all") {
        return { nodes, edges };
      }
      if (this.viewFilterMode === "component") {
        const componentId = layoutData.componentByNode.get(this.inspectedItem.nodeId);
        const visibleNodeIds = new Set(
          nodes
            .filter((node) => layoutData.componentByNode.get(node.id) === componentId)
            .map((node) => node.id),
        );
        return {
          nodes: nodes.filter((node) => visibleNodeIds.has(node.id)),
          edges: edges.filter(
            (edge) => visibleNodeIds.has(edge.source) && visibleNodeIds.has(edge.target),
          ),
        };
      }
      if (this.viewFilterMode === "path") {
        const visibleNodeIds = highlightedPathNodes(this.inspectedItem.nodeId, layoutData.parent);
        const visibleEdgeKeys = highlightedPathEdges(this.inspectedItem.nodeId, layoutData.parent, edgeKey);
        return {
          nodes: nodes.filter((node) => visibleNodeIds.has(node.id)),
          edges: edges.filter((edge) => visibleEdgeKeys.has(edge.edgeKey)),
        };
      }
      return { nodes, edges };
    },
    refreshInspectionSummary(layoutData) {
      const lines = [];
      lines.push(this.t("inspector.lineRootId", { value: layoutData.rootId ?? "-" }));
      lines.push(this.t("inspector.lineComponents", { value: layoutData.componentCount }));
      lines.push(this.t("inspector.lineViewFilter", { value: this.viewFilterMode }));
      lines.push(this.t("inspector.lineLayoutMode", { value: this.layoutMode }));
      if (this.manualRootId !== null) {
        lines.push(this.t("inspector.lineManualRoot", { value: this.manualRootId }));
      }
      if (Object.keys(this.nodePositionOverrides).length > 0) {
        lines.push(
          this.t("inspector.lineDraggedNodes", {
            value: Object.keys(this.nodePositionOverrides).length,
          }),
        );
      }
      this.inspectedItem = {
        kind: "layout",
        title: this.t("inspector.layoutDiagnosticsTitle"),
        lines,
      };
    },
    _prepareGraphData(rawNodes, rawEdges) {
      let activeGraph;
      const agMemo = this._activeGraphMemo;
      if (
        agMemo &&
        agMemo.rawNodes === rawNodes &&
        agMemo.rawEdges === rawEdges &&
        agMemo.aggregateNodes === this.aggregateNodes
      ) {
        activeGraph = agMemo.activeGraph;
      } else {
        activeGraph = this.aggregateNodes
          ? aggregateGraph(rawNodes, rawEdges)
          : { nodes: rawNodes, edges: rawEdges };
        this._activeGraphMemo = {
          rawNodes,
          rawEdges,
          aggregateNodes: this.aggregateNodes,
          activeGraph,
        };
      }
      // Dense graphs need smaller circles relative to branch lengths,
      // otherwise neighbouring leaves overlap; the user can still scale
      // them with the node-size slider.
      this._autoNodeScale = autoNodeScale(activeGraph.nodes.length);
      const maxWeight = parseMaxWeight(this.maxWeight);
      // Keep the full MST edges for layout computation and weight-range tracking
      // so dragging the Edge Filter slider hides edges > maxWeight in place
      // without destroying tree topology or shrinking edgeWeightMax.
      const visibleEdges = activeGraph.edges;
      const fullLayoutData = this.computePositions(
        activeGraph.nodes,
        visibleEdges,
        this.layoutMode,
        this.graphSource?.layout?.root_id,
        "full",
      );
      const collapseSet = resolveCollapsedNodeSet(
        activeGraph.nodes,
        visibleEdges,
        fullLayoutData.parent,
        this.collapsedNodes,
        this.collapseThreshold,
        edgeKey,
      );
      let graphNodes = activeGraph.nodes;
      let graphEdges = visibleEdges;
      if (collapseSet.size > 0) {
        const childMap = new Map();
        for (const edge of graphEdges) {
          const sourceParent = fullLayoutData.parent.get(edge.source);
          const targetParent = fullLayoutData.parent.get(edge.target);
          if (sourceParent === edge.target) {
            if (!childMap.has(edge.target)) {
              childMap.set(edge.target, []);
            }
            childMap.get(edge.target).push(edge.source);
          }
          if (targetParent === edge.source) {
            if (!childMap.has(edge.source)) {
              childMap.set(edge.source, []);
            }
            childMap.get(edge.source).push(edge.target);
          }
        }
        const removed = new Set();
        const queue = [];
        for (const nodeId of collapseSet) {
          queue.push(...(childMap.get(Number(nodeId)) || []));
        }
        while (queue.length) {
          const nodeId = queue.shift();
          if (removed.has(nodeId)) {
            continue;
          }
          removed.add(nodeId);
          queue.push(...(childMap.get(nodeId) || []));
        }
        graphNodes = graphNodes.filter((node) => !removed.has(node.id));
        graphEdges = graphEdges.filter(
          (edge) => !removed.has(edge.source) && !removed.has(edge.target),
        );
      }
      const hiddenIds = new Set(
        Object.keys(this.hiddenNodeIds).filter((k) => this.hiddenNodeIds[k]),
      );
      if (hiddenIds.size > 0) {
        graphNodes = graphNodes.filter((node) => !hiddenIds.has(String(node.id)));
        graphEdges = graphEdges.filter(
          (edge) => !hiddenIds.has(String(edge.source)) && !hiddenIds.has(String(edge.target)),
        );
      }
      const collapseExtraKey =
        collapseSet.size > 0
          ? `${[...collapseSet].sort().join(",")}|${[...hiddenIds].sort().join(",")}`
          : "";
      const layoutData = collapseSet.size > 0
        ? this.computePositions(
          graphNodes,
          graphEdges,
          this.layoutMode,
          this.graphSource?.layout?.root_id,
          "collapsed",
          collapseExtraKey,
        )
        : fullLayoutData;
      const colorMap = colorMapFor(activeGraph.nodes, this.colorBy, this.colorScheme);
      const selectedNode = selectedNodeId(this.inspectedItem);
      const highlightedEdgeKeys =
        this.correctnessOverlay && this.inspectedItem?.kind === "node"
          ? highlightedPathEdges(this.inspectedItem.nodeId, layoutData.parent, edgeKey)
          : new Set();
      const searchQuery = this.nodeSearchQuery.trim().toLowerCase();
      const hasSearch = this.nodeSearchActive && searchQuery.length > 0;
      const hasHighlight = hasSearch || Boolean(this.legendSelectValue);
      const hiddenValues = new Set(
        Object.keys(this.hiddenLegendValues).filter((value) => this.hiddenLegendValues[value]),
      );
      const hoveredValue = this.hoveredLegendValue;
      const colorByField = this.colorBy;
      const renderedNodes = graphNodes
        .filter((node) => !this.clusterFilter || String(node.cluster_id) === String(this.clusterFilter))
        .map((node) => {
          const point = layoutData.positions.get(node.id);
          if (!point) {
            return null;
          }
          const isRoot = layoutData.rootId === node.id;
          const sameComponent =
            this.inspectedItem?.kind === "node"
              ? layoutData.componentByNode.get(this.inspectedItem.nodeId) ===
                layoutData.componentByNode.get(node.id)
              : true;
          const rawLabel = String(node.label || "").toLowerCase();
          const shownLabel = String(this.nodeLabelText(node) || "").toLowerCase();
          const labelMatches =
            rawLabel.includes(searchQuery) || shownLabel.includes(searchQuery);
          const categoryCounts = nodeCategoryCounts(node, this.colorBy);
          const legendValues = categoryCounts.map(([val]) => val);
          const primaryCategory = legendValues[0] || colorValueForNode(node, this.colorBy);
          const hasLegendSelect = Boolean(this.legendSelectValue);
          const matchesLegendSelect = hasLegendSelect
            ? legendValues.includes(this.legendSelectValue)
            : true;
          const allCategoriesHidden = Boolean(
            this.colorBy &&
              hiddenValues.size > 0 &&
              legendValues.length > 0 &&
              legendValues.every((val) => hiddenValues.has(val)),
          );
          const highlight = resolveNodeHighlight({
            hasTextSearch: hasSearch,
            labelMatches,
            legendSelectValue: hasLegendSelect && matchesLegendSelect ? primaryCategory : this.legendSelectValue,
            legendValue: primaryCategory,
            hiddenLegendValues: allCategoriesHidden ? new Set([primaryCategory]) : new Set(),
            colorBy: this.colorBy,
            timelineVisible: this.timelineNodeVisible(node),
          });
          const childIds = layoutData.children?.get(node.id) || [];
          return {
            ...node,
            x: point[0],
            y: point[1],
            color: this.customNodeColors[String(node.id)] || colorMap.get(primaryCategory) || "#2563eb",
            categoryCounts,
            legendValues,
            hasChildren: childIds.length > 0,
            radius:
              nodeRadius(node, this.scaleNodeSize) *
              this.nodeScale *
              this._autoNodeScale,
            isRoot,
            sameComponent,
            isSelected:
              selectedNode === node.id
              || this.multiSelectedNodeIds.includes(String(node.id)),
            searchMatch: highlight.searchMatch,
            searchDimmed: highlight.searchDimmed,
            legendDimmed: highlight.legendDimmed,
          };
        })
        .filter(Boolean);
      const renderedNodeById = new Map(renderedNodes.map((node) => [node.id, node]));
      const renderedEdges = graphEdges
        .map((edge) => {
          const sourcePoint = layoutData.positions.get(edge.source);
          const targetPoint = layoutData.positions.get(edge.target);
          const sourceNode = renderedNodeById.get(edge.source);
          const targetNode = renderedNodeById.get(edge.target);
          if (!sourcePoint || !targetPoint || !sourceNode || !targetNode) {
            return null;
          }
          const edgeKeyValue = edgeKey(edge.source, edge.target);
          const inHighlightedPath = highlightedEdgeKeys.has(edgeKeyValue);
          const sameComponent =
            layoutData.componentByNode.get(edge.source) === layoutData.componentByNode.get(edge.target);
          return {
            ...edge,
            sourcePoint,
            targetPoint,
            sourceRadius: sourceNode.radius,
            targetRadius: targetNode.radius,
            midX: (sourcePoint[0] + targetPoint[0]) / 2,
            midY: (sourcePoint[1] + targetPoint[1]) / 2,
            edgeKey: edgeKeyValue,
            inHighlightedPath,
            sameComponent,
            sourceClusterId: sourceNode.cluster_id,
            targetClusterId: targetNode.cluster_id,
            searchDimmed: Boolean(sourceNode.searchDimmed || targetNode.searchDimmed),
            legendDimmed: Boolean(sourceNode.legendDimmed || targetNode.legendDimmed),
          };
        })
        .filter(Boolean)
        .filter(
          (edge) =>
            !this.clusterFilter ||
            (String(edge.sourceClusterId) === String(this.clusterFilter) &&
              String(edge.targetClusterId) === String(this.clusterFilter)),
        );
      const edgeWeightGraph = this.filterRenderedGraph(renderedNodes, renderedEdges, layoutData);
      const weightExtent = d3.extent(edgeWeightGraph.edges, (edge) => Number(edge.weight) || 0);
      const minEdgeWeight = weightExtent[0] ?? 0;
      const maxEdgeWeight = weightExtent[1] ?? 0;
      const finalGraph = {
        nodes: edgeWeightGraph.nodes,
        edges: filteredEdges(edgeWeightGraph.edges, maxWeight),
      };
      return {
        activeGraph,
        visibleEdges,
        graphNodes,
        graphEdges,
        layoutData,
        fullLayoutData,
        colorMap,
        renderedNodes,
        renderedEdges,
        finalGraph,
        edgeWeightGraph,
        collapseSet,
        selectedNode,
        highlightedEdgeKeys,
        searchQuery,
        hasSearch: hasHighlight,
        hiddenValues,
        hoveredValue,
        colorByField,
        minEdgeWeight,
        maxEdgeWeight,
      };
    },
    _syncGraphState(prepared) {
      const {
        activeGraph,
        visibleEdges,
        layoutData,
        fullLayoutData,
        colorMap,
        finalGraph,
        edgeWeightGraph,
        maxEdgeWeight,
      } = prepared;
      this.currentLayout = markRaw(fullLayoutData);
      this.currentCollapseSourceGraph = markRaw({
        nodes: activeGraph.nodes,
        edges: visibleEdges,
      });
      this.edgeWeightMax = maxEdgeWeight;
      if (this.edgeWeightThreshold > maxEdgeWeight) {
        this.edgeWeightThreshold = 0;
        this.maxWeight = "";
      }
      const visibleNodeIds = new Set(finalGraph.nodes.map((node) => node.id));
      if (shouldRefreshLayoutInspection(this.inspectedItem, this.tooltip.visible, visibleNodeIds)) {
        this.refreshInspectionSummary(fullLayoutData);
      }
      this.updateLegend(colorMap, activeGraph.nodes, this.colorBy);
      this.currentEdgeWeightGraph = markRaw({
        nodes: edgeWeightGraph.nodes,
        edges: edgeWeightGraph.edges,
        layout: {
          root_id: layoutData.rootId,
          component_count: layoutData.componentCount,
          mode: this.layoutMode,
          manual_root_id: this.manualRootId,
          view_filter_mode: this.viewFilterMode,
        },
      });
      this.currentRenderedGraph = markRaw({
        nodes: finalGraph.nodes,
        edges: finalGraph.edges,
        layout: {
          root_id: layoutData.rootId,
          component_count: layoutData.componentCount,
          mode: this.layoutMode,
          manual_root_id: this.manualRootId,
          view_filter_mode: this.viewFilterMode,
        },
      });
    },
    _createGraphScaffold() {
      const svg = this.$refs.svg;
      if (!svg) {
        this.graphGroup = null;
        return null;
      }
      this.graphGroup = d3.select(svg).append("g").node();
      this._cam = {
        scale: Number(this.view.scale) || 1,
        tx: Number(this.view.tx) || 0,
        ty: Number(this.view.ty) || 0,
      };
      this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
      const graph = d3.select(this.graphGroup);
      const setTooltipAccent = (accentColor) => {
        const tooltipEl = this.$refs.canvas?.querySelector(".tooltip");
        if (tooltipEl) {
          tooltipEl.style.setProperty("--tooltip-accent", accentColor || "#3b82f6");
        }
      };
      // Zero SVG <filter> / feDropShadow elements: offscreen Gaussian blur
      // bitmaps over large node groups choke Chromium during pan and zoom.
      return {
        svg,
        graph,
        setTooltipAccent,
      };
    },
    _buildRenderContext(prepared, scaffold) {
      const {
        layoutData,
        collapseSet,
        selectedNode,
        highlightedEdgeKeys,
        hasSearch,
        searchQuery,
        hiddenValues,
        hoveredValue,
        colorByField,
        minEdgeWeight,
        maxEdgeWeight,
        colorMap,
      } = prepared;
      const { setTooltipAccent } = scaffold;
      this.edgeWeightMax = maxEdgeWeight;
      if (this.edgeWeightThreshold > maxEdgeWeight) {
        this.edgeWeightThreshold = 0;
        this.maxWeight = "";
      }
      const edgeWeightSpan = Math.max(1, maxEdgeWeight - minEdgeWeight);
      const edgeShade = d3.scaleLinear().domain([minEdgeWeight, maxEdgeWeight]).range([0.9, 0.25]);
      const longBranchThreshold = this.longBranchThreshold;
      const longBranchMode = this.longBranchMode;
      const isLongBranch = (edge) =>
        longBranchMode !== "normal" && longBranchThreshold > 0 && Number(edge.weight) > longBranchThreshold;
      const edgeOpacity = (edge) => {
        if (edge.searchDimmed) {
          return 0.1;
        }
        if (edge.legendDimmed) {
          return 0.08;
        }
        if (longBranchMode === "hide" && isLongBranch(edge)) {
          return 0;
        }
        if (hasSearch) {
          return 1;
        }
        return edge.sameComponent ? 1 : 0.4;
      };
      const nodeGroupClass = (node, baseClass = "node") => {
        const classes = [baseClass];
        if (hasSearch && node.searchMatch) {
          classes.push("search-match");
        }
        if (hasSearch && node.searchDimmed) {
          classes.push("search-dimmed");
        }
        return classes.join(" ");
      };
      const nodeGroupOpacity = (node) => {
        if (node.searchDimmed) {
          return 0.2;
        }
        if (node.legendDimmed) {
          return 0.18;
        }
        return 1;
      };
      const nodeContentOpacity = (node) => {
        if (hasSearch) {
          return 1;
        }
        return this.correctnessOverlay && !node.sameComponent ? 0.45 : 1;
      };
      const labelOpacity = (node) => {
        if (node.searchDimmed) {
          return 0.15;
        }
        if (node.legendDimmed) {
          return 0.12;
        }
        if (hasSearch) {
          return 1;
        }
        return this.correctnessOverlay && !node.sameComponent ? 0.45 : 1;
      };
      return {
        hasSearch,
        searchQuery,
        hiddenValues,
        hoveredValue,
        colorByField,
        selectedNode,
        highlightedEdgeKeys,
        parentMap: layoutData.parent,
        positionsMap: layoutData.positions,
        radialComponentSpacing: layoutData.radialComponentSpacing,
        componentByNode: layoutData.componentByNode,
        componentCount: layoutData.componentCount,
        edgeShade,
        edgeWeightSpan,
        minEdgeWeight,
        edgeOpacity,
        nodeGroupClass,
        nodeGroupOpacity,
        nodeContentOpacity,
        labelOpacity,
        setTooltipAccent,
        isLongBranch,
        longBranchMode,
        colorMap,
        collapseSet,
      };
    },
    _renderEdgeGroup(graph, finalGraph, context) {
      const {
        edgeShade,
        edgeWeightSpan,
        minEdgeWeight,
        edgeOpacity,
        setTooltipAccent,
        isLongBranch,
        longBranchMode,
      } = context;
      const gtheme = this.graphTheme();
      const edgeStroke = (edge) => {
        if (edge.inHighlightedPath) {
          return "#dc2626";
        }
        if (!edge.sameComponent) {
          return gtheme.edgeWeak;
        }
        const shade = edgeShade(Number(edge.weight) || 0);
        return d3.interpolateRgb(gtheme.edgeMin, gtheme.edgeMax)(shade);
      };
      const edgeStrokeWidth = (edge) => {
        if (edge.inHighlightedPath) {
          return 3.2;
        }
        const w = Number(edge.weight) || 0;
        const normalized = (w - minEdgeWeight) / edgeWeightSpan;
        return 1.35 + normalized * 0.9;
      };
      const edgeStrokeDasharray = (edge) => {
        // Reserve dashing exclusively for explicitly shortened long branches
        // so normal MST edges never falsely appear truncated or uncertain.
        if (longBranchMode === "shorten" && isLongBranch(edge)) {
          return "5 4";
        }
        return null;
      };
      const edgeGroup = graph.append("g").attr("class", "edges");
      const edgeHover = (_event, edge) => {
        setTooltipAccent("#334155");
        this.showEdgeTooltip(edge, _event);
      };
      const appendBreakTicks = (parentG, items) => {
        const shortened = items.filter((item) => longBranchMode === "shorten" && isLongBranch(item.edge));
        if (!shortened.length) return;
        const tickGroup = parentG.append("g").attr("class", "edge-break-ticks");
        shortened.forEach((item) => {
          const { x, y, ux, uy, edge } = item;
          const nx = -uy;
          const ny = ux;
          const g = tickGroup
            .append("g")
            .attr("class", "edge-break-tick")
            .attr("opacity", edgeOpacity(edge))
            .style("pointer-events", "none");
          for (const offset of [-3.2, 3.2]) {
            const cx = x + ux * offset;
            const cy = y + uy * offset;
            const tx = (nx * 0.85 + ux * 0.5) * 6;
            const ty = (ny * 0.85 + uy * 0.5) * 6;
            g.append("line")
              .attr("x1", cx - tx)
              .attr("y1", cy - ty)
              .attr("x2", cx + tx)
              .attr("y2", cy + ty)
              .attr("stroke", gtheme.labelHalo)
              .attr("stroke-width", 4)
              .attr("stroke-linecap", "round");
            g.append("line")
              .attr("x1", cx - tx)
              .attr("y1", cy - ty)
              .attr("x2", cx + tx)
              .attr("y2", cy + ty)
              .attr("stroke", edgeStroke(edge))
              .attr("stroke-width", 1.7)
              .attr("stroke-linecap", "round");
          }
        });
      };
      const appendDirectedArrows = (parentG, items) => {
        if (!this.showDirectedArrows || !this.isDirectedMethod) return;
        const arrowGroup = parentG.append("g").attr("class", "edge-arrows");
        items.forEach((item) => {
          const { tipX, tipY, ux, uy, gapPx, edge } = item;
          if (gapPx < 10) return;
          const nx = -uy;
          const ny = ux;
          const len = 6.5;
          const wing = 3.6;
          const bx = tipX - ux * len;
          const by = tipY - uy * len;
          arrowGroup
            .append("path")
            .attr(
              "d",
              `M${tipX},${tipY} L${bx + nx * wing},${by + ny * wing} L${bx - nx * wing},${by - ny * wing} Z`,
            )
            .attr("fill", edgeStroke(edge))
            .attr("opacity", edgeOpacity(edge))
            .style("pointer-events", "none");
        });
      };
      if (this.layoutMode === "tree") {
        // Classic rectangular phylogram drawn from the hierarchy only:
        //  - one horizontal branch per tree edge (length = allele distance)
        //    at the child's row,
        //  - one thin vertical connector per parent spanning its children's
        //    rows (pure scaffolding).
        // Non-tree edges (grapetree shortcuts / chords) cannot be drawn in
        // a tree layout without crossing, so they are omitted and reported.
        const parentMap = context.parentMap || new Map();
        const isTreeEdge = (edge) =>
          parentMap.get(edge.target) === edge.source ||
          parentMap.get(edge.source) === edge.target;
        const treeEdges = finalGraph.edges.filter(isTreeEdge);
        const hidden = finalGraph.edges.length - treeEdges.length;
        if (hidden !== this.hiddenNonTreeEdges) {
          this.hiddenNonTreeEdges = hidden;
        }

        const oriented = treeEdges.map((edge) => {
          const forward = parentMap.get(edge.target) === edge.source;
          return {
            edge,
            parentId: forward ? edge.source : edge.target,
            parentPoint: forward ? edge.sourcePoint : edge.targetPoint,
            childPoint: forward ? edge.targetPoint : edge.sourcePoint,
            childRadius: forward ? edge.targetRadius : edge.sourceRadius,
          };
        });
        const connectors = new Map();
        for (const item of oriented) {
          const entry = connectors.get(item.parentId) || {
            x: item.parentPoint[0],
            ys: [item.parentPoint[1]],
          };
          entry.ys.push(item.childPoint[1]);
          connectors.set(item.parentId, entry);
        }
        edgeGroup
          .append("g")
          .attr("class", "edge-connectors")
          .selectAll("line")
          .data([...connectors.values()])
          .enter()
          .append("line")
          .attr("x1", (item) => item.x)
          .attr("x2", (item) => item.x)
          .attr("y1", (item) => Math.min(...item.ys))
          .attr("y2", (item) => Math.max(...item.ys))
          .attr("stroke", gtheme.edgeConnector)
          .attr("stroke-width", 1.0)
          .attr("stroke-opacity", 0.78)
          .style("pointer-events", "none");

        const drawnBranches = oriented.filter(
          (item) => item.childPoint[0] - item.parentPoint[0] >= 1,
        );
        edgeGroup
          .selectAll("path.edge-branch")
          .data(drawnBranches)
          .enter()
          .append("path")
          .attr("class", "edge-branch")
          .attr("fill", "none")
          .attr(
            "d",
            (item) =>
              `M${item.parentPoint[0]},${item.childPoint[1]} H${item.childPoint[0]}`,
          )
          .attr("stroke", (item) => edgeStroke(item.edge))
          .attr("stroke-width", (item) => edgeStrokeWidth(item.edge))
          .attr("stroke-dasharray", (item) => edgeStrokeDasharray(item.edge))
          .attr("stroke-linecap", "round")
          .attr("stroke-opacity", (item) => edgeOpacity(item.edge))
          .on("mousemove", (_event, item) => edgeHover(_event, item.edge))
          .on("mouseleave", this.hideTooltip);

        appendBreakTicks(
          edgeGroup,
          drawnBranches.map((item) => ({
            edge: item.edge,
            x: (item.parentPoint[0] + item.childPoint[0] - (item.childRadius || 8)) / 2,
            y: item.childPoint[1],
            ux: 1,
            uy: 0,
          })),
        );
        appendDirectedArrows(
          edgeGroup,
          drawnBranches.map((item) => ({
            edge: item.edge,
            tipX: item.childPoint[0] - (item.childRadius || 8) - 2,
            tipY: item.childPoint[1],
            ux: 1,
            uy: 0,
            gapPx: item.childPoint[0] - item.parentPoint[0] - (item.childRadius || 8),
          })),
        );
      } else if (this.layoutMode === "grapetree") {
        if (this.hiddenNonTreeEdges !== 0) {
          this.hiddenNonTreeEdges = 0;
        }
        edgeGroup
          .selectAll("line.edge-grapetree")
          .data(finalGraph.edges)
          .enter()
          .append("line")
          .attr("class", "edge-grapetree")
          .attr("data-weight", (edge) => Number(edge.weight) || 0)
          .attr("x1", (edge) => edge.sourcePoint[0])
          .attr("y1", (edge) => edge.sourcePoint[1])
          .attr("x2", (edge) => edge.targetPoint[0])
          .attr("y2", (edge) => edge.targetPoint[1])
          .attr("stroke", (edge) => edgeStroke(edge))
          .attr("stroke-width", (edge) => edgeStrokeWidth(edge))
          .attr("stroke-dasharray", (edge) => edgeStrokeDasharray(edge))
          .attr("stroke-linecap", "round")
          .attr("stroke-opacity", (edge) => edgeOpacity(edge))
          .on("mousemove", edgeHover)
          .on("mouseleave", this.hideTooltip);

        const gtMetrics = finalGraph.edges
          .map((edge) => {
            const dx = edge.targetPoint[0] - edge.sourcePoint[0];
            const dy = edge.targetPoint[1] - edge.sourcePoint[1];
            const dist = Math.hypot(dx, dy);
            if (dist < 1e-3) return null;
            const ux = dx / dist;
            const uy = dy / dist;
            const sR = edge.sourceRadius || 8;
            const tR = edge.targetRadius || 8;
            const gapPx = Math.max(0, dist - sR - tR);
            const midOffset = sR + gapPx * 0.5;
            return {
              edge,
              ux,
              uy,
              gapPx,
              x: edge.sourcePoint[0] + ux * midOffset,
              y: edge.sourcePoint[1] + uy * midOffset,
              tipX: edge.targetPoint[0] - ux * (tR + 2),
              tipY: edge.targetPoint[1] - uy * (tR + 2),
            };
          })
          .filter(Boolean);
        appendBreakTicks(edgeGroup, gtMetrics);
        appendDirectedArrows(edgeGroup, gtMetrics);
      } else {
        // Planar radial phylogram:
        //  1) Each internal node with radius > 0 draws a single circular
        //     shoulder arc at `parentRadius` spanning its children's angles.
        //  2) Each child branch extends straight outward along `childAngle`
        //     from `parentRadius` to `childRadius`.
        // Because sibling subtrees occupy disjoint angular sectors and all
        // descendants have radius > parentRadius, arcs and spokes never cross.
        const radialScale = Math.max(
          0.2,
          Number(this.edgeLengthScale) / 50,
        );
        const componentCount = context.componentCount || 1;
        const componentByNode = context.componentByNode || new Map();
        const radialSpacing =
          context.radialComponentSpacing || LAYOUT_MAX_RADIUS * 2.2 * radialScale;
        const componentOffset = (component) =>
          componentCount > 1
            ? (component - (componentCount - 1) / 2) * radialSpacing
            : 0;
        const componentOf = (id) => componentByNode.get(id) || 0;
        const centreFor = (component) => ({
          x: LAYOUT_CENTER_X + componentOffset(component),
          y: LAYOUT_CENTER_Y,
        });
        const parentMap = context.parentMap || new Map();
        const orientedRadial = finalGraph.edges.map((edge) => {
          const sourceComponent = componentOf(edge.source);
          const targetComponent = componentOf(edge.target);
          if (sourceComponent !== targetComponent) {
            return { edge, straight: true };
          }
          const centre = centreFor(sourceComponent);
          const polar = (point) => ({
            angle: Math.atan2(point[1] - centre.y, point[0] - centre.x),
            radius: Math.hypot(point[0] - centre.x, point[1] - centre.y),
          });
          const toXY = (angle, radius) => [
            centre.x + radius * Math.cos(angle),
            centre.y + radius * Math.sin(angle),
          ];
          const forward = parentMap.get(edge.target) === edge.source;
          const parentId = forward ? edge.source : edge.target;
          const parentPolar = polar(
            forward ? edge.sourcePoint : edge.targetPoint,
          );
          const childPolar = polar(
            forward ? edge.targetPoint : edge.sourcePoint,
          );
          const spokeAngle = childPolar.angle;
          return {
            edge,
            parentId,
            component: sourceComponent,
            centre,
            parentPolar,
            childPolar,
            spokeAngle,
            parentRadiusPx: forward ? edge.sourceRadius : edge.targetRadius,
            childRadiusPx: forward ? edge.targetRadius : edge.sourceRadius,
            radialFrom: toXY(spokeAngle, parentPolar.radius),
            radialTo: toXY(spokeAngle, childPolar.radius),
          };
        });

        // Build one contiguous circular shoulder arc per parent at parentRadius.
        const shoulderByParent = new Map();
        for (const item of orientedRadial) {
          if (item.straight || item.parentPolar.radius < 1e-4) continue;
          let entry = shoulderByParent.get(item.parentId);
          if (!entry) {
            entry = {
              centre: item.centre,
              radius: item.parentPolar.radius,
              anchorAngle: item.parentPolar.angle,
              minDelta: 0,
              maxDelta: 0,
            };
            shoulderByParent.set(item.parentId, entry);
          }
          const d = Math.atan2(
            Math.sin(item.spokeAngle - entry.anchorAngle),
            Math.cos(item.spokeAngle - entry.anchorAngle),
          );
          if (d < entry.minDelta) entry.minDelta = d;
          if (d > entry.maxDelta) entry.maxDelta = d;
        }
        const shoulderArcs = [...shoulderByParent.values()].filter(
          (entry) => entry.maxDelta - entry.minDelta > 1e-4,
        );

        edgeGroup
          .selectAll("line.edge-cross-component")
          .data(orientedRadial.filter((item) => item.straight))
          .enter()
          .append("line")
          .attr("class", "edge-cross-component")
          .attr("x1", (item) => item.edge.sourcePoint[0])
          .attr("y1", (item) => item.edge.sourcePoint[1])
          .attr("x2", (item) => item.edge.targetPoint[0])
          .attr("y2", (item) => item.edge.targetPoint[1])
          .attr("stroke", gtheme.edgeWeak)
          .attr("stroke-width", 0.9)
          .attr("stroke-dasharray", "3 4")
          .attr("stroke-opacity", 0.6)
          .style("pointer-events", "none");

        edgeGroup
          .selectAll("path.edge-arc")
          .data(shoulderArcs)
          .enter()
          .append("path")
          .attr("class", "edge-arc")
          .attr("fill", "none")
          .attr("d", (entry) => {
            const startAngle = entry.anchorAngle + entry.minDelta;
            const endAngle = entry.anchorAngle + entry.maxDelta;
            const span = endAngle - startAngle;
            const sx = entry.centre.x + entry.radius * Math.cos(startAngle);
            const sy = entry.centre.y + entry.radius * Math.sin(startAngle);
            const ex = entry.centre.x + entry.radius * Math.cos(endAngle);
            const ey = entry.centre.y + entry.radius * Math.sin(endAngle);
            const largeArc = span > Math.PI ? 1 : 0;
            return `M${sx},${sy} A${entry.radius},${entry.radius} 0 ${largeArc} 1 ${ex},${ey}`;
          })
          .attr("stroke", gtheme.edgeConnector)
          .attr("stroke-width", 1.0)
          .attr("stroke-opacity", 0.78)
          .style("pointer-events", "none");

        const radialBranches = orientedRadial.filter(
          (item) =>
            !item.straight &&
            item.childPolar.radius - item.parentPolar.radius > 0.5,
        );
        edgeGroup
          .selectAll("path.edge-branch-radial")
          .data(radialBranches)
          .enter()
          .append("path")
          .attr("class", "edge-branch-radial")
          .attr("fill", "none")
          .attr(
            "d",
            (item) =>
              `M${item.radialFrom[0]},${item.radialFrom[1]} L${item.radialTo[0]},${item.radialTo[1]}`,
          )
          .attr("stroke", (item) => edgeStroke(item.edge))
          .attr("stroke-width", (item) => edgeStrokeWidth(item.edge))
          .attr("stroke-dasharray", (item) => edgeStrokeDasharray(item.edge))
          .attr("stroke-linecap", "round")
          .attr("stroke-opacity", (item) => edgeOpacity(item.edge))
          .on("mousemove", (_event, item) => edgeHover(_event, item.edge))
          .on("mouseleave", this.hideTooltip);

        appendBreakTicks(
          edgeGroup,
          radialBranches.map((item) => {
            const ux = Math.cos(item.spokeAngle);
            const uy = Math.sin(item.spokeAngle);
            const midR = (item.parentPolar.radius + item.childPolar.radius) / 2;
            return {
              edge: item.edge,
              x: item.centre.x + midR * ux,
              y: item.centre.y + midR * uy,
              ux,
              uy,
            };
          }),
        );
        appendDirectedArrows(
          edgeGroup,
          radialBranches.map((item) => {
            const ux = Math.cos(item.spokeAngle);
            const uy = Math.sin(item.spokeAngle);
            const cR = item.childRadiusPx || 8;
            const tipR = item.childPolar.radius - cR - 2;
            return {
              edge: item.edge,
              tipX: item.centre.x + tipR * ux,
              tipY: item.centre.y + tipR * uy,
              ux,
              uy,
              gapPx: Math.max(0, item.childPolar.radius - item.parentPolar.radius - cR),
            };
          }),
        );
      }
    },
    _renderEdgeLabels(graph, finalGraph, context) {
      if (!this.showEdgeLabels) {
        return;
      }
      const { setTooltipAccent, isLongBranch, longBranchMode } = context;
      const gtheme = this.graphTheme();
      const parentMap = context.parentMap || new Map();
      const componentByNode = context.componentByNode || new Map();
      const componentCount = context.componentCount || 1;
      const radialScale = Math.max(0.2, Number(this.edgeLengthScale) / 50);
      const radialSpacing =
        context.radialComponentSpacing || LAYOUT_MAX_RADIUS * 2.2 * radialScale;

      const labelItems = finalGraph.edges
        .filter((edge) => !(longBranchMode === "hide" && isLongBranch(edge)))
        .filter((edge) => (this.layoutMode === "tree" ? Number(edge.weight) > 0 : true))
        .map((edge) => {
          const forward = parentMap.get(edge.target) === edge.source;
          const parentPoint = forward ? edge.sourcePoint : edge.targetPoint;
          const childPoint = forward ? edge.targetPoint : edge.sourcePoint;
          const pR = (forward ? edge.sourceRadius : edge.targetRadius) || 8;
          const cR = (forward ? edge.targetRadius : edge.sourceRadius) || 8;

          if (this.layoutMode === "tree") {
            const startX = parentPoint[0] + 4;
            const endX = childPoint[0] - cR;
            const gapPx = Math.max(0, endX - startX);
            return {
              edge,
              x: startX + gapPx * 0.5,
              y: childPoint[1] - 5,
              gapPx,
              forceShow: edge.inHighlightedPath,
            };
          }
          if (this.layoutMode === "grapetree") {
            const dx = childPoint[0] - parentPoint[0];
            const dy = childPoint[1] - parentPoint[1];
            const dist = Math.hypot(dx, dy);
            const gapPx = Math.max(0, dist - pR - cR);
            if (dist < 1e-3) {
              return { edge, x: parentPoint[0], y: parentPoint[1] - 8, gapPx: 0, forceShow: edge.inHighlightedPath };
            }
            const ux = dx / dist;
            const uy = dy / dist;
            const midOffset = pR + gapPx * 0.5;
            // Offset cleanly perpendicular to the branch so vertical/steep
            // edges never overwrite their own stroke.
            let nx = -uy;
            let ny = ux;
            if (ny > 0.35) {
              nx = -nx;
              ny = -ny;
            }
            const perp = longBranchMode === "shorten" && isLongBranch(edge) ? 11 : 6.5;
            return {
              edge,
              x: parentPoint[0] + ux * midOffset + nx * perp,
              y: parentPoint[1] + uy * midOffset + ny * perp,
              gapPx,
              forceShow: edge.inHighlightedPath,
            };
          }

          const sourceComponent = componentByNode.get(edge.source) || 0;
          const targetComponent = componentByNode.get(edge.target) || 0;
          if (sourceComponent !== targetComponent) {
            const dx = childPoint[0] - parentPoint[0];
            const dy = childPoint[1] - parentPoint[1];
            const dist = Math.hypot(dx, dy);
            return {
              edge,
              x: (parentPoint[0] + childPoint[0]) / 2,
              y: (parentPoint[1] + childPoint[1]) / 2 - 6,
              gapPx: Math.max(0, dist - pR - cR),
              forceShow: edge.inHighlightedPath,
            };
          }
          const offset =
            componentCount > 1
              ? (sourceComponent - (componentCount - 1) / 2) * radialSpacing
              : 0;
          const centreX = LAYOUT_CENTER_X + offset;
          const centreY = LAYOUT_CENTER_Y;
          const parentRadius = Math.hypot(parentPoint[0] - centreX, parentPoint[1] - centreY);
          const childRadius = Math.hypot(childPoint[0] - centreX, childPoint[1] - centreY);
          const innerPad = parentRadius < 1e-4 ? pR : 4;
          const gapPx = Math.max(0, childRadius - parentRadius - innerPad - cR);
          const midRadius = parentRadius + innerPad + gapPx * 0.5;
          const angle = Math.atan2(childPoint[1] - centreY, childPoint[0] - centreX);
          const ux = Math.cos(angle);
          const uy = Math.sin(angle);
          let nx = -uy;
          let ny = ux;
          if (ny > 0.35) {
            nx = -nx;
            ny = -ny;
          }
          return {
            edge,
            x: centreX + midRadius * ux + nx * 6,
            y: centreY + midRadius * uy + ny * 6,
            gapPx,
            forceShow: edge.inHighlightedPath,
          };
        });

      this._edgeLabelDomEntries = [];
      const edgeLabelGroup = graph
        .append("g")
        .attr("class", "edge-labels")
        .style("pointer-events", "none")
        .selectAll("g")
        .data(labelItems)
        .enter()
        .append("g")
        .attr("class", "edge-label")
        .attr("data-gap-px", (item) => item.gapPx.toFixed(1))
        .attr("data-force-show", (item) => (item.forceShow ? "1" : "0"))
        .attr("transform", (item) => `translate(${item.x}, ${item.y})`)
        .attr("opacity", (item) => {
          if (item.edge.searchDimmed) return 0.1;
          if (item.edge.legendDimmed) return 0.08;
          return 1;
        })
        .each((item, i, nodes) => {
          this._edgeLabelDomEntries.push({
            el: nodes[i],
            gapPx: item.gapPx,
            forceShow: Boolean(item.forceShow),
            visible: true,
          });
        });
      edgeLabelGroup
        .append("text")
        .attr("x", 0)
        .attr("y", 3)
        .attr("font-size", 9.5)
        .attr("font-weight", 600)
        .attr("fill", gtheme.edgeLabel)
        .attr("stroke", gtheme.labelHalo)
        .attr("stroke-width", 3.2)
        .attr("stroke-linejoin", "round")
        .style("paint-order", "stroke")
        .attr("text-anchor", "middle")
        .text((item) => item.edge.weight);
    },
    _renderHalos(graph, finalGraph, context) {
      const { hasSearch } = context;
      const gtheme = this.graphTheme();
      const haloGroup = graph.append("g").attr("class", "halos").style("pointer-events", "none");
      haloGroup
        .selectAll("circle")
        .data(finalGraph.nodes.filter((node) => node.isRoot || node.isSelected))
        .enter()
        .append("circle")
        .attr("cx", (node) => node.x)
        .attr("cy", (node) => node.y)
        .attr("r", (node) => node.radius + (node.isSelected ? 6 : 4.5))
        .attr("fill", "none")
        .attr("stroke", (node) =>
          node.isSelected ? "#f59e0b" : gtheme.ringStroke,
        )
        .attr("stroke-width", (node) => (node.isSelected ? 2.6 : 1.5))
        .attr("stroke-dasharray", (node) =>
          node.isSelected ? null : "3.5 2.5",
        )
        .attr("opacity", (node) => {
          if (node.searchDimmed) return 0.12;
          if (node.legendDimmed) return 0.1;
          if (hasSearch) return node.isSelected ? 0.95 : 0.72;
          if (this.correctnessOverlay && !node.sameComponent) return 0.3;
          return node.isSelected ? 0.95 : 0.72;
        });
    },
    _renderNodes(graph, finalGraph, context) {
      const {
        hasSearch,
        hiddenValues,
        nodeGroupClass,
        nodeGroupOpacity,
        nodeContentOpacity,
        colorMap,
        collapseSet,
      } = context;
      const gtheme = this.graphTheme();
      // Pointer events are handled exclusively by `.node-hit-area` sitting
      // directly above `.nodes`; disabling pointer-events & SVG filters here
      // eliminates redundant listeners and offscreen shadow rasterization.
      const nodesGroup = graph.append("g").attr("class", "nodes").style("pointer-events", "none");
      const pieNodes = finalGraph.nodes.filter(
        (n) => Boolean(this.colorBy) && Array.isArray(n.categoryCounts) && n.categoryCounts.length > 1,
      );
      const pieSet = new Set(pieNodes);
      const circleNodes = finalGraph.nodes.filter((n) => !pieSet.has(n));
      const createNodeGroups = (selection, baseClass) => {
        const groups = selection
          .enter()
          .append("g")
          .attr("class", (node) => nodeGroupClass(node, baseClass))
          .attr("transform", (node) => `translate(${node.x},${node.y})`)
          .attr("opacity", nodeGroupOpacity)
          .attr("data-legend-value", (node) => node.legendValues?.[0] || colorValueForNode(node, this.colorBy))
          .attr("data-legend-values", (node) => (node.legendValues || []).join("\u001f"))
          .attr("data-node-color", (node) => node.color)
          .attr("data-radius", (node) => node.radius)
          .attr("data-dimmed", (node) => node.legendDimmed || node.searchDimmed ? "1" : "0");
        groups
          .filter((node) => hasSearch && node.searchMatch && !node.searchDimmed)
          .append("circle")
          .attr("class", "search-ring")
          .attr("r", (node) => node.radius + (node.isSelected ? 6 : 4))
          .attr("fill", "none")
          .attr("stroke", "#f59e0b")
          .attr("stroke-width", 2.2)
          .attr("stroke-opacity", 0.85);
        return groups;
      };
      const circleNodeGroups = createNodeGroups(
        nodesGroup.selectAll("g.node").data(circleNodes),
        "node",
      );
      circleNodeGroups
        .each((node, i, elems) => {
          const group = d3.select(elems[i]);
          const r = node.radius + (node.isSelected ? 1.8 : 0);
          const fillColor = node.color;
          const strokeColor = node.isSelected
            ? "#f59e0b"
            : this.correctnessOverlay && node.isRoot
              ? gtheme.labelTextStrong
              : gtheme.nodeStroke;
          const strokeW = node.isSelected
            ? 2.8
            : this.correctnessOverlay && node.isRoot
              ? 2.2
              : 1.4;
          if (this.shapeBy && node.meta?.[this.shapeBy] !== undefined) {
            const shapeIdx = this.shapeIndexFor(node.meta[this.shapeBy]);
            group.append("path")
              .attr("d", nodeShapePath(shapeIdx, r))
              .attr("fill", fillColor)
              .attr("stroke", strokeColor)
              .attr("stroke-width", strokeW)
              .attr("opacity", nodeContentOpacity(node));
          } else {
            group.append("circle")
              .attr("r", r)
              .attr("fill", fillColor)
              .attr("stroke", strokeColor)
              .attr("stroke-width", strokeW)
              .attr("opacity", nodeContentOpacity(node));
          }
        });
      const pieNodeGroups = createNodeGroups(
        nodesGroup.selectAll("g.pie-node").data(pieNodes),
        "pie-node",
      );
      pieNodeGroups.each((nodeData, i, elements) => {
        const entries = nodeData.categoryCounts.map(([value, count]) => ({
          key: value,
          value: count,
          color: colorMap.get(value) || "#2563eb",
          hidden: hiddenValues.has(value),
        }));
        const outerR = nodeData.radius + (nodeData.isSelected ? 1.8 : 0);
        const pie = d3.pie().value((d) => d.value).sort(null).padAngle(0);
        const arc = d3.arc().innerRadius(0).outerRadius(outerR);
        const gSel = d3.select(elements[i]);
        gSel
          .selectAll("path.pie-slice")
          .data(pie(entries))
          .enter()
          .append("path")
          .attr("class", "pie-slice")
          .attr("d", arc)
          .attr("fill", (d) => (d.data.hidden ? "#94a3b8" : d.data.color))
          .attr("stroke", gtheme.nodeStroke)
          .attr("stroke-width", 1.0)
          .attr("stroke-linejoin", "round")
          .attr("opacity", (d) =>
            d.data.hidden ? 0.22 : nodeContentOpacity(nodeData),
          );
        // Crisp outer circular rim so multi-slice pies stay razor sharp.
        gSel
          .append("circle")
          .attr("class", "pie-rim")
          .attr("r", outerR)
          .attr("fill", "none")
          .attr(
            "stroke",
            nodeData.isSelected
              ? "#f59e0b"
              : this.correctnessOverlay && nodeData.isRoot
                ? gtheme.labelTextStrong
                : gtheme.nodeStroke,
          )
          .attr("stroke-width", nodeData.isSelected ? 2.6 : nodeData.isRoot ? 2.0 : 1.4)
          .style("pointer-events", "none");
      });

      // GrapeTree-style centered isolate count badges inside aggregated hubs
      const appendCountAndCollapseBadges = (groups) => {
        if (this.showNodeCounts) {
          groups
            .filter((node) => Number(node.member_count || 1) > 1 && node.radius >= 10.5)
            .append("text")
            .attr("class", "node-count-badge")
            .attr("x", 0)
            .attr("y", 0.5)
            .attr("dy", "0.32em")
            .attr("text-anchor", "middle")
            .attr("font-size", (node) => Math.max(8.5, Math.min(11.5, node.radius * 0.62)))
            .attr("font-weight", 700)
            .attr("fill", "#ffffff")
            .attr("stroke", "rgba(15, 23, 42, 0.78)")
            .attr("stroke-width", 2.6)
            .attr("stroke-linejoin", "round")
            .style("paint-order", "stroke")
            .text((node) => node.member_count);
        }
        groups
          .filter((node) => collapseSet.has(String(node.id)))
          .append("text")
          .attr("class", "collapse-badge")
          .attr("x", (node) => node.radius + 5)
          .attr("y", (node) => -node.radius + 4)
          .attr("font-size", 13)
          .attr("font-weight", 700)
          .attr("fill", "#f59e0b")
          .attr("stroke", gtheme.labelHalo)
          .attr("stroke-width", 2.8)
          .style("paint-order", "stroke")
          .text("+");
      };
      appendCountAndCollapseBadges(circleNodeGroups);
      appendCountAndCollapseBadges(pieNodeGroups);
    },
    _renderLabels(graph, finalGraph, context) {
      this._labelLodItems = [];
      this._labelLodCircles = finalGraph.nodes.map((node) => ({
        id: String(node.id),
        x: node.x,
        y: node.y,
        radius: node.radius,
      }));
      if (!this.showNodeLabels || this.labelMode === "off") {
        return;
      }
      const { labelOpacity, parentMap, positionsMap, collapseSet } = context;
      const gtheme = this.graphTheme();
      const labelData = finalGraph.nodes.map((node) => {
        const text = String(this.nodeLabelText(node) || "");
        const parentId = parentMap?.get(node.id);
        const parentPoint =
          parentId !== undefined && parentId !== -1 ? positionsMap?.get(parentId) || null : null;
        const placement = computeNodeLabelPlacement(
          node,
          this.layoutMode,
          parentPoint,
          Boolean(node.hasChildren),
        );
        const emphasized = Boolean(node.isSelected || node.isRoot || (context.hasSearch && node.searchMatch));
        const fontSize = node.isRoot || node.isSelected ? 12 : 11;
        const estWidth = Math.max(20, text.length * (fontSize * 0.58) + (emphasized ? 12 : 4));
        const estHeight = emphasized ? 19 : 15;
        let priority = Number(node.member_count || 1);
        if (node.isSelected) priority += 10000;
        if (context.hasSearch && node.searchMatch) priority += 8000;
        if (node.isRoot) priority += 5000;
        if (collapseSet?.has(String(node.id))) priority += 2000;
        if (node.hasChildren) priority += 200;
        return {
          node,
          idKey: String(node.id),
          text,
          x: node.x + placement.dx,
          y: node.y + placement.dy,
          textAnchor: placement.textAnchor,
          emphasized,
          fontSize,
          width: estWidth,
          height: estHeight,
          priority,
          alwaysShow: Boolean(node.isSelected || (context.hasSearch && node.searchMatch) || node.isRoot),
        };
      });

      this._labelLodItems = labelData.map((d) => ({
        id: d.idKey,
        x: d.x,
        y: d.y,
        width: d.width,
        height: d.height,
        textAnchor: d.textAnchor,
        priority: d.priority,
        alwaysShow: d.alwaysShow,
      }));

      this._labelDomEntries = [];
      const labelGroup = graph
        .append("g")
        .attr("class", "labels")
        .style("pointer-events", "none")
        .selectAll("g")
        .data(labelData)
        .enter()
        .append("g")
        .attr("class", (d) => (d.emphasized ? "label-item label-emphasized" : "label-item"))
        .attr("data-node-id", (d) => d.idKey)
        .attr("transform", (d) => `translate(${d.x}, ${d.y})`)
        .attr("opacity", (d) => labelOpacity(d.node))
        .each((d, i, nodes) => {
          this._labelDomEntries.push({
            el: nodes[i],
            idKey: d.idKey,
            visible: true,
          });
        });

      // Subtle pill backing strictly for root, selected, or search-matched nodes;
      // clean halo typography on standard nodes eliminates box clutter.
      labelGroup
        .filter((d) => d.emphasized)
        .append("rect")
        .attr("x", (d) =>
          d.textAnchor === "end"
            ? -(d.width - 4)
            : d.textAnchor === "middle"
              ? -d.width / 2
              : -5,
        )
        .attr("y", -12.5)
        .attr("width", (d) => d.width)
        .attr("height", 18)
        .attr("rx", 6)
        .attr("fill", gtheme.labelBg)
        .attr("stroke", (d) => (d.node.isSelected ? "#f59e0b" : gtheme.labelStroke))
        .attr("stroke-width", (d) => (d.node.isSelected ? 1.2 : 0.8));

      labelGroup
        .append("text")
        .attr("x", 0)
        .attr("y", 0)
        .attr("text-anchor", (d) => d.textAnchor)
        .attr("font-size", (d) => d.fontSize)
        .attr("fill", (d) =>
          d.emphasized ? gtheme.labelTextStrong : gtheme.labelText,
        )
        .attr("font-weight", (d) => (d.emphasized ? 700 : 500))
        .attr("stroke", (d) => (d.emphasized ? "none" : gtheme.labelHalo))
        .attr("stroke-width", (d) => (d.emphasized ? 0 : 3.4))
        .attr("stroke-linejoin", "round")
        .style("paint-order", "stroke")
        .text((d) => d.text);
    },
    _renderHitAreas(graph, finalGraph, context) {
      const { setTooltipAccent } = context;
      graph
        .append("g")
        .attr("class", "node-hit-area")
        .selectAll("circle")
        .data(finalGraph.nodes)
        .enter()
        .append("circle")
        .attr("cx", (node) => node.x)
        .attr("cy", (node) => node.y)
        .attr("r", (node) => node.radius + 6)
        .attr("fill", "transparent")
        .style("cursor", "pointer")
        .on("mousemove", (_event, node) => {
          setTooltipAccent(node.color);
          this.showTooltip(node, _event);
        })
        .on("mouseleave", this.hideTooltip)
        .on("click", (_event, node) => {
          if (_event.shiftKey) {
            _event.stopPropagation();
            this.openNodeColorPicker(node.id, node.color);
            return;
          }
          if (_event.ctrlKey || _event.metaKey) {
            _event.stopPropagation();
            this.toggleMultiSelect(node.id);
            return;
          }
          if (this._pendingNodeClick) {
            window.clearTimeout(this._pendingNodeClick);
          }
          this._pendingNodeClick = window.setTimeout(() => {
            this._pendingNodeClick = null;
            this.selectGraphNode(node);
          }, 220);
        })
        .on("dblclick", (event, node) => {
          event.stopPropagation();
          if (this._pendingNodeClick) {
            window.clearTimeout(this._pendingNodeClick);
            this._pendingNodeClick = null;
          }
          this.toggleNodeCollapse(node.id);
        })
        .on("contextmenu", (event, node) => {
          event.preventDefault();
          event.stopPropagation();
          this.hideNode(node.id);
        })
        .call(
          d3
            .drag()
            .on("start", (event) => {
              event.sourceEvent.stopPropagation();
              this._setInteracting(true);
            })
            .on("drag", (event, node) => {
              event.sourceEvent.stopPropagation();
              const point = this.eventClientPoint(event);
              const localPoint = point ? this.clientPointToGraph(point) : null;
              if (!localPoint) {
                return;
              }
              const layout = this.currentLayout;
              if (!layout || !layout.parent) {
                this.nodePositionOverrides = {
                  ...this.nodePositionOverrides,
                  [node.id]: [localPoint.x, localPoint.y],
                };
                this.scheduleRedraw();
                return;
              }
              const oldX = this.nodePositionOverrides[node.id]?.[0] ?? node.x;
              const oldY = this.nodePositionOverrides[node.id]?.[1] ?? node.y;
              const newX = localPoint.x;
              const newY = localPoint.y;
              const dx = newX - oldX;
              const dy = newY - oldY;
              if (Math.abs(dx) < 0.5 && Math.abs(dy) < 0.5) {
                return;
              }
              const descendants = getDescendants(node.id, layout.parent);
              const overrides = { ...this.nodePositionOverrides };
              overrides[node.id] = [newX, newY];
              for (const childId of descendants) {
                const currentPos = this._getNodePosition(childId);
                if (currentPos) {
                  overrides[childId] = [currentPos[0] + dx, currentPos[1] + dy];
                }
              }
              this.nodePositionOverrides = overrides;
              this.scheduleRedraw();
            })
            .on("end", () => {
              this._setInteracting(false);
            }),
        );
    },
    drawGraph(rawNodes, rawEdges) {
      this.clearSvg();
      if (!rawNodes.length) {
        return;
      }
      const prepared = this._prepareGraphData(rawNodes, rawEdges);
      this._syncGraphState(prepared);
      const { finalGraph } = prepared;
      this._graphBounds = graphBounds(finalGraph.nodes);
      this._graphLabelWidth = this.showNodeLabels
        ? finalGraph.nodes.reduce(
            (widest, node) =>
              Math.max(
                widest,
                String(this.nodeLabelText(node) || "").length * 7 + 16,
              ),
            0,
          )
        : 0;
      if (this.analysisView !== "graph" || !this.$refs.svg) {
        return;
      }
      const scaffoldResult = this._createGraphScaffold();
      if (!scaffoldResult) {
        return;
      }
      const { svg, graph, ...scaffold } = scaffoldResult;
      const context = this._buildRenderContext(prepared, scaffold);
      this._renderEdgeGroup(graph, finalGraph, context);
      this._renderEdgeLabels(graph, finalGraph, context);
      this._renderHalos(graph, finalGraph, context);
      this._renderNodes(graph, finalGraph, context);
      this._renderHitAreas(graph, finalGraph, context);
      this._renderLabels(graph, finalGraph, context);
      this.updateSummary(
        finalGraph.nodes.length,
        finalGraph.edges.length,
        this.graphSource?.sample_count || rawNodes.length,
      );
      this._drawScaleBar(svg);
      this._drawSvgLegend(svg);
      this._applyLegendHover();
      this._applySemanticZoomLOD();
      if (!this.hasFittedCamera) {
        this.hasFittedCamera = true;
        this.$nextTick(() => {
          this.fitView();
        });
      }
    },
    changeLayoutMode() {
      // Each layout uses its own coordinate space (ring radii, tree depth,
      // GrapeTree node radii + gaps), so clear old layout overrides and refit.
      this.nodePositionOverrides = {};
      if (this.layoutMode !== "tree" && this.hiddenNonTreeEdges !== 0) {
        this.hiddenNonTreeEdges = 0;
      }
      this.redrawFromLastData();
      this.fitView();
    },
    redrawFromLastData() {
      if (
        !this.graphSource ||
        !Array.isArray(this.graphSource.nodes) ||
        !Array.isArray(this.graphSource.edges)
      ) {
        this.clearSvg();
        return;
      }
      this.drawGraph(this.graphSource.nodes, this.graphSource.edges);
    },
    debouncedRedraw() {
      clearTimeout(this._debounceTimer);
      this._debounceTimer = setTimeout(() => this.redrawFromLastData(), 50);
    },
    scheduleRedraw() {
      // Coalesce high-frequency drag/slider events into one redraw per frame.
      if (this._redrawRaf) {
        return;
      }
      this._redrawRaf = requestAnimationFrame(() => {
        this._redrawRaf = null;
        this.redrawFromLastData();
      });
    },
    dismissBuildError() {
      this.buildError = "";
      this.buildJob = dismissJobError(this.buildJob);
      if (this.statusKind === "error") {
        this.setStatusKey("idle", this.hasAnyResult ? "status.ready" : "status.idleLoadPrompt");
      }
    },
    _resetViewState(data, view) {
      this.stopTimeline();
      if (this._pendingNodeClick) {
        window.clearTimeout(this._pendingNodeClick);
        this._pendingNodeClick = null;
      }
      if (this._locusDiffAbort) {
        this._locusDiffAbort.abort();
        this._locusDiffAbort = null;
      }
      if (this._pairDetailAbort) {
        this._pairDetailAbort.abort();
        this._pairDetailAbort = null;
      }
      this.analysisView = view;
      this._hoverTooltipCache = null;
      this._activeGraphMemo = null;
      this._baseLayoutCache = {};
      this.lastData = data;
      this.currentRenderedGraph = null;
      this.currentEdgeWeightGraph = null;
      this.currentCollapseSourceGraph = null;
      this.currentLayout = null;
      this.metadataFields = data.metadata_fields || [];
      this.tableRows = data.table_rows || [];
      this.tableQuery = "";
      this.tableSelectionOnly = false;
      this.clusterFilter = "";
      this.heatmapLocusQuery = "";
      this.compareLeftLabel = "";
      this.compareRightLabel = "";
      this.locusDiff = null;
      this.locusDiffJob = createJobState();
      this.pairDetail = null;
      this.pairDetailOpen = false;
      this.pairDetailJob = createJobState();
      if (Array.isArray(data.suggested_color_fields)) {
        this.suggestedColorFields = data.suggested_color_fields;
      }
      // Node ids, thresholds, and category values are dataset-specific:
      // never carry collapse/hide/colour/filter/search state across a new result.
      this.manualRootId = null;
      this.nodePositionOverrides = {};
      this.collapsedNodes = {};
      this.collapseThreshold = 0;
      this.maxWeight = "";
      this.edgeWeightThreshold = 0;
      this.edgeWeightMax = 0;
      this.longBranchMode = "normal";
      this.longBranchThreshold = 0;
      this.viewFilterMode = "all";
      this.hiddenNodeIds = {};
      this.customNodeColors = {};
      this.nodeColorPickerTarget = null;
      this.hiddenLegendValues = {};
      this.legendSelectValue = "";
      this.hoveredLegendValue = null;
      this.svgLegendPos = null;
      this.nodeSearchQuery = "";
      this.nodeSearchActive = false;
      this.multiSelectedNodeIds = [];
      this.inspectedItem = null;
      this.pinnedInspection = false;
      this.profileDrawerRow = null;
      this.tableColumnsPopoverOpen = false;
      this.tableExpandedModalOpen = false;
      this.timelineField = "";
      this.timelineValue = 0;
      this.hiddenNonTreeEdges = 0;
      if (
        this.nodeLabelField &&
        this.nodeLabelField !== "cluster_id" &&
        !this.metadataFields.includes(this.nodeLabelField)
      ) {
        this.nodeLabelField = "";
      }
      if (this.shapeBy && !this.metadataFields.includes(this.shapeBy)) {
        this.shapeBy = "";
      }
      if (
        this.colorBy &&
        this.colorBy !== "cluster_id" &&
        !this.metadataFields.includes(this.colorBy)
      ) {
        this.colorBy = "";
      }
      if (!this.colorBy && data.default_color_field) {
        this.colorBy = data.default_color_field;
      }
    },
    async buildMst(targetView = "graph") {
      if (this.isBuilding) return;
      const resolvedView =
        typeof targetView === "string" && targetView ? targetView : "graph";
      const baseSig = this._currentBuildSignature("heatmap");
      const fullSig = this._currentBuildSignature("mst");
      this.buildJob = startJob(this.buildJob);
      const reqId = this.buildJob.requestId;
      if (this._buildAbort) this._buildAbort.abort();
      this._buildAbort = new AbortController();
      try {
        this.setStatusKey("ok", "status.buildingMst");
        const data = await fetchMst({
          tsv: this.tsvText,
          metadataTsv: this.metadataText,
          includeMissing: this.includeMissing,
          aggregateProfiles: this.aggregateProfiles,
          method: this.mstMethod,
          clusterThreshold: this.clusterThreshold,
          signal: this._buildAbort.signal,
        });
        if (this.buildJob.requestId !== reqId) return;

        this._resetViewState(data, resolvedView);
        const keepMatrix = Boolean(this._matrixInputKey && this._matrixInputKey === fullSig);
        const keepHeatmap = Boolean(this._heatmapInputKey && this._heatmapInputKey === baseSig);
        this._clearCrossViewArtifacts({ keepGraph: true, keepMatrix, keepHeatmap });
        this.graphData = data;
        this._graphInputKey = fullSig;
        this._graphBaseInputKey = baseSig;
        this.hasFittedCamera = false;
        if (this.edgeLengthModeAuto) {
          this.edgeLengthMode = this._autoEdgeLengthMode(data);
        }
        const nodeCount = (data.nodes || []).length;
        if (nodeCount > 1500) {
          if (this.showNodeLabels || this.showEdgeLabels) {
            this._autoLabelsDisabled = true;
          }
          this.showNodeLabels = false;
          this.labelMode = "off";
          this.showEdgeLabels = false;
        } else if (nodeCount > 400) {
          if (this.showEdgeLabels) {
            this._autoEdgeLabelsDisabled = true;
          }
          this.showEdgeLabels = false;
          if (this._autoLabelsDisabled) {
            this.showNodeLabels = true;
            this.labelMode = "auto";
            this._autoLabelsDisabled = false;
          }
        } else {
          if (this._autoLabelsDisabled) {
            this.showNodeLabels = true;
            this.labelMode = "auto";
            this.showEdgeLabels = true;
            this._autoLabelsDisabled = false;
            this._autoEdgeLabelsDisabled = false;
          } else if (this._autoEdgeLabelsDisabled) {
            this.showEdgeLabels = true;
            this._autoEdgeLabelsDisabled = false;
          }
        }
        this.clusterSummary = data.cluster_summary || [];
        this.heatmapLocusQuery = "";
        this.edgeWeightThreshold = this.maxWeight ? Number(this.maxWeight) : 0;
        if (resolvedView === "graph") {
          await this.$nextTick();
          this.redrawFromLastData();
          await this.$nextTick();
          this.fitView();
        } else {
          this.redrawFromLastData();
          this.updateSummary(
            (data.nodes || []).length,
            (data.edges || []).length,
            data.sample_count || (data.nodes || []).length,
          );
        }
        this.buildError = "";
        this.buildJob = finishJob(this.buildJob, reqId);
        this.setStatusKey(
          "ok",
          this.aggregateProfiles ? "status.mstProfileRendered" : "status.mstSampleRendered",
        );
      } catch (error) {
        if (isAbortError(error)) return;
        const msg = error.message || this.t("status.mstFailed");
        this.buildJob = failJob(this.buildJob, reqId, msg);
        this.buildError = msg;
        this.setStatus("error", msg);
        this.clearSvg();
      }
    },
    async buildDistanceMatrix() {
      if (this.isBuilding) return;
      const baseSig = this._currentBuildSignature("heatmap");
      const fullSig = this._currentBuildSignature("matrix");
      this.buildJob = startJob(this.buildJob);
      const reqId = this.buildJob.requestId;
      if (this._buildAbort) this._buildAbort.abort();
      this._buildAbort = new AbortController();
      try {
        this.setStatusKey("ok", "status.buildingMatrix");
        const data = await fetchDistanceMatrix({
          tsv: this.tsvText,
          metadataTsv: this.metadataText,
          includeMissing: this.includeMissing,
          aggregateProfiles: this.aggregateProfiles,
          clusterThreshold: this.clusterThreshold,
          signal: this._buildAbort.signal,
        });
        if (this.buildJob.requestId !== reqId) return;

        this._resetViewState(data, "matrix");
        const keepGraph = Boolean(this._graphInputKey && this._graphInputKey === fullSig);
        const keepHeatmap = Boolean(this._heatmapInputKey && this._heatmapInputKey === baseSig);
        this._clearCrossViewArtifacts({ keepGraph, keepMatrix: true, keepHeatmap });
        this.clusterSummary = data.cluster_summary || [];
        this.distanceMatrix = markRaw(data.matrix || []);
        this.matrixLabels = data.labels || [];
        this.matrixTableRows = data.table_rows || [];
        this._matrixInputKey = fullSig;
        this._matrixBaseInputKey = baseSig;
        this.clearSvg();
        this.updateSummary(this.matrixLabels.length, "-", this.matrixLabels.length);
        this.statsMeta = { kind: "matrix", size: this.matrixLabels.length };
        this.buildError = "";
        this.buildJob = finishJob(this.buildJob, reqId);
        this.setStatusKey("ok", "status.matrixRendered");
      } catch (error) {
        if (isAbortError(error)) return;
        const msg = error.message || this.t("status.matrixFailed");
        this.buildJob = failJob(this.buildJob, reqId, msg);
        this.buildError = msg;
        this.setStatus("error", msg);
        this.clearSvg();
      }
    },
    async buildAlleleHeatmap() {
      if (this.isBuilding) return;
      const baseSig = this._currentBuildSignature("heatmap");
      this.buildJob = startJob(this.buildJob);
      const reqId = this.buildJob.requestId;
      if (this._buildAbort) this._buildAbort.abort();
      this._buildAbort = new AbortController();
      try {
        this.setStatusKey("ok", "status.buildingHeatmap");
        const data = await fetchAlleleHeatmap({
          tsv: this.tsvText,
          metadataTsv: this.metadataText,
          aggregateProfiles: this.aggregateProfiles,
          signal: this._buildAbort.signal,
        });
        if (this.buildJob.requestId !== reqId) return;

        this._resetViewState(data, "heatmap");
        const keepGraph = Boolean(this._graphBaseInputKey && this._graphBaseInputKey === baseSig);
        const keepMatrix = Boolean(this._matrixBaseInputKey && this._matrixBaseInputKey === baseSig);
        this._clearCrossViewArtifacts({ keepGraph, keepMatrix, keepHeatmap: true });
        this.clusterSummary = [];
        this.heatmapLabels = data.labels || [];
        this.heatmapTableRows = data.table_rows || [];
        this.heatmapLoci = data.loci || [];
        this.heatmapCells = markRaw(data.cells || []);
        this.heatmapLocusQuery = "";
        this._heatmapInputKey = baseSig;
        this.clearSvg();
        this.updateSummary(this.heatmapLabels.length, "-", this.heatmapLabels.length);
        this.statsMeta = {
          kind: "heatmap",
          samples: this.heatmapLabels.length,
          loci: this.heatmapLoci.length,
        };
        this.buildError = "";
        this.buildJob = finishJob(this.buildJob, reqId);
        this.setStatusKey("ok", "status.heatmapRendered");
      } catch (error) {
        if (isAbortError(error)) return;
        const msg = error.message || this.t("status.heatmapFailed");
        this.buildJob = failJob(this.buildJob, reqId, msg);
        this.buildError = msg;
        this.setStatus("error", msg);
        this.clearSvg();
      }
    },
    resetSession() {
      if (!window.confirm(this.t("studio.resetConfirm"))) {
        return;
      }
      this.stopTimeline();
      this._abortPendingAnalysisRequests();
      if (this._pendingNodeClick) {
        window.clearTimeout(this._pendingNodeClick);
        this._pendingNodeClick = null;
      }
      this._datasetRevision = (this._datasetRevision || 0) + 1;
      this._graphInputKey = "";
      this._graphBaseInputKey = "";
      this._matrixInputKey = "";
      this._matrixBaseInputKey = "";
      this._heatmapInputKey = "";
      this._fitScale = null;
      this._hoverTooltipCache = null;
      this._activeGraphMemo = null;
      this._baseLayoutCache = {};
      this.buildJob = createJobState();
      this.locusDiffJob = createJobState();
      this.pairDetailJob = createJobState();
      this.tsvText = "";
      this.tsvFromFile = false;
      this.tsvFileName = "";
      this.metadataText = "";
      this.metadataFromFile = false;
      this.metadataFileName = "";
      this.alleleFastaText = "";
      this.alleleFastaFileName = "";
      this.isDemoAlleleFasta = false;
      this.pairDetail = null;
      this.pairDetailOpen = false;
      this.compareLeftTsv = "";
      this.compareRightTsv = "";
      this.compareLeftLabel = "";
      this.compareRightLabel = "";
      this.locusDiff = null;
      this.lastData = null;
      this.graphData = null;
      this.distanceMatrix = [];
      this.matrixLabels = [];
      this.matrixTableRows = [];
      this.heatmapLabels = [];
      this.heatmapTableRows = [];
      this.heatmapLoci = [];
      this.heatmapCells = [];
      this.heatmapLocusQuery = "";
      this.compareResultsSummary = null;
      this.compareResultRows = [];
      this.compareStatusFilter = "";
      this.clusterSummary = [];
      this.clusterFilter = "";
      this.tableRows = [];
      this.tableQuery = "";
      this.tableSelectionOnly = false;
      this.tableHiddenColumns = {};
      this.tableColumnsPopoverOpen = false;
      this.tableExpandedModalOpen = false;
      this.profileDrawerRow = null;
      this.metadataFields = [];
      this.suggestedColorFields = [];
      this.colorBy = "";
      this.shapeBy = "";
      this.nodeLabelField = "";
      this.currentLayout = null;
      this.currentRenderedGraph = null;
      this.currentEdgeWeightGraph = null;
      this.currentCollapseSourceGraph = null;
      this.legendItems = [];
      this.collapsedNodes = {};
      this.collapseThreshold = 0;
      this.maxWeight = "";
      this.edgeWeightThreshold = 0;
      this.edgeWeightMax = 0;
      this.longBranchMode = "normal";
      this.longBranchThreshold = 0;
      this.viewFilterMode = "all";
      this.hiddenNodeIds = {};
      this.customNodeColors = {};
      this.nodeColorPickerTarget = null;
      this.hiddenLegendValues = {};
      this.legendSelectValue = "";
      this.hoveredLegendValue = null;
      this.svgLegendPos = null;
      this.nodeSearchQuery = "";
      this.nodeSearchActive = false;
      this.multiSelectedNodeIds = [];
      this.inspectedItem = null;
      this.pinnedInspection = false;
      this.manualRootId = null;
      this.nodePositionOverrides = {};
      this.timelineField = "";
      this.timelineValue = 0;
      this.hiddenNonTreeEdges = 0;
      this.hasFittedCamera = false;
      this.buildError = "";
      this.analysisView = "graph";
      this.summary = { nodes: "-", edges: "-", metaFields: "-" };
      this.statsMeta = null;
      this.setStatusKey("idle", "status.idleLoadPrompt");
      this.clearSvg();
      for (const inputId of ["file-input", "metadata-file-input", "allele-fasta-file-input", "session-file-input"]) {
        const inputEl = document.getElementById(inputId);
        if (inputEl) {
          inputEl.value = "";
        }
      }
    },
    openCompareWorkflow() {
      this.sidebarCollapsed = false;
      this.sidebarTab = "data";
      this.dataSubTab = "compare";
      this.$nextTick(() => {
        const leftInput = document.getElementById("compare-left-tsv");
        if (leftInput) {
          leftInput.focus();
        }
      });
    },
    async compareResults() {
      if (this.isBuilding) return;
      this.buildJob = startJob(this.buildJob);
      const reqId = this.buildJob.requestId;
      if (this._buildAbort) this._buildAbort.abort();
      this._buildAbort = new AbortController();
      try {
        this.setStatusKey("ok", "status.comparingResults");
        const data = await fetchCompareResults({
          leftTsv: this.compareLeftTsv,
          rightTsv: this.compareRightTsv,
          signal: this._buildAbort.signal,
        });
        if (this.buildJob.requestId !== reqId) return;

        this.analysisView = "compare";
        this.currentRenderedGraph = null;
        this.currentEdgeWeightGraph = null;
        this.currentCollapseSourceGraph = null;
        this.compareResultsSummary = data.summary;
        this.compareResultRows = data.rows || [];
        this.compareStatusFilter = "";
        this.clearSvg();
        this.statsMeta = { kind: "compare", count: data.rows.length };
        this.buildError = "";
        this.buildJob = finishJob(this.buildJob, reqId);
        this.setStatusKey("ok", "status.compareRendered");
      } catch (error) {
        if (isAbortError(error)) return;
        const msg = error.message || this.t("status.compareFailed");
        this.buildJob = failJob(this.buildJob, reqId, msg);
        this.buildError = msg;
        this.setStatus("error", msg);
      }
    },
    _scheduleZoomSettle() {
      if (this._zoomSettleTimer) {
        clearTimeout(this._zoomSettleTimer);
      }
      this._zoomSettleTimer = setTimeout(() => {
        this._zoomSettleTimer = null;
        if (!this.dragging) {
          this._setInteracting(false);
        }
        this.view.scale = this._cam.scale;
        this.view.tx = this._cam.tx;
        this.view.ty = this._cam.ty;
        const svg = this.$refs.svg;
        if (svg) {
          this._drawScaleBar(svg);
        }
        this._applySemanticZoomLOD();
      }, 120);
    },
    _minZoomScale() {
      const fitScale = Number(this._fitScale);
      const floor = Number.isFinite(fitScale) && fitScale > 0
        ? Math.min(0.02, fitScale * 0.5)
        : 0.02;
      return Math.max(0.001, floor);
    },
    handleWheel(event) {
      event.preventDefault();
      if (!this.graphGroup) {
        return;
      }
      if (this.tooltip.visible) {
        this.tooltip.visible = false;
      }
      this._setInteracting(true);
      const point = this.eventClientPoint(event);
      const svgPoint = point ? this.clientPointToSvg(point, true) : null;
      const multiplier = event.deltaY < 0 ? 1.12 : 0.89;
      const oldScale = this._cam.scale || this.view.scale || 1;
      const minScale = Math.min(this._minZoomScale(), oldScale);
      const newScale = Math.min(8, Math.max(minScale, oldScale * multiplier));
      if (svgPoint && newScale !== oldScale) {
        const scaleRatio = newScale / oldScale;
        this._cam.tx = svgPoint.x - (svgPoint.x - this._cam.tx) * scaleRatio;
        this._cam.ty = svgPoint.y - (svgPoint.y - this._cam.ty) * scaleRatio;
      }
      this._cam.scale = newScale;
      if (!this._zoomRaf) {
        this._zoomRaf = requestAnimationFrame(() => {
          this._zoomRaf = null;
          this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
        });
      }
      this._scheduleZoomSettle();
    },
    zoomIn() {
      if (!this.graphGroup) return;
      const oldScale = this._cam.scale || this.view.scale || 1;
      const newScale = Math.min(8, oldScale * 1.25);
      if (newScale === oldScale) return;
      const cx = 700, cy = 450;
      const ratio = newScale / oldScale;
      this.view.tx = cx - (cx - this._cam.tx) * ratio;
      this.view.ty = cy - (cy - this._cam.ty) * ratio;
      this.view.scale = newScale;
      this.applyViewTransform();
    },
    zoomOut() {
      if (!this.graphGroup) return;
      const oldScale = this._cam.scale || this.view.scale || 1;
      const minScale = Math.min(this._minZoomScale(), oldScale);
      const newScale = Math.max(minScale, oldScale * 0.8);
      if (newScale === oldScale) return;
      const cx = 700, cy = 450;
      const ratio = newScale / oldScale;
      this.view.tx = cx - (cx - this._cam.tx) * ratio;
      this.view.ty = cy - (cy - this._cam.ty) * ratio;
      this.view.scale = newScale;
      this.applyViewTransform();
    },
    onMouseDown(event) {
      const point = this.eventClientPoint(event);
      // Refresh inverse CTM once at gesture start so mousemove never flushes layout.
      const svgPoint = point ? this.clientPointToSvg(point, false) : null;
      if (!svgPoint) {
        return;
      }
      const start = {
        x: svgPoint.x,
        y: svgPoint.y,
        tx: this._cam.tx,
        ty: this._cam.ty,
      };
      this._gesture = beginPanGesture(start);
      this.dragging = true;
      this.dragStart = start;
      this.$refs.canvas?.classList.add("dragging");
      this._setInteracting(true);
      if (this.tooltip.visible) {
        this.tooltip.visible = false;
      }
    },
    onMouseMove(event) {
      if (this._gesture?.kind !== "pan" || !this.dragStart) {
        return;
      }
      const point = this.eventClientPoint(event);
      const svgPoint = point ? this.clientPointToSvg(point, true) : null;
      if (!svgPoint) {
        return;
      }
      this._cam.tx = this.dragStart.tx + (svgPoint.x - this.dragStart.x);
      this._cam.ty = this.dragStart.ty + (svgPoint.y - this.dragStart.y);
      if (!this._dragRaf) {
        this._dragRaf = requestAnimationFrame(() => {
          this._dragRaf = null;
          // Pure SVG transform mutation: zero Vue reactivity, zero scale-bar
          // DOM churn, and zero LOD recalculation during pan!
          this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
        });
      }
    },
    onMouseUp() {
      if (this._gesture?.kind !== "pan" && !this.dragging) {
        return;
      }
      this._gesture = endGesture();
      this.dragging = false;
      this.dragStart = null;
      if (this._dragRaf) {
        cancelAnimationFrame(this._dragRaf);
        this._dragRaf = null;
      }
      this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
      this.view.tx = this._cam.tx;
      this.view.ty = this._cam.ty;
      const canvas = this.$refs.canvas;
      if (canvas) {
        canvas.classList.remove("dragging");
      }
      if (!this._zoomSettleTimer) {
        this._setInteracting(false);
      }
    },
    onTouchStart(event) {
      if (!this.graphGroup) return;
      if (event.touches.length === 1) {
        event.preventDefault();
        const point = this.eventClientPoint(event);
        const svgPoint = point ? this.clientPointToSvg(point, false) : null;
        if (!svgPoint) return;
        const start = { x: svgPoint.x, y: svgPoint.y, tx: this._cam.tx, ty: this._cam.ty };
        this._gesture = beginPanGesture(start);
        this.dragging = true;
        this.dragStart = start;
        this.$refs.canvas?.classList.add("dragging");
        this._setInteracting(true);
        if (this.tooltip.visible) {
          this.tooltip.visible = false;
        }
      } else if (event.touches.length === 2) {
        event.preventDefault();
        if (this._dragRaf) {
          cancelAnimationFrame(this._dragRaf);
          this._dragRaf = null;
        }
        this.dragging = false;
        this.dragStart = null;
        this._setInteracting(true);
        const t0 = event.touches[0], t1 = event.touches[1];
        this._gesture = beginPinchGesture({
          dist: Math.hypot(t1.clientX - t0.clientX, t1.clientY - t0.clientY),
          scale: this._cam.scale,
          tx: this._cam.tx,
          ty: this._cam.ty,
          cx: (t0.clientX + t1.clientX) / 2,
          cy: (t0.clientY + t1.clientY) / 2,
        });
      }
    },
    onTouchMove(event) {
      if (event.touches.length === 1 && this._gesture?.kind === "pan" && this.dragStart) {
        event.preventDefault();
        const point = this.eventClientPoint(event);
        const svgPoint = point ? this.clientPointToSvg(point, true) : null;
        if (!svgPoint) return;
        this._cam.tx = this.dragStart.tx + (svgPoint.x - this.dragStart.x);
        this._cam.ty = this.dragStart.ty + (svgPoint.y - this.dragStart.y);
        if (!this._dragRaf) {
          this._dragRaf = requestAnimationFrame(() => {
            this._dragRaf = null;
            this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
          });
        }
      } else if (event.touches.length === 2 && this._gesture?.kind === "pinch") {
        event.preventDefault();
        const pinch = this._gesture.start;
        const t0 = event.touches[0], t1 = event.touches[1];
        const dist = Math.hypot(t1.clientX - t0.clientX, t1.clientY - t0.clientY);
        const ratio = dist / (pinch.dist || 1);
        const baseScale = pinch.scale || 1;
        const minScale = Math.min(this._minZoomScale(), baseScale);
        const newScale = Math.min(8, Math.max(minScale, baseScale * ratio));
        const svgPoint = this.clientPointToSvg({ x: pinch.cx, y: pinch.cy }, true);
        if (svgPoint) {
          const scaleRatio = newScale / baseScale;
          this._cam.tx = svgPoint.x - (svgPoint.x - pinch.tx) * scaleRatio;
          this._cam.ty = svgPoint.y - (svgPoint.y - pinch.ty) * scaleRatio;
        }
        this._cam.scale = newScale;
        if (!this._zoomRaf) {
          this._zoomRaf = requestAnimationFrame(() => {
            this._zoomRaf = null;
            this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
          });
        }
        this._scheduleZoomSettle();
      }
    },
    onTouchEnd(event) {
      if (event.touches.length < 2 && this._gesture?.kind === "pinch") {
        this._gesture = endGesture();
      }
      if (event.touches.length === 0) {
        const wasActive = this._gesture?.kind !== "idle" || this.dragging;
        this._gesture = endGesture();
        this.dragging = false;
        this.dragStart = null;
        if (this._dragRaf) {
          cancelAnimationFrame(this._dragRaf);
          this._dragRaf = null;
        }
        if (wasActive) {
          this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
          this.view.tx = this._cam.tx;
          this.view.ty = this._cam.ty;
          this.view.scale = this._cam.scale;
        }
        this.$refs.canvas?.classList.remove("dragging");
        if (!this._zoomSettleTimer) {
          this._setInteracting(false);
        }
      }
    },
    _downloadBlob(filename, blob) {
      const url = URL.createObjectURL(blob);
      const anchor = document.createElement("a");
      anchor.href = url;
      anchor.download = filename;
      document.body.appendChild(anchor);
      anchor.click();
      anchor.remove();
      URL.revokeObjectURL(url);
    },
    exportSvg() {
      const svg = this.$refs.svg;
      if (!svg) {
        this.setStatus(
          "error",
          this.locale === "zh"
            ? "请先构建拓扑图再导出 SVG"
            : "Build a graph before exporting SVG",
        );
        return;
      }
      try {
        const raw = new XMLSerializer().serializeToString(svg);
        const content = `<?xml version="1.0" encoding="UTF-8"?>\n${raw}`;
        this._downloadBlob("gmlst_mst.svg", new Blob([content], { type: "image/svg+xml;charset=utf-8" }));
        this.setStatusKey("ok", "status.svgExported");
      } catch (error) {
        const detail = error instanceof Error ? error.message : "";
        this.setStatus(
          "error",
          this.locale === "zh"
            ? `SVG 导出失败${detail ? `：${detail}` : ""}`
            : `SVG export failed${detail ? `: ${detail}` : ""}`,
        );
      }
    },
    async exportPng(scale = 2) {
      const svg = this.$refs.svg;
      if (!svg) {
        this.setStatusKey("error", "status.needGraphPng");
        return;
      }
      const pngErrorMsg = (detail) =>
        this.locale === "zh"
          ? `PNG 导出失败${detail ? `：${detail}` : ""}`
          : `PNG export failed${detail ? `: ${detail}` : ""}`;
      try {
        const bbox = svg.getBoundingClientRect();
        const safeScale = Number.isFinite(Number(scale)) && Number(scale) > 0 ? Number(scale) : 2;
        const width = Math.ceil(bbox.width);
        const height = Math.ceil(bbox.height);
        if (!Number.isFinite(width) || !Number.isFinite(height) || width <= 0 || height <= 0) {
          this.setStatus(
            "error",
            pngErrorMsg(this.locale === "zh" ? "画布尺寸无效" : "invalid canvas dimensions"),
          );
          return;
        }
        const raw = new XMLSerializer().serializeToString(svg);
        const svgUrl = `data:image/svg+xml;charset=utf-8,${encodeURIComponent(raw)}`;
        const img = new Image();
        await new Promise((resolve, reject) => {
          img.onload = resolve;
          img.onerror = () => reject(new Error(
            this.locale === "zh" ? "无法渲染 SVG 图像" : "could not render SVG image",
          ));
          img.src = svgUrl;
        });
        const canvas = document.createElement("canvas");
        canvas.width = width * safeScale;
        canvas.height = height * safeScale;
        const ctx = canvas.getContext("2d");
        if (!ctx) {
          this.setStatus(
            "error",
            pngErrorMsg(this.locale === "zh" ? "无法初始化画布上下文" : "canvas context unavailable"),
          );
          return;
        }
        ctx.fillStyle = getComputedStyle(document.documentElement)
          .getPropertyValue("--graph-bg")
          .trim() || "#ffffff";
        ctx.fillRect(0, 0, canvas.width, canvas.height);
        ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
        const blob = await new Promise((resolve) => {
          canvas.toBlob(resolve, "image/png");
        });
        if (!blob) {
          this.setStatus(
            "error",
            pngErrorMsg(this.locale === "zh" ? "无法生成图像数据" : "could not encode image"),
          );
          return;
        }
        this._downloadBlob("gmlst_mst.png", blob);
        this.setStatusKey("ok", "status.pngExported");
      } catch (error) {
        const detail = error instanceof Error ? error.message : "";
        this.setStatus("error", pngErrorMsg(detail));
      }
    },
    downloadJson(filename, payload) {
      this._downloadBlob(
        filename,
        new Blob([JSON.stringify(payload, null, 2)], { type: "application/json;charset=utf-8" }),
      );
    },
    exportNewick() {
      if (!this.currentLayout || !this.currentRenderedGraph) {
        this.setStatusKey("error", "status.needGraphNewick");
        return;
      }
      const newick = buildNewickString(this.currentLayout, this.currentRenderedGraph);
      if (!newick) {
        this.setStatusKey("error", "status.noRootNewick");
        return;
      }
      this._downloadBlob("gmlst_tree.nwk", newickBlob(newick));
      this.setStatusKey("ok", "status.newickExported");
    },
    exportGraphJson() {
      if (!this.graphSource || !this.currentRenderedGraph) {
        this.setStatusKey("error", "status.needGraphJson");
        return;
      }
      this.downloadJson(
        "gmlst_graph.json",
        buildGraphJsonPayload(
          this.graphSource.export?.schema_version,
          this.currentRenderedGraph,
        ),
      );
      this.setStatusKey("ok", "status.graphJsonExported");
    },
    exportTableTsv() {
      if (!this.filteredTableRows.length) {
        this.setStatusKey("error", "status.needGraphTable");
        return;
      }
      this._downloadBlob("gmlst_table.tsv", new Blob([tableRowsToTsv(this.filteredTableRows, this.tableColumns)], {
        type: "text/tab-separated-values;charset=utf-8",
      }));
      this.setStatusKey("ok", "status.tableTsvExported");
    },
    matrixTitle(rowLabel, colLabel, value) {
      return matrixCellTitle(rowLabel, colLabel, value);
    },
    heatmapClass(state) {
      return heatmapCellClass(state);
    },
    async compareLoci() {
      if (!this.compareLeftLabel || !this.compareRightLabel) {
        this.setStatusKey("error", "status.chooseTwoSamples");
        return;
      }
      this.locusDiffJob = startJob(this.locusDiffJob);
      const reqId = this.locusDiffJob.requestId;
      if (this._locusDiffAbort) this._locusDiffAbort.abort();
      this._locusDiffAbort = new AbortController();
      try {
        const data = await fetchCompareLoci({
          tsv: this.tsvText,
          metadataTsv: this.metadataText,
          includeMissing: this.includeMissing,
          leftLabel: this.compareLeftLabel,
          rightLabel: this.compareRightLabel,
          signal: this._locusDiffAbort.signal,
        });
        if (this.locusDiffJob.requestId !== reqId) return;
        this.locusDiff = data;
        this.locusDiffJob = finishJob(this.locusDiffJob, reqId);
        this.setStatusKey("ok", "status.locusDiffReady");
      } catch (error) {
        if (isAbortError(error)) return;
        const msg = error.message || this.t("status.compareLociFailed");
        this.locusDiffJob = failJob(this.locusDiffJob, reqId, msg);
        this.setStatus("error", msg);
      }
    },
    selectSampleForCompare(label) {
      const next = nextCompareSelection(
        this.compareLeftLabel,
        this.compareRightLabel,
        label,
      );
      this.compareLeftLabel = next.left;
      this.compareRightLabel = next.right;
    },
    async triggerCompareFromSample(label) {
      this.selectSampleForCompare(label);
      if (this.compareLeftLabel && this.compareRightLabel) {
        await this.compareLoci();
      }
    },
    async triggerCompareFromPair(leftLabel, rightLabel) {
      const payload = compareRequestFromSelection(leftLabel, rightLabel);
      if (!payload) {
        return;
      }
      this.compareLeftLabel = payload.left_label;
      this.compareRightLabel = payload.right_label;
      await this.compareLoci();
    },
    async inspectPairDetail(leftLabel, rightLabel, { focusLocus = "" } = {}) {
      if (!leftLabel || !rightLabel || leftLabel === rightLabel) {
        return;
      }
      this.compareLeftLabel = leftLabel;
      this.compareRightLabel = rightLabel;
      this.pairDetailOpen = true;
      this.pairDetailJob = startJob(this.pairDetailJob);
      const reqId = this.pairDetailJob.requestId;
      if (this._pairDetailAbort) this._pairDetailAbort.abort();
      this._pairDetailAbort = new AbortController();
      try {
        const data = await fetchPairDetail({
          tsv: this.tsvText,
          metadataTsv: this.metadataText,
          includeMissing: this.includeMissing,
          aggregateProfiles: this.aggregateProfiles,
          leftLabel,
          rightLabel,
          scheme: this.selectedSequenceScheme,
          alleleFasta: this.alleleFastaText,
          focusLocus,
          signal: this._pairDetailAbort.signal,
        });
        if (this.pairDetailJob.requestId !== reqId) return;
        this.pairDetail = data;
        if (Array.isArray(data.available_schemes)) {
          this.availableSchemes = data.available_schemes;
        }
        this.pairDetailJob = finishJob(this.pairDetailJob, reqId);
        this.setStatusKey("ok", "status.pairDiffReady", {
          left: data.left_label,
          right: data.right_label,
          distance: data.summary.distance,
        });
      } catch (error) {
        if (isAbortError(error)) return;
        const msg = error.message || this.t("status.pairDetailFailed");
        this.pairDetailJob = failJob(this.pairDetailJob, reqId, msg);
        this.setStatus("error", msg);
      }
    },
    onPairSelectScheme(schemeId) {
      this.selectedSequenceScheme = schemeId;
      if (this.pairDetailOpen && this.compareLeftLabel && this.compareRightLabel) {
        this.inspectPairDetail(this.compareLeftLabel, this.compareRightLabel);
      }
    },
    onPairUploadFasta(text, fileName) {
      this.alleleFastaText = text || "";
      this.alleleFastaFileName = fileName || "custom_alleles.fasta";
      this.isDemoAlleleFasta = false;
      if (this.pairDetailOpen && this.compareLeftLabel && this.compareRightLabel) {
        this.inspectPairDetail(this.compareLeftLabel, this.compareRightLabel);
      }
    },
    onPairClearFasta() {
      this.alleleFastaText = "";
      this.alleleFastaFileName = "";
      this.isDemoAlleleFasta = false;
      if (this.pairDetailOpen && this.compareLeftLabel && this.compareRightLabel) {
        this.inspectPairDetail(this.compareLeftLabel, this.compareRightLabel);
      }
    },
    onPairFocusLocus(locus) {
      if (this.compareLeftLabel && this.compareRightLabel && locus) {
        this.inspectPairDetail(this.compareLeftLabel, this.compareRightLabel, { focusLocus: locus });
      }
    },
    exportCompareJson() {
      if (!this.locusDiff) {
        this.setStatusKey("error", "status.needCompareJson");
        return;
      }
      this._downloadBlob("gmlst_locus_diff.json", new Blob([comparePayloadToJson(this.locusDiff)], {
        type: "application/json;charset=utf-8",
      }));
      this.setStatusKey("ok", "status.compareJsonExported");
    },
    fillCompareFromPair(leftLabel, rightLabel) {
      const next = compareSelectionFromPair(
        this.compareLeftLabel,
        this.compareRightLabel,
        leftLabel,
        rightLabel,
      );
      this.compareLeftLabel = next.left;
      this.compareRightLabel = next.right;
    },
    exportHeatmapTsv() {
      const base = this.filteredHeatmapBaseView;
      const lociView = filterAlleleHeatmapLoci(
        base.loci,
        base.cells,
        this.heatmapLocusQuery,
      );
      const labels = base.labels;
      if (!labels.length || !lociView.loci.length) {
        this.setStatusKey("error", "status.needHeatmapTsv");
        return;
      }
      this._downloadBlob("gmlst_heatmap.tsv", new Blob([heatmapToTsv(labels, lociView.loci, lociView.cells)], {
        type: "text/tab-separated-values;charset=utf-8",
      }));
      this.setStatusKey("ok", "status.heatmapTsvExported");
    },
    exportHeatmapJson() {
      const base = this.filteredHeatmapBaseView;
      const lociView = filterAlleleHeatmapLoci(
        base.loci,
        base.cells,
        this.heatmapLocusQuery,
      );
      const labels = base.labels;
      if (!labels.length || !lociView.loci.length) {
        this.setStatusKey("error", "status.needHeatmapJson");
        return;
      }
      this._downloadBlob("gmlst_heatmap.json", new Blob(
        [heatmapPayloadToJson({ labels, loci: lociView.loci, cells: lociView.cells })],
        { type: "application/json;charset=utf-8" },
      ));
      this.setStatusKey("ok", "status.heatmapJsonExported");
    },
    exportSessionJson() {
      if (!this.graphSource) {
        this.setStatusKey("error", "status.needGraphSession");
        return;
      }
      this.downloadJson("gmlst_session.json", buildSessionJsonPayload(this));
      this.setStatusKey("ok", "status.sessionJsonExported");
    },
  },
};
</script>

<template>
  <div class="app-root">
    <header class="topbar card">
      <div class="topbar-brand">
        <h1>{{ title }}</h1>
        <p class="topbar-subtitle">{{ t("topbar.subtitle") }}</p>
      </div>
      <nav class="view-tabs" :aria-label="t('topbar.viewSwitcherAria')">
        <button
          v-for="tab in viewTabs"
          :key="tab.id"
          class="view-tab"
          :class="{
            active: analysisView === tab.id,
            'is-unbuilt': !viewAvailable(tab.id) || !isViewBuilt(tab.id),
          }"
          :aria-label="tab.label"
          :aria-pressed="String(analysisView === tab.id)"
          :disabled="!viewAvailable(tab.id)"
          :title="viewBuildHint(tab.id)"
          type="button"
          @click="switchAnalysisView(tab.id)"
        >
          <svg viewBox="0 0 16 16" fill="none" aria-hidden="true">
            <template v-if="tab.id === 'graph'">
              <path
                d="M4 4.5 8 8l4-4"
                stroke="currentColor"
                stroke-width="1.5"
                stroke-linecap="round"
                stroke-linejoin="round"
              />
              <path
                d="M8 8 4 11.5"
                stroke="currentColor"
                stroke-width="1.5"
                stroke-linecap="round"
                stroke-linejoin="round"
              />
              <circle cx="4" cy="4.5" r="1.5" stroke="currentColor" stroke-width="1.5" />
              <circle cx="8" cy="8" r="1.5" stroke="currentColor" stroke-width="1.5" />
              <circle cx="12" cy="4" r="1.5" stroke="currentColor" stroke-width="1.5" />
              <circle cx="4" cy="11.5" r="1.5" stroke="currentColor" stroke-width="1.5" />
            </template>
            <template v-else-if="tab.id === 'matrix'">
              <rect
                x="2.5"
                y="2.5"
                width="4"
                height="4"
                rx="0.75"
                stroke="currentColor"
                stroke-width="1.5"
              />
              <rect
                x="9.5"
                y="2.5"
                width="4"
                height="4"
                rx="0.75"
                stroke="currentColor"
                stroke-width="1.5"
              />
              <rect
                x="2.5"
                y="9.5"
                width="4"
                height="4"
                rx="0.75"
                stroke="currentColor"
                stroke-width="1.5"
              />
              <rect
                x="9.5"
                y="9.5"
                width="4"
                height="4"
                rx="0.75"
                stroke="currentColor"
                stroke-width="1.5"
              />
            </template>
            <template v-else-if="tab.id === 'heatmap'">
              <rect x="2" y="2.5" width="3.25" height="4" rx="0.75" fill="currentColor" opacity="0.35" />
              <rect x="6.375" y="2.5" width="3.25" height="4" rx="0.75" fill="currentColor" opacity="0.65" />
              <rect x="10.75" y="2.5" width="3.25" height="4" rx="0.75" fill="currentColor" />
              <rect x="2" y="9.5" width="3.25" height="4" rx="0.75" fill="currentColor" opacity="0.2" />
              <rect x="6.375" y="9.5" width="3.25" height="4" rx="0.75" fill="currentColor" opacity="0.5" />
              <rect x="10.75" y="9.5" width="3.25" height="4" rx="0.75" fill="currentColor" opacity="0.82" />
            </template>
            <template v-else-if="tab.id === 'summary'">
              <rect x="2" y="2.5" width="12" height="2.5" rx="1.25" fill="currentColor" opacity="0.3" />
              <rect x="2" y="6.5" width="9" height="2.5" rx="1.25" fill="currentColor" opacity="0.5" />
              <rect x="2" y="10.5" width="11" height="2.5" rx="1.25" fill="currentColor" opacity="0.7" />
            </template>
            <template v-else-if="tab.id === 'stats'">
              <path d="M3 13.5 3 9 6.5 9 6.5 13.5" stroke="currentColor" stroke-width="1.4" fill="none" />
              <path d="M6.75 13.5 6.75 3.5 10.25 3.5 10.25 13.5" stroke="currentColor" stroke-width="1.4" fill="none" />
              <path d="M10.5 13.5 10.5 6.5 14 6.5 14 13.5" stroke="currentColor" stroke-width="1.4" fill="none" />
            </template>
            <template v-else>
              <rect
                x="2.5"
                y="4"
                width="7"
                height="8"
                rx="1"
                stroke="currentColor"
                stroke-width="1.5"
              />
              <rect
                x="6.5"
                y="2.5"
                width="7"
                height="8"
                rx="1"
                stroke="currentColor"
                stroke-width="1.5"
              />
            </template>
          </svg>
          <span>{{ tab.label }}</span>
        </button>
      </nav>
      <div class="topbar-actions">
        <span class="status-pill" :class="statusKindClass">{{ displayStatusMessage }}</span>
        <div class="lang-switch" role="group" :aria-label="t('topbar.langSwitchAria')">
          <button
            type="button"
            class="lang-switch-btn"
            data-lang="zh"
            :class="{ active: locale === 'zh' }"
            :aria-pressed="String(locale === 'zh')"
            @click="setLocale('zh')"
          >中文</button>
          <button
            type="button"
            class="lang-switch-btn"
            data-lang="en"
            :class="{ active: locale === 'en' }"
            :aria-pressed="String(locale === 'en')"
            @click="setLocale('en')"
          >EN</button>
        </div>
        <button
          class="theme-toggle"
          :aria-label="t('topbar.themeAria', { mode: themeLabel })"
          :title="t('topbar.themeTitle', { mode: themeLabel })"
          type="button"
          @click="cycleTheme"
        >
          <svg v-if="theme === 'light'" viewBox="0 0 20 20" fill="currentColor" width="16" height="16" aria-hidden="true">
            <path d="M10 2a1 1 0 011 1v1a1 1 0 11-2 0V3a1 1 0 011-1zm4.95 2.05a1 1 0 010 1.41l-.7.7a1 1 0 11-1.42-1.4l.71-.71a1 1 0 011.41 0zM18 10a1 1 0 01-1 1h-1a1 1 0 110-2h1a1 1 0 011 1zm-3.05 4.95a1 1 0 01-1.41 0l-.71-.7a1 1 0 111.42-1.42l.7.71a1 1 0 010 1.41zM10 16a1 1 0 011 1v1a1 1 0 11-2 0v-1a1 1 0 011-1zm-4.95-1.05a1 1 0 010 1.41 1 1 0 01-1.41 0l-.71-.7a1 1 0 111.42-1.42l.7.71zM2 10a1 1 0 011-1h1a1 1 0 110 2H3a1 1 0 01-1-1zm1.05-5.66a1 1 0 011.41 0l.71.71A1 1 0 013.75 6.34l-.7-.7a1 1 0 010-1.3zM10 6a4 4 0 100 8 4 4 0 000-8z"/>
          </svg>
          <svg v-else-if="theme === 'dark'" viewBox="0 0 20 20" fill="currentColor" width="16" height="16" aria-hidden="true">
            <path d="M17.293 13.293A8 8 0 016.707 2.707a8.001 8.001 0 1010.586 10.586z"/>
          </svg>
          <svg v-else viewBox="0 0 20 20" fill="currentColor" width="16" height="16" aria-hidden="true">
            <path d="M10 2a8 8 0 100 16 8 8 0 000-16zm1 2.07A6 6 0 0111 15.93V4.07z"/>
          </svg>
        </button>
        <button
          class="theme-toggle"
          :aria-label="isFullscreen ? t('topbar.fullscreenExit') : t('topbar.fullscreenEnter')"
          :title="isFullscreen ? t('topbar.fullscreenExitTitle') : t('topbar.fullscreenEnter')"
          type="button"
          @click="toggleFullscreen"
        >
          <svg viewBox="0 0 20 20" fill="currentColor" width="16" height="16" aria-hidden="true">
            <path v-if="!isFullscreen" d="M3 3h5v2H5v3H3V3zm9 0h5v5h-2V5h-3V3zM3 12h2v3h3v2H3v-5zm12 3v-3h2v5h-5v-2h3z"/>
            <path v-else d="M7 3v4H3V5h2V3h2zm6 0h2v2h2v2h-4V3zM3 13h4v4H5v-2H3v-2zm12 0h2v2h-2v2h-2v-4h2z"/>
          </svg>
        </button>
      </div>
    </header>

    <main class="layout" :class="{ 'sidebar-collapsed': sidebarCollapsed }">
      <aside class="sidebar card" :class="{ collapsed: sidebarCollapsed }" :aria-label="t('rail.studioAria')">
        <nav class="studio-rail" role="tablist" aria-orientation="vertical" :aria-label="t('rail.panelsAria')">
          <button
            type="button"
            role="tab"
            class="rail-btn"
            data-rail="data"
            :class="{ active: !sidebarCollapsed && sidebarTab === 'data' }"
            :aria-selected="String(!sidebarCollapsed && sidebarTab === 'data')"
            :title="t('rail.dataTitle')"
            @click="selectSidebarTab('data')"
          >
            <span v-if="hasProfileInput" class="rail-dot" aria-hidden="true"></span>
            <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <ellipse cx="10" cy="5" rx="6.5" ry="2.5" />
              <path d="M3.5 5v5c0 1.38 2.91 2.5 6.5 2.5s6.5-1.12 6.5-2.5V5" />
              <path d="M3.5 10v5c0 1.38 2.91 2.5 6.5 2.5s6.5-1.12 6.5-2.5v-5" />
            </svg>
            <span class="rail-label">{{ t("rail.data") }}</span>
          </button>

          <button
            type="button"
            role="tab"
            class="rail-btn"
            data-rail="style"
            :class="{ active: !sidebarCollapsed && sidebarTab === 'style', muted: !lastData }"
            :aria-selected="String(!sidebarCollapsed && sidebarTab === 'style')"
            :title="t('rail.styleTitle')"
            @click="selectSidebarTab('style')"
          >
            <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <circle cx="10" cy="10" r="7" />
              <circle cx="7.2" cy="8.2" r="1.1" fill="currentColor" stroke="none" />
              <circle cx="10.4" cy="6.6" r="1.1" fill="currentColor" stroke="none" />
              <circle cx="13.2" cy="8.8" r="1.1" fill="currentColor" stroke="none" />
              <path d="M12.2 13.5a1.8 1.8 0 0 0 1.8 1.8h.8" />
            </svg>
            <span class="rail-label">{{ t("rail.style") }}</span>
          </button>

          <button
            type="button"
            role="tab"
            class="rail-btn"
            data-rail="topology"
            :class="{ active: !sidebarCollapsed && sidebarTab === 'topology', muted: !hasGraphData }"
            :aria-selected="String(!sidebarCollapsed && sidebarTab === 'topology')"
            :title="t('rail.topologyTitle')"
            @click="selectSidebarTab('topology')"
          >
            <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <circle cx="4.5" cy="10" r="2" />
              <circle cx="14.5" cy="5" r="2" />
              <circle cx="14.5" cy="10" r="2" />
              <circle cx="14.5" cy="15" r="2" />
              <path d="M6.5 10H12.5M9.5 10V5h3M9.5 10v5h3" />
            </svg>
            <span class="rail-label">{{ t("rail.topology") }}</span>
          </button>

          <button
            type="button"
            role="tab"
            class="rail-btn"
            data-rail="samples"
            :class="{ active: !sidebarCollapsed && sidebarTab === 'samples', muted: !tableRows.length }"
            :aria-selected="String(!sidebarCollapsed && sidebarTab === 'samples')"
            :title="t('rail.samplesTitle')"
            @click="selectSidebarTab('samples')"
          >
            <span
              v-if="multiSelectedNodeIds.length >= 2"
              class="rail-badge accent"
            >{{ multiSelectedNodeIds.length }}</span>
            <span
              v-else-if="tableRows.length"
              class="rail-badge"
            >{{ tableRows.length > 999 ? '999+' : tableRows.length }}</span>
            <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <rect x="3" y="3.5" width="14" height="13" rx="2" />
              <path d="M3 8h14M8.5 8v8.5" />
            </svg>
            <span class="rail-label">{{ t("rail.samples") }}</span>
          </button>

          <button
            type="button"
            role="tab"
            class="rail-btn"
            data-rail="export"
            :class="{ active: !sidebarCollapsed && sidebarTab === 'export', muted: !lastData }"
            :aria-selected="String(!sidebarCollapsed && sidebarTab === 'export')"
            :title="t('rail.exportTitle')"
            @click="selectSidebarTab('export')"
          >
            <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <path d="M10 3.5v9M6.5 9l3.5 3.5L13.5 9" />
              <path d="M4 14.5v1a1.5 1.5 0 0 0 1.5 1.5h9a1.5 1.5 0 0 0 1.5-1.5v-1" />
            </svg>
            <span class="rail-label">{{ t("rail.export") }}</span>
          </button>

          <div class="rail-spacer"></div>

          <button
            class="rail-collapse-btn"
            type="button"
            :aria-expanded="String(!sidebarCollapsed)"
            :title="sidebarCollapsed ? t('rail.expandSidebar') : t('rail.collapseSidebar')"
            @click="toggleSidebar"
          >
            <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <path v-if="sidebarCollapsed" d="M8 5l5 5-5 5" />
              <path v-else d="M12 5l-5 5 5 5" />
            </svg>
          </button>
        </nav>

        <div v-show="!sidebarCollapsed" class="studio-drawer">
          <div class="studio-drawer-head">
            <div class="studio-head-copy">
              <h2 class="studio-pane-title">{{ studioPaneMeta.title }}</h2>
              <span class="studio-pane-sub">{{ studioPaneMeta.subtitle }}</span>
            </div>
            <div class="studio-head-actions">
              <button
                class="studio-ghost-pill"
                type="button"
                :disabled="isBuilding"
                :title="t('studio.demoTitle')"
                @click="loadDemoDataset"
              >
                {{ t("studio.demoBtn") }}
              </button>
              <button
                v-if="hasProfileInput || hasAnyResult"
                class="studio-icon-btn"
                type="button"
                :title="t('studio.resetTitle')"
                :aria-label="t('studio.resetAria')"
                @click="resetSession"
              >
                <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" width="14" height="14">
                  <path d="M4 10a6 6 0 1 0 1.8-4.3L4 7.5" />
                  <path d="M4 3.5v4h4" />
                </svg>
              </button>
            </div>
          </div>

          <div v-if="hasAnyResult" class="studio-telemetry-bar">
            <div v-for="metric in overviewMetrics" :key="metric.label" class="telemetry-cell">
              <span class="telemetry-label">{{ metric.label }}</span>
              <strong class="telemetry-val">{{ metric.value }}</strong>
            </div>
          </div>

          <div class="studio-drawer-body">
            <!-- ═══ PANE 1: DATA & BUILD ═══ -->
            <div v-show="sidebarTab === 'data'" class="studio-pane">
              <div class="studio-card">
                <div class="studio-card-head">
                  <span class="studio-card-title">{{ t("studio.inputCardTitle") }}</span>
                  <span v-if="profilePreview" class="studio-status-chip ok">{{ t("studio.loadedBadge") }}</span>
                </div>

                <div class="studio-seg" role="tablist" :aria-label="t('studio.inputSourceAria')">
                  <button
                    type="button"
                    class="studio-seg-btn"
                    :class="{ active: dataSubTab === 'profile' }"
                    @click="dataSubTab = 'profile'"
                  >
                    {{ t("studio.tabProfile") }}
                  </button>
                  <button
                    type="button"
                    class="studio-seg-btn"
                    :class="{ active: dataSubTab === 'meta' }"
                    :title="t('studio.tabMetaTitle')"
                    @click="dataSubTab = 'meta'"
                  >
                    {{ t("studio.tabMeta") }}
                    <span v-if="metadataText || alleleFastaText" class="seg-dot"></span>
                  </button>
                  <button
                    type="button"
                    class="studio-seg-btn"
                    :class="{ active: dataSubTab === 'compare' }"
                    @click="dataSubTab = 'compare'"
                  >
                    {{ t("studio.tabCompare") }}
                  </button>
                  <button
                    type="button"
                    class="studio-seg-btn"
                    :class="{ active: dataSubTab === 'session' }"
                    @click="dataSubTab = 'session'"
                  >
                    {{ t("studio.tabSession") }}
                  </button>
                </div>

                <div v-show="dataSubTab === 'profile'" class="studio-stack">
                  <label
                    for="file-input"
                    class="studio-dropzone"
                    :class="{ 'is-loaded': hasProfileInput }"
                  >
                    <input id="file-input" type="file" class="sr-only-file" @change="onFileChange" />
                    <span class="dropzone-icon" aria-hidden="true">
                      <svg v-if="hasProfileInput" viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.9" stroke-linecap="round" stroke-linejoin="round" width="16" height="16">
                        <path d="M4.5 10.5l3.5 3.5 7.5-8" />
                      </svg>
                      <svg v-else viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" width="16" height="16">
                        <path d="M10 13V4.5M6.5 8L10 4.5 13.5 8" />
                        <path d="M4 14v1.5A1.5 1.5 0 0 0 5.5 17h9a1.5 1.5 0 0 0 1.5-1.5V14" />
                      </svg>
                    </span>
                    <span class="dropzone-copy">
                      <strong>{{ tsvFileName || (hasProfileInput ? t('studio.profileLoadedFallback') : t('studio.profileUploadTitle')) }}</strong>
                      <span>{{ profilePreview || t('studio.profileUploadSub') }}</span>
                    </span>
                  </label>

                  <label class="field-label" for="tsv-input">{{ t("studio.pasteTsvLabel") }}</label>
                  <textarea
                    id="tsv-input"
                    :value="tsvInputValue"
                    :placeholder="tsvPlaceholder"
                    :aria-label="t('studio.pasteTsvAria')"
                    @input="onTsvInput"
                  ></textarea>
                </div>

                <div v-show="dataSubTab === 'meta'" class="studio-stack">
                  <label
                    for="metadata-file-input"
                    class="studio-dropzone compact"
                    :class="{ 'is-loaded': Boolean(metadataText) }"
                  >
                    <input id="metadata-file-input" type="file" class="sr-only-file" @change="onMetadataFileChange" />
                    <span class="dropzone-copy">
                      <strong>{{ metadataFileName || (metadataText ? t('studio.metaLoadedFallback') : t('studio.metaUploadTitle')) }}</strong>
                      <span>{{ t("studio.metaUploadSub") }}</span>
                    </span>
                  </label>
                  <textarea
                    id="metadata-input"
                    :value="metadataInputValue"
                    :placeholder="metadataPlaceholder"
                    :aria-label="t('studio.metaAria')"
                    @input="onMetadataInput"
                  ></textarea>

                  <label
                    for="allele-fasta-file-input"
                    class="studio-dropzone compact"
                    :class="{ 'is-loaded': Boolean(alleleFastaText) }"
                  >
                    <input
                      id="allele-fasta-file-input"
                      type="file"
                      class="sr-only-file"
                      accept=".fa,.fasta,.tfa,.fna,.txt"
                      @change="onAlleleFastaFileChange"
                    />
                    <span class="dropzone-copy">
                      <strong>{{ alleleFastaFileName || t('studio.fastaUploadTitle') }}</strong>
                      <span>{{ t("studio.fastaUploadSub") }}</span>
                    </span>
                  </label>
                </div>

                <div v-show="dataSubTab === 'compare'" class="studio-stack">
                  <label class="field-label" for="compare-left-tsv">{{ t("studio.compareLeftLabel") }}</label>
                  <textarea
                    id="compare-left-tsv"
                    v-model="compareLeftTsv"
                    :placeholder="t('studio.compareLeftPlaceholder')"
                  ></textarea>
                  <label class="field-label" for="compare-right-tsv">{{ t("studio.compareRightLabel") }}</label>
                  <textarea
                    id="compare-right-tsv"
                    v-model="compareRightTsv"
                    :placeholder="t('studio.compareRightPlaceholder')"
                  ></textarea>
                  <button class="btn btn-primary btn-full" :disabled="isBuilding" @click="compareResults">
                    {{ t("studio.compareRunBtn") }}
                  </button>
                </div>

                <div v-show="dataSubTab === 'session'" class="studio-stack">
                  <label for="session-file-input" class="studio-dropzone">
                    <input id="session-file-input" type="file" class="sr-only-file" @change="onSessionFileChange" />
                    <span class="dropzone-icon" aria-hidden="true">
                      <svg viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" width="16" height="16">
                        <path d="M4 7.5h12v8a1.5 1.5 0 0 1-1.5 1.5h-9A1.5 1.5 0 0 1 4 15.5v-8z" />
                        <path d="M4 7.5V5a1.5 1.5 0 0 1 1.5-1.5h3l1.5 2h4.5A1.5 1.5 0 0 1 16 7v.5" />
                      </svg>
                    </span>
                    <span class="dropzone-copy">
                      <strong>{{ t("studio.sessionTitle") }}</strong>
                      <span>{{ t("studio.sessionSub") }}</span>
                    </span>
                  </label>
                </div>
              </div>

              <div class="studio-card">
                <div class="studio-card-head">
                  <span class="studio-card-title">{{ t("studio.buildCardTitle") }}</span>
                </div>
                <div class="build-params-grid">
                  <div>
                    <label class="field-label" for="mst-method">{{ t("studio.mstMethodLabel") }}</label>
                    <select id="mst-method" v-model="mstMethod">
                      <option value="grapetree_classic">{{ t("studio.methodClassic") }}</option>
                      <option value="grapetree_v2">{{ t("studio.methodV2") }}</option>
                      <option value="edmonds">{{ t("studio.methodEdmonds") }}</option>
                    </select>
                  </div>
                  <div>
                    <label class="field-label" for="cluster-threshold">{{ t("studio.clusterThresholdLabel") }}</label>
                    <input
                      id="cluster-threshold"
                      type="number"
                      min="0"
                      step="1"
                      v-model.number="clusterThreshold"
                    />
                  </div>
                </div>

                <div class="studio-switch-list">
                  <label class="studio-switch">
                    <input type="checkbox" v-model="aggregateProfiles" />
                    <span class="switch-track" aria-hidden="true"></span>
                    <span class="switch-copy">{{ t("studio.aggregateProfiles") }}</span>
                  </label>
                  <label class="studio-switch">
                    <input type="checkbox" v-model="includeMissing" />
                    <span class="switch-track" aria-hidden="true"></span>
                    <span class="switch-copy">{{ t("studio.includeMissing") }}</span>
                  </label>
                </div>

                <div class="studio-build-actions">
                  <button
                    class="btn btn-primary btn-full studio-hero-cta"
                    :disabled="isBuilding || !hasProfileInput"
                    :title="hasProfileInput ? t('studio.buildMstTitle') : t('studio.buildMstNeedInput')"
                    @click="buildMst"
                  >
                    <svg viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" width="15" height="15" aria-hidden="true">
                      <path d="M4 4.5 8 8l4-4M8 8 4 11.5" />
                      <circle cx="4" cy="4.5" r="1.4" />
                      <circle cx="8" cy="8" r="1.4" />
                      <circle cx="12" cy="4" r="1.4" />
                      <circle cx="4" cy="11.5" r="1.4" />
                    </svg>
                    <span>{{ isBuilding ? t('studio.buildingBtn') : t('studio.buildMstBtn') }}</span>
                  </button>
                  <div class="studio-build-grid">
                    <button
                      class="studio-action-tile"
                      :class="{ built: hasMatrixData }"
                      :disabled="isBuilding || !hasProfileInput"
                      :title="t('studio.tileMatrixAria')"
                      @click="buildDistanceMatrix"
                    >
                      <span class="tile-title">{{ t("studio.tileMatrixTitle") }}</span>
                      <span class="tile-sub">{{ t("studio.tileMatrixSub") }}</span>
                    </button>
                    <button
                      class="studio-action-tile"
                      :class="{ built: hasHeatmapData }"
                      :disabled="isBuilding || !hasProfileInput"
                      :title="t('studio.tileHeatmapAria')"
                      @click="buildAlleleHeatmap"
                    >
                      <span class="tile-title">{{ t("studio.tileHeatmapTitle") }}</span>
                      <span class="tile-sub">{{ t("studio.tileHeatmapSub") }}</span>
                    </button>
                  </div>
                </div>
              </div>
            </div>

            <!-- ═══ PANE 2: APPEARANCE & NODES ═══ -->
            <div v-show="sidebarTab === 'style'" class="studio-pane">
              <div v-if="!lastData" class="studio-empty-card">
                <p>{{ t("studio.styleEmptyHint") }}</p>
                <button type="button" class="btn btn-primary btn-chip" @click="sidebarTab = 'data'">
                  {{ t("studio.goLoadData") }}
                </button>
              </div>
              <template v-else>
                <div class="studio-card">
                  <div class="studio-card-head">
                    <span class="studio-card-title">{{ t("studio.colorCardTitle") }}</span>
                  </div>
                  <label class="field-label" for="color-by">{{ t("studio.colorByLabel") }}</label>
                  <select id="color-by" v-model="colorBy" @change="onColorByChange">
                    <option value="">{{ t("studio.colorNone") }}</option>
                    <option value="cluster_id">{{ t("studio.colorCluster") }}</option>
                    <option v-for="field in metadataFields" :key="field" :value="field">
                      {{ field }}
                    </option>
                  </select>

                  <div v-if="suggestedColorFields.length" class="studio-chip-row">
                    <button
                      v-for="field in suggestedColorFields"
                      :key="field"
                      type="button"
                      class="studio-field-chip"
                      :class="{ active: colorBy === field }"
                      @click="applySuggestedColor(field)"
                    >
                      {{ field }}
                    </button>
                  </div>

                  <div class="studio-two-col">
                    <div>
                      <label class="field-label" for="color-scheme">{{ t("studio.paletteLabel") }}</label>
                      <select id="color-scheme" v-model="colorScheme" @change="redrawFromLastData">
                        <option value="default">{{ t("studio.paletteDefault") }}</option>
                        <option value="pastel">{{ t("studio.palettePastel") }}</option>
                        <option value="vivid">{{ t("studio.paletteVivid") }}</option>
                        <option value="warm">{{ t("studio.paletteWarm") }}</option>
                        <option value="cool">{{ t("studio.paletteCool") }}</option>
                      </select>
                    </div>
                    <div>
                      <label class="field-label" for="cluster-filter">{{ t("studio.clusterFilterLabel") }}</label>
                      <select id="cluster-filter" v-model="clusterFilter" @change="redrawFromLastData">
                        <option value="">{{ t("studio.allClusters") }}</option>
                        <option v-for="option in clusterOptions" :key="option.value" :value="option.value">
                          {{ clusterOptionLabel(option) }}
                        </option>
                      </select>
                    </div>
                  </div>
                  <div v-if="analysisView === 'graph'" class="studio-switch-list">
                    <label class="studio-switch">
                      <input type="checkbox" v-model="showSvgLegend" @change="redrawFromLastData" />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleSvgLegend") }}</span>
                    </label>
                  </div>
                </div>

                <div class="studio-card">
                  <div class="studio-card-head">
                    <span class="studio-card-title">{{ t("studio.geomCardTitle") }}</span>
                  </div>
                  <div class="studio-two-col">
                    <div>
                      <label class="field-label" for="shape-by">{{ t("studio.shapeByLabel") }}</label>
                      <select id="shape-by" v-model="shapeBy" @change="redrawFromLastData">
                        <option value="">{{ t("studio.shapeCircle") }}</option>
                        <option v-for="field in shapeFieldOptions" :key="field" :value="field">
                          {{ field }}
                        </option>
                      </select>
                    </div>
                    <div>
                      <label class="field-label" for="label-by">{{ t("studio.labelFieldLabel") }}</label>
                      <select id="label-by" v-model="nodeLabelField" @change="redrawFromLastData">
                        <option value="">{{ t("studio.labelSampleId") }}</option>
                        <option value="cluster_id">{{ t("studio.labelClusterId") }}</option>
                        <option v-for="field in metadataFields" :key="'label-' + field" :value="field">
                          {{ field }}
                        </option>
                      </select>
                    </div>
                  </div>

                  <template v-if="analysisView === 'graph'">
                    <label class="field-label">{{ t("studio.labelDensityLabel") }}</label>
                    <div class="studio-seg">
                      <button
                        type="button"
                        class="studio-seg-btn"
                        :class="{ active: labelMode === 'auto' }"
                        @click="setLabelMode('auto')"
                      >
                        {{ t("studio.labelAuto") }}
                      </button>
                      <button
                        type="button"
                        class="studio-seg-btn"
                        :class="{ active: labelMode === 'all' }"
                        @click="setLabelMode('all')"
                      >
                        {{ t("studio.labelAll") }}
                      </button>
                      <button
                        type="button"
                        class="studio-seg-btn"
                        :class="{ active: labelMode === 'off' }"
                        @click="setLabelMode('off')"
                      >
                        {{ t("studio.labelOff") }}
                      </button>
                    </div>

                    <div class="studio-slider-group">
                      <div class="studio-slider-head">
                        <label class="field-label" for="node-scale">{{ t("studio.nodeScaleLabel") }}</label>
                        <span class="studio-mono-pill">{{ nodeScale.toFixed(1) }}×</span>
                      </div>
                      <input
                        id="node-scale"
                        type="range"
                        min="0.5"
                        max="2"
                        step="0.1"
                        v-model.number="nodeScale"
                        @input="debouncedRedraw"
                      />
                    </div>
                  </template>

                  <div class="studio-switch-list">
                    <label class="studio-switch">
                      <input type="checkbox" v-model="showNodeLabels" @change="onShowNodeLabelsToggle" />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleShowLabels") }}</span>
                    </label>
                    <label v-if="analysisView === 'graph'" class="studio-switch">
                      <input type="checkbox" v-model="showNodeCounts" @change="redrawFromLastData" />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleShowCounts") }}</span>
                    </label>
                    <label class="studio-switch">
                      <input type="checkbox" v-model="scaleNodeSize" @change="redrawFromLastData" />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleScaleNodeSize") }}</span>
                    </label>
                    <label v-if="analysisView === 'graph'" class="studio-switch">
                      <input
                        type="checkbox"
                        v-model="aggregateNodes"
                        @change="nodePositionOverrides = {}; redrawFromLastData()"
                      />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleAggregateNodes") }}</span>
                    </label>
                  </div>
                </div>

                <div v-show="analysisView === 'graph'" class="studio-card">
                  <div class="studio-card-head">
                    <span class="studio-card-title">{{ t("studio.searchCardTitle") }}</span>
                    <span v-if="nodeSearchActive" class="studio-mono-pill">
                      {{ nodeSearchMatchCount }} / {{ nodeSearchTotal }}
                    </span>
                  </div>
                  <div class="search-row">
                    <input
                      id="node-search"
                      type="text"
                      v-model="nodeSearchQuery"
                      :placeholder="t('studio.searchPlaceholder')"
                      :aria-label="t('studio.searchAria')"
                      @input="onNodeSearch"
                      @keydown.esc="clearNodeSearch"
                    />
                    <button
                      v-if="nodeSearchQuery"
                      type="button"
                      class="studio-icon-btn"
                      :aria-label="t('studio.clearSearchAria')"
                      @click="clearNodeSearch"
                    >
                      ✕
                    </button>
                  </div>

                  <div class="studio-slider-group">
                    <div class="studio-slider-head">
                      <label class="field-label" for="collapse-threshold">{{ t("studio.autoCollapseLabel") }}</label>
                      <span class="studio-mono-pill">{{ collapseThreshold > 0 ? `≤ ${collapseThreshold}` : t('studio.collapseOff') }}</span>
                    </div>
                    <div class="threshold-slider-row">
                      <span class="threshold-bound">{{ t("studio.collapseOff") }}</span>
                      <input
                        id="collapse-threshold"
                        type="range"
                        min="0"
                        :max="edgeWeightMax || 1"
                        step="1"
                        :aria-label="t('studio.collapseAria')"
                        v-model.number="collapseThreshold"
                        @input="debouncedRedraw"
                      />
                      <span class="threshold-bound">{{ edgeWeightMax || '-' }}</span>
                    </div>
                  </div>

                  <div class="studio-chip-row">
                    <button type="button" class="studio-field-chip" @click="expandAllNodes">{{ t("studio.expandAll") }}</button>
                    <button type="button" class="studio-field-chip" @click="collapseAllLeaves">{{ t("studio.collapseLeaves") }}</button>
                    <button
                      v-if="Object.keys(hiddenNodeIds).length > 0"
                      type="button"
                      class="studio-field-chip accent"
                      @click="showAllHiddenNodes"
                    >
                      {{ t("studio.restoreHidden", { count: Object.keys(hiddenNodeIds).length }) }}
                    </button>
                    <button
                      v-if="Object.keys(customNodeColors).length > 0"
                      type="button"
                      class="studio-field-chip accent"
                      @click="resetAllNodeColors"
                    >
                      {{ t("studio.resetColors", { count: Object.keys(customNodeColors).length }) }}
                    </button>
                  </div>
                </div>
              </template>
            </div>

            <!-- ═══ PANE 3: TOPOLOGY & BRANCHES ═══ -->
            <div v-show="sidebarTab === 'topology'" class="studio-pane">
              <div v-if="!hasGraphData" class="studio-empty-card">
                <p>{{ t("studio.topoEmptyHint") }}</p>
                <button
                  type="button"
                  class="btn btn-primary btn-chip"
                  :disabled="!hasProfileInput || isBuilding"
                  @click="buildMst('graph')"
                >
                  {{ t("studio.buildMstNow") }}
                </button>
              </div>
              <template v-else>
                <div class="studio-card">
                  <div class="studio-card-head">
                    <span class="studio-card-title">{{ t("studio.layoutCardTitle") }}</span>
                  </div>
                  <div class="topo-mode-grid" role="group" :aria-label="t('studio.layoutAria')">
                    <button
                      type="button"
                      class="topo-mode-card"
                      :class="{ active: layoutMode === 'grapetree' }"
                      @click="setLayoutMode('grapetree')"
                    >
                      <svg viewBox="0 0 36 28" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true">
                        <circle cx="18" cy="14" r="3" fill="currentColor" />
                        <path d="M18 14L8 7M18 14L28 7M18 14L29 20M18 14L9 22M8 7L4 12" />
                        <circle cx="8" cy="7" r="2" />
                        <circle cx="28" cy="7" r="2" />
                        <circle cx="29" cy="20" r="2" />
                        <circle cx="9" cy="22" r="2" />
                      </svg>
                      <span>{{ t("studio.layoutGrapetree") }}</span>
                    </button>
                    <button
                      type="button"
                      class="topo-mode-card"
                      :class="{ active: layoutMode === 'radial' }"
                      @click="setLayoutMode('radial')"
                    >
                      <svg viewBox="0 0 36 28" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true">
                        <circle cx="18" cy="14" r="9.5" stroke-dasharray="2 2" opacity="0.5" />
                        <circle cx="18" cy="14" r="2.4" fill="currentColor" />
                        <path d="M18 14V4.5M18 14l8 5M18 14l-8 5M18 14l7-6" />
                        <circle cx="18" cy="4.5" r="1.7" />
                        <circle cx="26" cy="19" r="1.7" />
                        <circle cx="10" cy="19" r="1.7" />
                      </svg>
                      <span>{{ t("studio.layoutRadial") }}</span>
                    </button>
                    <button
                      type="button"
                      class="topo-mode-card"
                      :class="{ active: layoutMode === 'tree' }"
                      @click="setLayoutMode('tree')"
                    >
                      <svg viewBox="0 0 36 28" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true">
                        <path d="M5 14h8V7h14M13 14v7h14M20 7v4h7" />
                        <circle cx="5" cy="14" r="2" fill="currentColor" />
                        <circle cx="27" cy="7" r="1.7" />
                        <circle cx="27" cy="11" r="1.7" />
                        <circle cx="27" cy="21" r="1.7" />
                      </svg>
                      <span>{{ t("studio.layoutTree") }}</span>
                    </button>
                  </div>
                  <div class="studio-chip-row">
                    <button type="button" class="studio-field-chip" @click="fitView">{{ t("studio.fitView") }}</button>
                    <button type="button" class="studio-field-chip" @click="clearManualRoot">{{ t("studio.resetRoot") }}</button>
                    <button type="button" class="studio-field-chip" @click="clearDraggedLayout">{{ t("studio.resetDrag") }}</button>
                  </div>
                </div>

                <div class="studio-card">
                  <div class="studio-card-head">
                    <span class="studio-card-title">{{ t("studio.branchCardTitle") }}</span>
                    <span v-if="edgeLengthModeAuto" class="studio-mono-pill">{{ t("studio.autoBadge") }}</span>
                  </div>
                  <div class="studio-seg">
                    <button
                      type="button"
                      class="studio-seg-btn"
                      :class="{ active: edgeLengthMode === 'linear' }"
                      @click="setEdgeLengthMode('linear')"
                    >
                      {{ t("studio.scaleLinear") }}
                    </button>
                    <button
                      type="button"
                      class="studio-seg-btn"
                      :class="{ active: edgeLengthMode === 'log' }"
                      @click="setEdgeLengthMode('log')"
                    >
                      {{ t("studio.scaleLog") }}
                    </button>
                    <button
                      type="button"
                      class="studio-seg-btn"
                      :class="{ active: edgeLengthMode === 'sqrt' }"
                      @click="setEdgeLengthMode('sqrt')"
                    >
                      {{ t("studio.scaleSqrt") }}
                    </button>
                  </div>

                  <div class="studio-slider-group">
                    <div class="studio-slider-head">
                      <label class="field-label" for="edge-length-scale">{{ t("studio.branchScaleLabel") }}</label>
                      <span class="studio-mono-pill">{{ edgeLengthScale }}</span>
                    </div>
                    <input
                      id="edge-length-scale"
                      type="range"
                      min="10"
                      max="100"
                      step="5"
                      v-model.number="edgeLengthScale"
                      @input="debouncedRedraw"
                    />
                  </div>

                  <label class="field-label" for="long-branch-mode">{{ t("studio.longBranchLabel") }}</label>
                  <select id="long-branch-mode" v-model="longBranchMode" @change="onLongBranchModeChange">
                    <option value="normal">{{ t("studio.longBranchNormal") }}</option>
                    <option value="shorten">{{ t("studio.longBranchShorten") }}</option>
                    <option value="hide">{{ t("studio.longBranchHide") }}</option>
                  </select>
                  <div v-if="longBranchMode !== 'normal'" class="threshold-slider-row">
                    <span class="threshold-bound">1</span>
                    <input
                      id="long-branch-threshold"
                      type="range"
                      min="1"
                      :max="edgeWeightMax || 1"
                      step="1"
                      :aria-label="t('studio.longBranchThresholdAria')"
                      v-model.number="longBranchThreshold"
                      @input="debouncedRedraw"
                    />
                    <span class="threshold-bound">{{ longBranchThreshold }}</span>
                  </div>
                </div>

                <div class="studio-card">
                  <div class="studio-card-head">
                    <span class="studio-card-title">{{ t("studio.edgeFilterCardTitle") }}</span>
                    <span class="studio-mono-pill">
                      {{ edgeWeightThreshold > 0 ? `≤ ${edgeWeightThreshold}` : t('studio.allBadge') }}
                    </span>
                  </div>
                  <div class="threshold-slider-row">
                    <span class="threshold-bound">{{ minEdgeWeightLabel }}</span>
                    <input
                      id="edge-weight-threshold"
                      type="range"
                      :min="0"
                      :max="edgeWeightMax"
                      step="1"
                      :aria-label="t('studio.edgeWeightThresholdAria')"
                      v-model.number="edgeWeightThreshold"
                      @input="onThresholdChange"
                      @change="onThresholdChange"
                    />
                    <span class="threshold-bound">{{ edgeWeightMax }}</span>
                  </div>
                  <div v-if="totalEdgeCount" class="threshold-histogram" aria-hidden="true">
                    <span
                      v-for="bar in thresholdHistogramBars"
                      :key="bar.key"
                      class="threshold-histogram-bar"
                      :class="{ active: bar.active }"
                      :style="{ height: bar.height }"
                    ></span>
                  </div>
                  <div v-if="edgeWeightThreshold > 0 && currentRenderedGraph" class="threshold-stats">
                    {{ t("studio.visibleEdges", { visible: filteredEdgeCount, total: totalEdgeCount }) }}
                  </div>

                  <label class="field-label" for="view-filter-mode">{{ t("studio.focusScopeLabel") }}</label>
                  <select id="view-filter-mode" v-model="viewFilterMode" @change="redrawFromLastData">
                    <option value="all">{{ t("studio.focusAll") }}</option>
                    <option value="component">{{ t("studio.focusComponent") }}</option>
                    <option value="path">{{ t("studio.focusPath") }}</option>
                  </select>

                  <div class="studio-switch-list">
                    <label class="studio-switch">
                      <input type="checkbox" v-model="showEdgeLabels" @change="toggleEdgeLabels" />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleEdgeLabels") }}</span>
                    </label>
                    <label class="studio-switch">
                      <input type="checkbox" v-model="correctnessOverlay" @change="redrawFromLastData" />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleCorrectnessOverlay") }}</span>
                    </label>
                    <label v-if="isDirectedMethod" class="studio-switch">
                      <input type="checkbox" v-model="showDirectedArrows" @change="redrawFromLastData" />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleDirectedArrows") }}</span>
                    </label>
                    <label v-if="layoutMode === 'radial'" class="studio-switch">
                      <input type="checkbox" v-model="overlapRelief" @change="redrawFromLastData" />
                      <span class="switch-track" aria-hidden="true"></span>
                      <span class="switch-copy">{{ t("studio.toggleOverlapRelief") }}</span>
                    </label>
                  </div>
                </div>
              </template>
            </div>

            <!-- ═══ PANE 4: SAMPLES, CLUSTERS & INSPECT ═══ -->
            <div v-show="sidebarTab === 'samples'" class="studio-pane">
              <div v-if="!tableRows.length" class="studio-empty-card">
                <p>{{ t("studio.samplesEmptyHint") }}</p>
                <button type="button" class="btn btn-primary btn-chip" @click="sidebarTab = 'data'">
                  {{ t("studio.goLoadData") }}
                </button>
              </div>
              <template v-else>
                <div class="studio-seg">
                  <button
                    type="button"
                    class="studio-seg-btn"
                    data-samples-tab="table"
                    :class="{ active: samplesSubTab === 'table' }"
                    @click="samplesSubTab = 'table'"
                  >
                    {{ t("studio.subTabTable", { count: tableRows.length }) }}
                  </button>
                  <button
                    type="button"
                    class="studio-seg-btn"
                    data-samples-tab="clusters"
                    :class="{ active: samplesSubTab === 'clusters' }"
                    @click="samplesSubTab = 'clusters'"
                  >
                    {{ t("studio.subTabClusters", { count: clusterSummary.length }) }}
                  </button>
                  <button
                    type="button"
                    class="studio-seg-btn"
                    data-samples-tab="inspect"
                    :class="{ active: samplesSubTab === 'inspect' }"
                    @click="samplesSubTab = 'inspect'"
                  >
                    {{ t("studio.subTabInspect") }}
                  </button>
                </div>

                <div v-show="samplesSubTab === 'table'" class="studio-card studio-table-card">
                  <div v-if="tableTruncated" class="status-message warn">
                    {{ t("studio.tableTruncated", { limit: tableRenderLimit, total: filteredTableRows.length }) }}
                  </div>
                  <div class="studio-table-tools">
                    <input
                      v-model="tableQuery"
                      class="table-search"
                      type="text"
                      :placeholder="t('studio.tableSearchPlaceholder')"
                    />
                    <div class="studio-table-actions">
                      <label class="studio-switch compact">
                        <input type="checkbox" v-model="tableSelectionOnly" />
                        <span class="switch-track" aria-hidden="true"></span>
                        <span class="switch-copy">{{ t("studio.selectedOnly") }}</span>
                      </label>
                      <div class="studio-table-btn-group">
                        <button
                          type="button"
                          class="studio-field-chip"
                          :class="{ accent: tableColumnsPopoverOpen || hiddenTableColumnCount > 0 }"
                          @click="tableColumnsPopoverOpen = !tableColumnsPopoverOpen"
                        >
                          {{
                            hiddenTableColumnCount > 0
                              ? t("studio.columnsCount", { hidden: hiddenTableColumnCount })
                              : t("studio.columnsBtn")
                          }}
                        </button>
                        <button
                          type="button"
                          class="studio-field-chip"
                          :title="t('studio.expandTableTitle')"
                          @click="tableExpandedModalOpen = true"
                        >
                          {{ t("studio.expandTableBtn") }}
                        </button>
                        <button type="button" class="studio-field-chip" @click="exportTableTsv">
                          {{ t("studio.exportTsv") }}
                        </button>
                      </div>
                    </div>
                    <div v-if="tableColumnsPopoverOpen" class="table-columns-popover">
                      <div class="table-columns-popover-head">
                        <span>{{ t("studio.columnsPickerTitle") }}</span>
                        <button
                          v-if="hiddenTableColumnCount > 0"
                          type="button"
                          class="link-btn"
                          @click="resetTableColumns"
                        >
                          {{ t("studio.columnsReset") }}
                        </button>
                      </div>
                      <div class="table-columns-grid">
                        <label
                          v-for="col in toggleableTableColumns"
                          :key="col.key"
                          class="table-col-check"
                        >
                          <input
                            type="checkbox"
                            :checked="!tableHiddenColumns[col.key]"
                            @change="toggleTableColumn(col.key)"
                          />
                          <span>{{ tableColumnLabel(col) }}</span>
                        </label>
                      </div>
                    </div>
                  </div>
                  <div ref="tablePanel" class="table-panel studio-table-scroll">
                    <table class="isolate-table isolate-table-compact">
                      <thead>
                        <tr>
                          <th
                            v-for="column in displayTableColumns"
                            :key="column.key"
                            class="sortable"
                            :class="{
                              sorted: tableSortKey === column.key,
                              'is-sticky-col': column.key === 'sample_id',
                              'is-profile-col': column.key === 'profile_key',
                            }"
                            tabindex="0"
                            role="button"
                            :aria-sort="
                              tableSortKey === column.key
                                ? (tableSortDirection === 'asc' ? 'ascending' : 'descending')
                                : 'none'
                            "
                            @click="toggleTableSort(column.key)"
                            @keydown.enter="toggleTableSort(column.key)"
                            @keydown.space.prevent="toggleTableSort(column.key)"
                          >
                            {{ tableColumnLabel(column) }}
                            <span
                              v-if="tableSortKey === column.key"
                              class="sort-arrow"
                              aria-hidden="true"
                            >{{ tableSortDirection === 'asc' ? '▲' : '▼' }}</span>
                          </th>
                        </tr>
                      </thead>
                      <tbody>
                        <tr
                          v-for="row in visibleTableRows"
                          :key="row.id"
                          :class="{ selected: selectedTableNodeId === row.id }"
                          @click="selectTableRow(row)"
                        >
                          <td
                            v-for="column in displayTableColumns"
                            :key="column.key"
                            :class="{
                              'is-sticky-col': column.key === 'sample_id',
                              'is-profile-col': column.key === 'profile_key',
                            }"
                          >
                            <template v-if="column.key === 'profile_key'">
                              <button
                                v-if="profileSummaryFor(row).total > 0"
                                type="button"
                                class="profile-pill-btn"
                                :class="{ 'is-compact-mlst': profileSummaryFor(row).isCompact }"
                                :title="tableCellTooltip(row, column.key)"
                                @click.stop="openSampleProfile(row)"
                              >
                                <span class="profile-pill-text">
                                  {{ profileSummaryFor(row).compactLabel }}
                                </span>
                                <span
                                  v-if="!profileSummaryFor(row).isCompact"
                                  class="profile-pill-bar"
                                  aria-hidden="true"
                                >
                                  <span
                                    class="profile-pill-bar-fill"
                                    :style="{ width: `${profileSummaryFor(row).completenessPct}%` }"
                                  ></span>
                                </span>
                              </button>
                              <span v-else class="cell-muted">-</span>
                            </template>
                            <span
                              v-else
                              class="cell-ellipsis"
                              :title="tableCellTooltip(row, column.key)"
                            >
                              {{ tableCellValue(row, column.key) }}
                            </span>
                          </td>
                        </tr>
                      </tbody>
                    </table>
                  </div>
                </div>

                <div v-show="samplesSubTab === 'clusters'" class="studio-cluster-list">
                  <div
                    v-for="cluster in clusterSummary"
                    :key="cluster.cluster_id"
                    class="studio-cluster-card"
                    :class="{ selected: String(cluster.cluster_id) === String(clusterFilter) }"
                    tabindex="0"
                    role="button"
                    :aria-pressed="String(String(cluster.cluster_id) === String(clusterFilter))"
                    :aria-label="t('studio.clusterAria', { id: cluster.cluster_id, samples: cluster.sample_count })"
                    @click="selectClusterFilter(cluster.cluster_id)"
                    @keydown.enter="selectClusterFilter(cluster.cluster_id)"
                    @keydown.space.prevent="selectClusterFilter(cluster.cluster_id)"
                  >
                    <div class="cluster-card-top">
                      <span class="cluster-title">{{ t("studio.clusterTitle", { id: cluster.cluster_id }) }}</span>
                      <span class="studio-mono-pill">{{ t("studio.clusterStats", { samples: cluster.sample_count, nodes: cluster.node_count }) }}</span>
                    </div>
                    <div class="cluster-bar-track" aria-hidden="true">
                      <span
                        class="cluster-bar-fill"
                        :style="{ width: `${Math.max(8, Math.round((cluster.sample_count / maxClusterSamples) * 100))}%` }"
                      ></span>
                    </div>
                    <div class="cluster-members-preview">{{ cluster.members.join(', ') }}</div>
                  </div>
                  <button
                    v-if="clusterFilter"
                    type="button"
                    class="btn btn-secondary btn-full"
                    @click="clusterFilter = ''; redrawFromLastData()"
                  >
                    {{ t("studio.clearClusterFilter") }}
                  </button>
                </div>

                <div v-show="samplesSubTab === 'inspect'" class="studio-stack">
                  <div v-if="multiSelectedNodeIds.length >= 2" class="studio-card">
                    <div class="studio-card-head">
                      <span class="studio-card-title">{{ t("studio.multiCompareTitle", { count: multiSelectedNodeIds.length }) }}</span>
                      <button type="button" class="studio-field-chip" @click="clearMultiSelect">{{ t("studio.clearBtn") }}</button>
                    </div>
                    <div class="compare-node-list">
                      <span v-for="n in comparedSelectedNodes" :key="n.id" class="compare-chip">
                        {{ n.label }}
                      </span>
                    </div>
                    <table v-if="comparedPairDistances.length" class="compare-table">
                      <thead>
                        <tr>
                          <th>{{ t("studio.sampleA") }}</th>
                          <th>{{ t("studio.sampleB") }}</th>
                          <th>{{ t("studio.distCol") }}</th>
                        </tr>
                      </thead>
                      <tbody>
                        <tr v-for="(pair, i) in comparedPairDistances" :key="i">
                          <td>{{ pair.a }}</td>
                          <td>{{ pair.b }}</td>
                          <td class="compare-dist">{{ pair.weight }}</td>
                        </tr>
                      </tbody>
                    </table>
                    <p v-else class="studio-hint">
                      {{ t("studio.multiCompareHint") }}
                    </p>
                  </div>

                  <div class="studio-card">
                    <div class="studio-card-head">
                      <span class="studio-card-title">{{ t("studio.currentInspectTitle") }}</span>
                    </div>
                    <div v-if="inspectedItem" class="inspect-panel">
                      <div class="inspect-title">{{ inspectedItem.title }}</div>
                      <div class="inspect-kind">{{ inspectKindLabel(inspectedItem.kind) }}</div>
                      <div v-for="line in inspectedItem.lines" :key="line" class="inspect-line">
                        {{ formatInspectLine(line) }}
                      </div>
                      <div v-if="inspectedItem.kind === 'node'" class="studio-chip-row">
                        <button
                          class="studio-field-chip accent"
                          type="button"
                          @click="setManualRoot(inspectedItem.nodeId)"
                        >
                          {{ t("studio.setAsRoot") }}
                        </button>
                        <button
                          class="studio-field-chip"
                          type="button"
                          @click="openInspectedNodeProfile"
                        >
                          {{ t("studio.viewAllelesBtn") }}
                        </button>
                      </div>
                    </div>
                    <p v-else class="studio-hint">
                      {{ t("studio.inspectEmptyHint") }}
                    </p>
                  </div>

                  <div class="studio-card">
                    <div class="studio-card-head">
                      <span class="studio-card-title">{{ t("studio.quickDiffTitle") }}</span>
                    </div>
                    <div class="studio-two-col">
                      <div>
                        <label class="field-label" for="compare-left">{{ t("studio.sampleA") }}</label>
                        <select id="compare-left" v-model="compareLeftLabel">
                          <option value="">{{ t("studio.selectSample") }}</option>
                          <option v-for="row in tableRows" :key="`left-${row.id}`" :value="row.sample_id">
                            {{ row.sample_id }}
                          </option>
                        </select>
                      </div>
                      <div>
                        <label class="field-label" for="compare-right">{{ t("studio.sampleB") }}</label>
                        <select id="compare-right" v-model="compareRightLabel">
                          <option value="">{{ t("studio.selectSample") }}</option>
                          <option v-for="row in tableRows" :key="`right-${row.id}`" :value="row.sample_id">
                            {{ row.sample_id }}
                          </option>
                        </select>
                      </div>
                    </div>
                    <div class="studio-chip-row">
                      <button type="button" class="btn btn-primary btn-chip" @click="compareLoci">
                        {{ t("studio.compareLociBtn") }}
                      </button>
                      <button type="button" class="studio-field-chip" @click="exportCompareJson">
                        {{ t("studio.exportJson") }}
                      </button>
                    </div>
                    <div v-if="locusDiff" class="inspect-panel">
                      <div class="inspect-title">{{ locusDiff.left_label }} ↔ {{ locusDiff.right_label }}</div>
                      <div class="inspect-line">{{ t("studio.diffAllelesCount") }}<strong>{{ locusDiff.distance }}</strong></div>
                      <div v-if="locusDiff.differences.length === 0" class="inspect-line">
                        {{ t("studio.diffIdentical") }}
                      </div>
                      <div
                        v-for="diff in locusDiff.differences"
                        :key="`${diff.locus}-${diff.left}-${diff.right}`"
                        class="inspect-line mono-cell"
                      >
                        {{ diff.locus }}: {{ diff.left }} → {{ diff.right }} ({{ formatDiffType(diff.type) }})
                      </div>
                    </div>
                  </div>
                </div>
              </template>
            </div>

            <!-- ═══ PANE 5: EXPORT & SESSION ═══ -->
            <div v-show="sidebarTab === 'export'" class="studio-pane">
              <div v-if="!lastData" class="studio-empty-card">
                <p>{{ t("studio.exportEmptyHint") }}</p>
                <button type="button" class="btn btn-primary btn-chip" @click="sidebarTab = 'data'">
                  {{ t("studio.goLoadData") }}
                </button>
              </div>
              <div v-else class="export-card-list">
                <button
                  v-show="analysisView === 'graph'"
                  type="button"
                  class="export-action-card"
                  @click="exportSvg"
                >
                  <span class="export-fmt fmt-svg">SVG</span>
                  <span class="export-copy">
                    <strong>{{ t("studio.exportSvgTitle") }}</strong>
                    <span>{{ t("studio.exportSvgDesc") }}</span>
                  </span>
                </button>
                <button
                  v-show="analysisView === 'graph'"
                  type="button"
                  class="export-action-card"
                  @click="exportPng()"
                >
                  <span class="export-fmt fmt-png">PNG</span>
                  <span class="export-copy">
                    <strong>{{ t("studio.exportPngTitle") }}</strong>
                    <span>{{ t("studio.exportPngDesc") }}</span>
                  </span>
                </button>
                <button
                  v-show="analysisView === 'graph'"
                  type="button"
                  class="export-action-card"
                  @click="exportNewick"
                >
                  <span class="export-fmt fmt-nwk">NWK</span>
                  <span class="export-copy">
                    <strong>{{ t("studio.exportNewickTitle") }}</strong>
                    <span>{{ t("studio.exportNewickDesc") }}</span>
                  </span>
                </button>
                <button
                  v-show="analysisView !== 'compare'"
                  type="button"
                  class="export-action-card"
                  @click="exportGraphJson"
                >
                  <span class="export-fmt fmt-json">JSON</span>
                  <span class="export-copy">
                    <strong>{{ t("studio.exportGraphJsonTitle") }}</strong>
                    <span>{{ t("studio.exportGraphJsonDesc") }}</span>
                  </span>
                </button>
                <button
                  type="button"
                  class="export-action-card"
                  @click="exportSessionJson"
                >
                  <span class="export-fmt fmt-save">SAVE</span>
                  <span class="export-copy">
                    <strong>{{ t("studio.exportSessionJsonTitle") }}</strong>
                    <span>{{ t("studio.exportSessionJsonDesc") }}</span>
                  </span>
                </button>
              </div>
            </div>
          </div>
        </div>
      </aside>

      <section class="viz card">
        <div class="viz-top">
        <div class="viz-header">
          <div class="viz-title-block">
            <h2 class="viz-title">{{ vizTitle }}</h2>
            <p class="viz-stats">{{ viewSubtitle }}</p>
          </div>
          <LegendBar
            :items="legendItems"
            :color-by="colorBy"
            :hidden-values="hiddenLegendValues"
            :hovered-value="hoveredLegendValue"
            :locale="locale"
            @toggle="toggleLegendValue"
            @show-all="showAllLegendValues"
            @select-by-value="selectNodesByLegendValue"
            @update:hovered-value="hoveredLegendValue = $event"
          />
        </div>
        <div v-if="buildError" class="viz-alert" role="alert">
          <strong>{{ t("hud.buildFailed") }}</strong>
          <span class="viz-alert-message">{{ buildError }}</span>
          <button class="btn btn-secondary btn-chip" @click="dismissBuildError">
            {{ t("hud.dismiss") }}
          </button>
        </div>
        <div v-if="analysisView === 'graph' && timelineField" class="timeline-bar">
          <span class="timeline-label">{{ t("hud.timelineLabel", { field: timelineField }) }}</span>
          <button class="timeline-btn" type="button" @click="toggleTimelinePlay" :aria-label="timelinePlaying ? t('hud.timelinePause') : t('hud.timelinePlay')">
            {{ timelinePlaying ? '⏸' : '▶' }}
          </button>
          <input
            type="range"
            class="timeline-slider"
            min="0"
            :max="timelineMax"
            v-model.number="timelineValue"
            @input="redrawFromLastData()"
            :aria-label="t('hud.timelineLabel', { field: timelineField })"
          />
          <span class="timeline-value">{{ timelineValue || t('hud.timelineAll') }}</span>
          <button class="timeline-btn" type="button" @click="resetTimeline" :aria-label="t('hud.timelineResetAria')" :title="t('hud.timelineResetTitle')">↺</button>
          <button class="timeline-btn" type="button" @click="timelineField = ''" :aria-label="t('hud.timelineCloseAria')" :title="t('hud.timelineCloseTitle')">✕</button>
        </div>
        </div>
        <div
          v-if="analysisView === 'graph'"
          ref="canvas"
          class="canvas"
          :class="{ 'is-empty': !hasGraphData }"
          role="region"
          :aria-label="t('hud.canvasAria')"
        >
          <div v-if="isBuilding" class="loading-overlay">
            <div class="loading-spinner"></div>
            <span class="loading-text">{{ t("hud.processing") }}</span>
          </div>
          <template v-if="hasGraphData">
            <svg ref="svg" id="graph" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1400 900" role="img" :aria-label="t('hud.graphSvgAria')"></svg>

            <!-- Floating Top-Left MST Canvas Controls -->
            <div class="canvas-hud-top" @mousedown.stop @wheel.stop>
              <div class="hud-segmented" role="group" :aria-label="t('hud.layoutAria')">
                <button
                  type="button"
                  class="hud-seg-btn"
                  :class="{ active: layoutMode === 'grapetree' }"
                  @click="setLayoutMode('grapetree')"
                >{{ t("studio.layoutGrapetree") }}</button>
                <button
                  type="button"
                  class="hud-seg-btn"
                  :class="{ active: layoutMode === 'radial' }"
                  @click="setLayoutMode('radial')"
                >{{ t("studio.layoutRadial") }}</button>
                <button
                  type="button"
                  class="hud-seg-btn"
                  :class="{ active: layoutMode === 'tree' }"
                  @click="setLayoutMode('tree')"
                >{{ t("studio.layoutTree") }}</button>
              </div>

              <div class="hud-segmented" role="group" :aria-label="t('hud.branchScaleAria')">
                <button
                  type="button"
                  class="hud-seg-btn"
                  :class="{ active: edgeLengthMode === 'linear' }"
                  @click="setEdgeLengthMode('linear')"
                >{{ t("studio.scaleLinear") }}</button>
                <button
                  type="button"
                  class="hud-seg-btn"
                  :class="{ active: edgeLengthMode === 'log' }"
                  @click="setEdgeLengthMode('log')"
                >{{ t("studio.scaleLog") }}</button>
                <button
                  type="button"
                  class="hud-seg-btn"
                  :class="{ active: edgeLengthMode === 'sqrt' }"
                  @click="setEdgeLengthMode('sqrt')"
                >{{ t("studio.scaleSqrt") }}</button>
              </div>

              <div class="hud-pills">
                <button
                  type="button"
                  class="hud-pill"
                  :class="{ active: showNodeLabels && labelMode !== 'off' }"
                  :title="t('hud.labelsBtnTitle', { mode: labelModeText })"
                  @click="setLabelMode(labelMode === 'auto' ? 'all' : labelMode === 'all' ? 'off' : 'auto')"
                >
                  {{ t("hud.labelsBtn", { mode: labelModeText }) }}
                </button>
                <button
                  type="button"
                  class="hud-pill"
                  :class="{ active: showEdgeLabels }"
                  @click="showEdgeLabels = !showEdgeLabels; toggleEdgeLabels()"
                >
                  {{ t("hud.weightsBtn") }}
                </button>
                <button
                  type="button"
                  class="hud-pill"
                  :class="{ active: showNodeCounts }"
                  :title="t('hud.countsTitle')"
                  @click="toggleShowNodeCounts"
                >
                  {{ t("hud.countsBtn") }}
                </button>
                <button
                  v-if="isDirectedMethod"
                  type="button"
                  class="hud-pill"
                  :class="{ active: showDirectedArrows }"
                  :title="t('hud.arrowsTitle')"
                  @click="toggleDirectedArrows"
                >
                  {{ t("hud.arrowsBtn") }}
                </button>
                <select
                  v-if="timelineFields.length && !timelineField"
                  v-model="timelineField"
                  class="hud-select"
                  :aria-label="t('hud.timelineAria')"
                  :title="t('hud.timelineTitle')"
                >
                  <option value="">{{ t("hud.timelinePlaceholder") }}</option>
                  <option v-for="f in timelineFields" :key="f" :value="f">{{ f }}</option>
                </select>
              </div>

              <div v-if="activeCanvasBadges.length" class="hud-active-filters">
                <button
                  v-for="badge in activeCanvasBadges"
                  :key="badge.key"
                  type="button"
                  class="hud-filter-chip"
                  @click="badge.clear()"
                >
                  <span>{{ badge.label }}</span>
                  <span aria-hidden="true">✕</span>
                </button>
              </div>
            </div>

            <!-- Floating Top-Right Pinned Node Inspector Card -->
            <aside
              v-if="pinnedNode"
              class="canvas-inspector"
              :aria-label="t('inspector.aria')"
              @mousedown.stop
              @wheel.stop
            >
              <div class="inspector-head">
                <div class="inspector-title-group">
                  <span class="inspector-swatch" :style="{ background: pinnedNode.color }"></span>
                  <div>
                    <div class="inspector-title">{{ pinnedNode.label }}</div>
                    <div class="inspector-badges">
                      <span class="inspector-badge">
                        {{ (pinnedNode.member_count || 1) === 1 ? t("inspector.oneIsolate") : t("inspector.isolates", { count: pinnedNode.member_count || 1 }) }}
                      </span>
                      <span v-if="pinnedNode.cluster_id !== undefined && pinnedNode.cluster_id !== -1" class="inspector-badge">
                        {{ t("inspector.cluster", { id: pinnedNode.cluster_id }) }}
                      </span>
                      <span v-if="pinnedNode.isRoot" class="inspector-badge inspector-badge-root">{{ t("inspector.root") }}</span>
                    </div>
                  </div>
                </div>
                <button
                  type="button"
                  class="inspector-close"
                  :aria-label="t('inspector.closeAria')"
                  @click="closeInspector"
                >✕</button>
              </div>

              <div v-if="pinnedNodeBreakdown.length > 1" class="inspector-breakdown">
                <div class="inspector-sublabel">{{ t("inspector.composition", { field: colorBy }) }}</div>
                <div class="inspector-bar">
                  <span
                    v-for="seg in pinnedNodeBreakdown"
                    :key="seg.value"
                    class="inspector-bar-seg"
                    :style="{ width: `${seg.pct}%`, background: seg.color }"
                    :title="`${seg.value}: ${seg.count} (${seg.pct}%)`"
                  ></span>
                </div>
                <div class="inspector-breakdown-list">
                  <span v-for="seg in pinnedNodeBreakdown" :key="seg.value" class="inspector-cat-pill">
                    <span class="dot" :style="{ background: seg.color }"></span>
                    {{ seg.value }} <strong>{{ seg.count }}</strong>
                  </span>
                </div>
              </div>

              <div v-if="pinnedNodeMetaEntries.length" class="inspector-meta">
                <div v-for="[k, v] in pinnedNodeMetaEntries" :key="k" class="inspector-meta-row">
                  <span class="inspector-meta-key">{{ k }}</span>
                  <span class="inspector-meta-val">{{ v }}</span>
                </div>
              </div>

              <div class="inspector-actions">
                <button type="button" class="hud-pill" @click="setManualRoot(pinnedNode.id)">{{ t("inspector.setRoot") }}</button>
                <button type="button" class="hud-pill" @click="toggleNodeCollapse(pinnedNode.id)">
                  {{ collapsedNodes[String(pinnedNode.id)] ? t('inspector.expand') : t('inspector.collapse') }}
                </button>
                <button type="button" class="hud-pill" @click="focusInspectedComponent">
                  {{ viewFilterMode === 'component' ? t('inspector.showAll') : t('inspector.focusClade') }}
                </button>
                <button type="button" class="hud-pill" @click="openNodeColorPicker(pinnedNode.id, pinnedNode.color)">{{ t("inspector.recolor") }}</button>
                <button type="button" class="hud-pill" @click="hideNode(pinnedNode.id); closeInspector()">{{ t("inspector.hide") }}</button>
              </div>
            </aside>

            <!-- Floating Bottom-Right Camera & Quick Export Controls -->
            <div class="canvas-hud-bottom" @mousedown.stop @wheel.stop>
              <div class="hud-segmented" role="group" :aria-label="t('hud.zoomControlsAria')">
                <button type="button" class="hud-seg-btn hud-icon-btn" :aria-label="t('hud.zoomOutAria')" :title="t('hud.zoomOutTitle')" @click="zoomOut">−</button>
                <button ref="zoomReadout" type="button" class="hud-seg-btn hud-zoom-readout" :title="t('hud.zoomFitTitle')" @click="fitView">{{ zoomPercent }}%</button>
                <button type="button" class="hud-seg-btn hud-icon-btn" :aria-label="t('hud.zoomInAria')" :title="t('hud.zoomInTitle')" @click="zoomIn">+</button>
                <button type="button" class="hud-seg-btn" :title="t('hud.fitBtnTitle')" @click="fitView">{{ t("hud.fitBtn") }}</button>
              </div>
              <div class="hud-segmented" role="group" :aria-label="t('hud.quickExportAria')">
                <button type="button" class="hud-seg-btn" :title="t('hud.exportSvgTitle')" @click="exportSvg">SVG</button>
                <button type="button" class="hud-seg-btn" :title="t('hud.exportPngTitle')" @click="exportPng()">PNG</button>
              </div>
            </div>

            <div
              class="tooltip"
              :class="{ show: tooltip.visible }"
              :style="tooltipStyle"
            >
              <div class="head">{{ tooltip.title }}</div>
              <div v-for="line in tooltip.lines" :key="line" class="line">{{ formatInspectLine(line) }}</div>
            </div>
          </template>
          <EmptyState
            v-else
            :has-profile-input="hasProfileInput"
            :locale="locale"
            @build-mst="buildMst"
            @build-distance-matrix="buildDistanceMatrix"
            @build-allele-heatmap="buildAlleleHeatmap"
            @compare-results="openCompareWorkflow"
            @load-demo="loadDemoDataset"
          />
        </div>
        <template v-else-if="analysisView === 'matrix'">
          <BuildPrompt
            v-if="!hasMatrixData"
            :title="t('prompt.matrixTitle')"
            :description="t('prompt.matrixDesc')"
            :action-label="t('prompt.matrixAction')"
            :has-input="hasProfileInput"
            :input-hint="t('prompt.needProfileHint')"
            :locale="locale"
            @action="buildDistanceMatrix"
          />
          <DistanceMatrix
            v-else
            :labels="filteredDistanceMatrixBaseView.labels"
            :matrix="filteredDistanceMatrixBaseView.matrix"
            :table-rows="matrixTableRowsEffective"
            :color-by="colorBy"
            :color-scheme="colorScheme"
            :is-dark="isDarkTheme"
            :render-limit="matrixRenderLimit"
            :pair-detail="pairDetail"
            :pair-detail-loading="pairDetailLoading"
            :pair-detail-error="pairDetailError"
            :pair-detail-open="pairDetailOpen"
            :selected-left-label="compareLeftLabel"
            :selected-right-label="compareRightLabel"
            :available-schemes="availableSchemes"
            :selected-sequence-scheme="selectedSequenceScheme"
            :has-custom-fasta="Boolean(alleleFastaText)"
            :is-demo-fasta="isDemoAlleleFasta"
            :locale="locale"
            @select-pair="(l, r) => inspectPairDetail(l, r)"
            @open-pair-detail="pairDetailOpen = true"
            @close-pair-detail="pairDetailOpen = false"
            @update:selected-sequence-scheme="onPairSelectScheme"
            @upload-fasta="onPairUploadFasta"
            @clear-fasta="onPairClearFasta"
            @focus-locus="onPairFocusLocus"
          />
        </template>
        <template v-else-if="analysisView === 'heatmap'">
          <BuildPrompt
            v-if="!hasHeatmapData"
            :title="t('prompt.heatmapTitle')"
            :description="t('prompt.heatmapDesc')"
            :action-label="t('prompt.heatmapAction')"
            :has-input="hasProfileInput"
            :input-hint="t('prompt.needProfileHint')"
            :locale="locale"
            @action="buildAlleleHeatmap"
          />
          <AlleleHeatmap
            v-else
            :locus-query="heatmapLocusQuery"
            :loci="filteredHeatmapBaseView.loci"
            :cells="filteredHeatmapBaseView.cells"
            :labels="filteredHeatmapBaseView.labels"
            :table-rows="heatmapTableRowsEffective"
            :color-by="colorBy"
            :color-scheme="colorScheme"
            :is-dark="isDarkTheme"
            :pair-detail="pairDetail"
            :pair-detail-loading="pairDetailLoading"
            :pair-detail-error="pairDetailError"
            :pair-detail-open="pairDetailOpen"
            :selected-left-label="compareLeftLabel"
            :selected-right-label="compareRightLabel"
            :available-schemes="availableSchemes"
            :selected-sequence-scheme="selectedSequenceScheme"
            :has-custom-fasta="Boolean(alleleFastaText)"
            :is-demo-fasta="isDemoAlleleFasta"
            :locale="locale"
            @update:locus-query="heatmapLocusQuery = $event"
            @export-tsv="exportHeatmapTsv"
            @export-json="exportHeatmapJson"
            @select-pair="(l, r) => inspectPairDetail(l, r)"
            @close-pair-detail="pairDetailOpen = false"
            @update:selected-sequence-scheme="onPairSelectScheme"
            @upload-fasta="onPairUploadFasta"
            @clear-fasta="onPairClearFasta"
            @focus-locus="onPairFocusLocus"
          />
        </template>
        <template v-else-if="analysisView === 'summary'">
          <BuildPrompt
            v-if="!hasGraphData"
            :title="t('prompt.summaryTitle')"
            :description="t('prompt.summaryDesc')"
            :action-label="t('prompt.summaryAction')"
            :has-input="hasProfileInput"
            :input-hint="t('prompt.needProfileDemoHint')"
            :locale="locale"
            @action="buildMst('summary')"
          />
          <SummaryView v-else :summary="summaryData" :locale="locale" />
        </template>
        <template v-else-if="analysisView === 'stats'">
          <BuildPrompt
            v-if="!hasGraphData"
            :title="t('prompt.statsTitle')"
            :description="t('prompt.statsDesc')"
            :action-label="t('prompt.statsAction')"
            :has-input="hasProfileInput"
            :input-hint="t('prompt.needProfileDemoHint')"
            :locale="locale"
            @action="buildMst('stats')"
          />
          <StatsView v-else :stats="statsData" :locale="locale" />
        </template>
        <template v-else>
          <BuildPrompt
            v-if="!hasCompareData"
            :title="t('prompt.compareTitle')"
            :description="t('prompt.compareDesc')"
            :action-label="t('prompt.compareAction')"
            :has-input="canCompare"
            :input-hint="t('prompt.needCompareHint')"
            :locale="locale"
            @action="compareResults"
          />
          <CompareTable
            v-else
            :summary="compareResultsSummary"
            :rows="filteredCompareRows"
            :status-options="compareStatusOptions"
            :status-filter="compareStatusFilter"
            :locale="locale"
            @update:status-filter="compareStatusFilter = $event"
          />
        </template>
      </section>
    </main>
    <input
      ref="nodeColorPicker"
      type="color"
      class="hidden-color-picker"
      :value="nodeColorPickerValue"
      @input="applyCustomNodeColor($event.target.value)"
    />

    <!-- Expanded Full-Width Sample Table Modal -->
    <div
      v-if="tableExpandedModalOpen"
      class="table-modal-backdrop"
      role="dialog"
      aria-modal="true"
      :aria-label="t('studio.expandTableTitle')"
      @click.self="tableExpandedModalOpen = false"
    >
      <div class="table-modal">
        <header class="table-modal-head">
          <div class="table-modal-title-row">
            <h2>{{ t("studio.subTabTable", { count: filteredTableRows.length }) }}</h2>
            <span v-if="tableTruncated" class="table-modal-hint">
              {{ t("studio.tableTruncated", { limit: tableRenderLimit, total: filteredTableRows.length }) }}
            </span>
          </div>
          <div class="table-modal-controls">
            <input
              v-model="tableQuery"
              class="table-search table-modal-search"
              type="text"
              :placeholder="t('studio.tableSearchPlaceholder')"
            />
            <button type="button" class="studio-field-chip" @click="exportTableTsv">
              {{ t("studio.exportTsv") }}
            </button>
            <button
              type="button"
              class="pair-close-btn"
              :aria-label="t('profileDrawer.close')"
              @click="tableExpandedModalOpen = false"
            >
              ✕
            </button>
          </div>
        </header>
        <div class="table-modal-scroll">
          <table class="isolate-table isolate-table-compact isolate-table-expanded">
            <thead>
              <tr>
                <th
                  v-for="column in displayTableColumns"
                  :key="`modal-${column.key}`"
                  class="sortable"
                  :class="{
                    sorted: tableSortKey === column.key,
                    'is-sticky-col': column.key === 'sample_id',
                    'is-profile-col': column.key === 'profile_key',
                  }"
                  tabindex="0"
                  role="button"
                  @click="toggleTableSort(column.key)"
                  @keydown.enter="toggleTableSort(column.key)"
                  @keydown.space.prevent="toggleTableSort(column.key)"
                >
                  {{ tableColumnLabel(column) }}
                  <span
                    v-if="tableSortKey === column.key"
                    class="sort-arrow"
                    aria-hidden="true"
                  >{{ tableSortDirection === 'asc' ? '▲' : '▼' }}</span>
                </th>
              </tr>
            </thead>
            <tbody>
              <tr
                v-for="row in visibleTableRows"
                :key="`modal-row-${row.id}`"
                :class="{ selected: selectedTableNodeId === row.id }"
                @click="selectTableRow(row)"
              >
                <td
                  v-for="column in displayTableColumns"
                  :key="`modal-cell-${column.key}`"
                  :class="{
                    'is-sticky-col': column.key === 'sample_id',
                    'is-profile-col': column.key === 'profile_key',
                  }"
                >
                  <template v-if="column.key === 'profile_key'">
                    <button
                      v-if="profileSummaryFor(row).total > 0"
                      type="button"
                      class="profile-pill-btn"
                      :class="{ 'is-compact-mlst': profileSummaryFor(row).isCompact }"
                      :title="tableCellTooltip(row, column.key)"
                      @click.stop="openSampleProfile(row)"
                    >
                      <span class="profile-pill-text">
                        {{ profileSummaryFor(row).compactLabel }}
                      </span>
                      <span
                        v-if="!profileSummaryFor(row).isCompact"
                        class="profile-pill-bar"
                        aria-hidden="true"
                      >
                        <span
                          class="profile-pill-bar-fill"
                          :style="{ width: `${profileSummaryFor(row).completenessPct}%` }"
                        ></span>
                      </span>
                    </button>
                    <span v-else class="cell-muted">-</span>
                  </template>
                  <span
                    v-else
                    class="cell-ellipsis"
                    :title="tableCellTooltip(row, column.key)"
                  >
                    {{ tableCellValue(row, column.key) }}
                  </span>
                </td>
              </tr>
            </tbody>
          </table>
        </div>
      </div>
    </div>

    <!-- Sample Allele Profile Inspector Drawer -->
    <SampleProfileDrawer
      :open="Boolean(profileDrawerRow)"
      :row="profileDrawerRow"
      :locus-names="profileLocusNames"
      :metadata-fields="metadataFields"
      :locale="locale"
      @close="closeSampleProfile"
      @select-compare="selectSampleForDiffFromDrawer"
    />
  </div>
</template>
