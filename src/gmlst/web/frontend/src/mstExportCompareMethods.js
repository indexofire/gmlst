/**
 * Export and pairwise comparison/detail workflow methods for VisualApp.
 */

import { fetchCompareLoci, fetchPairDetail } from "./mstApi.js";
import {
  buildGraphJsonPayload,
  buildNewickString,
  buildSessionJsonPayload,
  newickBlob,
} from "./tableExport.js";
import {
  comparePayloadToJson,
  compareRequestFromSelection,
  compareSelectionFromPair,
  filterAlleleHeatmapLoci,
  heatmapCellClass,
  heatmapPayloadToJson,
  heatmapToTsv,
  matrixCellTitle,
  nextCompareSelection,
  tableRowsToTsv,
} from "./visualSelection.js";
import { failJob, finishJob, isAbortError, startJob } from "./visualState.js";

export const mstExportCompareMethods = {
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
      this._downloadBlob(
        "gmlst_mst.svg",
        new Blob([content], { type: "image/svg+xml;charset=utf-8" }),
      );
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
        img.onerror = () =>
          reject(
            new Error(
              this.locale === "zh" ? "无法渲染 SVG 图像" : "could not render SVG image",
            ),
          );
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
    this._downloadBlob(
      "gmlst_table.tsv",
      new Blob([tableRowsToTsv(this.filteredTableRows, this.tableColumns)], {
        type: "text/tab-separated-values;charset=utf-8",
      }),
    );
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
    this._downloadBlob(
      "gmlst_locus_diff.json",
      new Blob([comparePayloadToJson(this.locusDiff)], {
        type: "application/json;charset=utf-8",
      }),
    );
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
    this._downloadBlob(
      "gmlst_heatmap.tsv",
      new Blob([heatmapToTsv(labels, lociView.loci, lociView.cells)], {
        type: "text/tab-separated-values;charset=utf-8",
      }),
    );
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
    this._downloadBlob(
      "gmlst_heatmap.json",
      new Blob(
        [heatmapPayloadToJson({ labels, loci: lociView.loci, cells: lociView.cells })],
        { type: "application/json;charset=utf-8" },
      ),
    );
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
};
