<script>
import { colorMapFor } from "../visualLayout.js";
import { matrixCellTitle } from "../visualSelection.js";
import { translate } from "../i18n.js";
import {
  buildMatrixLegendStops,
  buildSampleAnnotationMap,
  filterMatrixByThreshold,
  matrixCellVisual,
  orderMatrixIndices,
  parseThresholdInput,
} from "../matrixHeatmapUtils.js";
import PairDetailDrawer from "./PairDetailDrawer.vue";

const DENSITY_PX = {
  compact: 26,
  standard: 36,
  large: 46,
};

export default {
  name: "DistanceMatrix",
  components: { PairDetailDrawer },
  props: {
    labels: { type: Array, default: () => [] },
    matrix: { type: Array, default: () => [] },
    tableRows: { type: Array, default: () => [] },
    colorBy: { type: String, default: "" },
    colorScheme: { type: String, default: "okabe-ito" },
    isDark: { type: Boolean, default: false },
    renderLimit: { type: Number, default: 200 },
    pairDetail: { type: Object, default: null },
    pairDetailLoading: { type: Boolean, default: false },
    pairDetailError: { type: String, default: "" },
    pairDetailOpen: { type: Boolean, default: false },
    selectedLeftLabel: { type: String, default: "" },
    selectedRightLabel: { type: String, default: "" },
    availableSchemes: { type: Array, default: () => [] },
    selectedSequenceScheme: { type: String, default: "auto" },
    hasCustomFasta: { type: Boolean, default: false },
    isDemoFasta: { type: Boolean, default: false },
    locale: { type: String, default: "en" },
  },
  emits: [
    "select-pair",
    "close-pair-detail",
    "open-pair-detail",
    "update:selectedSequenceScheme",
    "upload-fasta",
    "clear-fasta",
    "focus-locus",
  ],
  data() {
    return {
      thresholdInput: "",
      aboveThresholdMode: "dim",
      orderMode: "cluster",
      triangleMode: "full",
      density: "standard",
      palette: "outbreak",
      scaleMode: "sqrt",
      showNumbers: true,
      sampleQuery: "",
      hoverRow: -1,
      hoverCol: -1,
    };
  },
  computed: {
    parsedThreshold() {
      return parseThresholdInput(this.thresholdInput);
    },
    thresholdResult() {
      return filterMatrixByThreshold(this.labels, this.matrix, this.parsedThreshold);
    },
    searchedResult() {
      const base = this.thresholdResult;
      const q = this.sampleQuery.trim().toLowerCase();
      if (!q) return base;
      const kept = base.labels
        .map((lbl, idx) => ({ lbl, idx }))
        .filter(({ lbl }) => lbl.toLowerCase().includes(q))
        .map(({ idx }) => idx);
      return {
        ...base,
        labels: kept.map((i) => base.labels[i]),
        matrix: kept.map((r) => kept.map((c) => base.matrix[r][c])),
      };
    },
    orderedView() {
      const src = this.searchedResult;
      const order = orderMatrixIndices(src.labels, src.matrix, this.orderMode);
      const truncated = order.length > this.renderLimit;
      const sliced = truncated ? order.slice(0, this.renderLimit) : order;
      return {
        labels: sliced.map((i) => src.labels[i]),
        matrix: sliced.map((r) => sliced.map((c) => src.matrix[r][c])),
        truncated,
        totalBeforeSlice: order.length,
      };
    },
    displayMaxValue() {
      let max = 0;
      for (let r = 0; r < this.orderedView.matrix.length; r += 1) {
        const row = this.orderedView.matrix[r];
        for (let c = 0; c < row.length; c += 1) {
          if (r === c) continue;
          const v = Number(row[c]) || 0;
          if (v > max) max = v;
        }
      }
      return max || 1;
    },
    annotationMap() {
      const colorMap = this.colorBy
        ? colorMapFor(this.tableRows, this.colorBy, this.colorScheme)
        : new Map();
      return buildSampleAnnotationMap(
        this.orderedView.labels,
        this.tableRows,
        this.colorBy,
        colorMap,
      );
    },
    legendStops() {
      return buildMatrixLegendStops(this.palette, 6);
    },
    legendGradientStyle() {
      return {
        background: `linear-gradient(90deg, ${this.legendStops.join(", ")})`,
      };
    },
    cellPx() {
      return DENSITY_PX[this.density] || 36;
    },
    gridStyleVars() {
      return {
        "--dm-cell": `${this.cellPx}px`,
      };
    },
    matrixSummaryText() {
      const tr = this.thresholdResult;
      if (this.parsedThreshold !== null) {
        return this.t("matrix.summaryThreshold", {
          threshold: this.parsedThreshold,
          retained: tr.retainedCount,
          total: tr.totalCount,
          pairs: tr.pairCount,
        });
      }
      return this.t("matrix.summaryAll", {
        total: tr.totalCount,
        pairs: tr.pairCount,
      });
    },
  },
  methods: {
    t(key, params) {
      return translate(this.locale, key, params);
    },
    setThresholdPreset(val) {
      this.thresholdInput = val === null ? "" : String(val);
    },
    isCellVisible(r, c) {
      if (this.triangleMode === "lower") return r >= c;
      if (this.triangleMode === "upper") return c >= r;
      return true;
    },
    cellVisual(r, c, value) {
      return matrixCellVisual(value, this.displayMaxValue, {
        isDiagonal: r === c,
        threshold: this.parsedThreshold,
        aboveThresholdMode: this.aboveThresholdMode,
        palette: this.palette,
        scaleMode: this.scaleMode,
        isDark: this.isDark,
      });
    },
    isSelectedCell(rowLabel, colLabel) {
      if (!this.selectedLeftLabel || !this.selectedRightLabel) return false;
      return (
        (rowLabel === this.selectedLeftLabel && colLabel === this.selectedRightLabel) ||
        (rowLabel === this.selectedRightLabel && colLabel === this.selectedLeftLabel)
      );
    },
    cellTitle(rowLabel, colLabel, value) {
      if (rowLabel === colLabel) return this.t("matrix.selfTooltip", { label: rowLabel });
      return this.t("matrix.cellTooltip", {
        pair: matrixCellTitle(rowLabel, colLabel, value),
      });
    },
    onCellClick(rowIndex, colIndex) {
      if (rowIndex === colIndex) return;
      const leftLabel = this.orderedView.labels[rowIndex];
      const rightLabel = this.orderedView.labels[colIndex];
      if (!leftLabel || !rightLabel) return;
      this.$emit("select-pair", leftLabel, rightLabel);
    },
    onHoverCell(r, c) {
      this.hoverRow = r;
      this.hoverCol = c;
    },
    clearHover() {
      this.hoverRow = -1;
      this.hoverCol = -1;
    },
    exportFilteredMatrixTsv() {
      const { labels, matrix } = this.orderedView;
      if (!labels.length) return;
      const header = ["sample_id", ...labels].join("\t");
      const lines = matrix.map((row, idx) => [labels[idx], ...row].join("\t"));
      const blob = new Blob([[header, ...lines].join("\n") + "\n"], {
        type: "text/tab-separated-values;charset=utf-8",
      });
      const url = URL.createObjectURL(blob);
      const link = document.createElement("a");
      link.href = url;
      link.download =
        this.parsedThreshold !== null
          ? `distance_matrix_le_${this.parsedThreshold}.tsv`
          : "distance_matrix.tsv";
      link.click();
      URL.revokeObjectURL(url);
    },
  },
};
</script>
<template>
  <div class="matrix-workspace">
    <div class="workspace-top">
    <div class="viz-subtoolbar">
      <div class="subtoolbar-group threshold-group">
        <label class="subtoolbar-label" for="dm-threshold">{{ t("matrix.thresholdLabel") }}</label>
        <input
          id="dm-threshold"
          v-model="thresholdInput"
          type="number"
          min="0"
          step="1"
          class="subtoolbar-number"
          :placeholder="t('matrix.thresholdPlaceholder')"
          :aria-label="t('matrix.thresholdAria')"
        />
        <div class="preset-pills" role="group" :aria-label="t('matrix.presetsAria')">
          <button
            type="button"
            class="preset-pill"
            :class="{ active: parsedThreshold === null }"
            @click="setThresholdPreset(null)"
          >
            {{ t("matrix.presetAll") }}
          </button>
          <button
            v-for="preset in [0, 1, 3, 5, 10]"
            :key="preset"
            type="button"
            class="preset-pill"
            :class="{ active: parsedThreshold === preset }"
            @click="setThresholdPreset(preset)"
          >
            ≤{{ preset }}
          </button>
        </div>
        <select
          v-if="parsedThreshold !== null"
          v-model="aboveThresholdMode"
          class="subtoolbar-select"
          :aria-label="t('matrix.aboveAria')"
          :title="t('matrix.aboveTitle')"
        >
          <option value="dim">{{ t("matrix.aboveDim") }}</option>
          <option value="mask">{{ t("matrix.aboveMask") }}</option>
        </select>
        <span class="subtoolbar-badge" :class="{ highlighted: parsedThreshold !== null }">
          {{ matrixSummaryText }}
        </span>
      </div>

      <div class="subtoolbar-group">
        <select v-model="orderMode" class="subtoolbar-select" :aria-label="t('matrix.orderAria')">
          <option value="cluster">{{ t("matrix.orderCluster") }}</option>
          <option value="centrality">{{ t("matrix.orderCentrality") }}</option>
          <option value="original">{{ t("matrix.orderOriginal") }}</option>
          <option value="alpha">{{ t("matrix.orderAlpha") }}</option>
        </select>
        <select v-model="palette" class="subtoolbar-select" :aria-label="t('matrix.paletteAria')">
          <option value="outbreak">{{ t("matrix.paletteOutbreak") }}</option>
          <option value="blues">{{ t("matrix.paletteBlues") }}</option>
          <option value="viridis">{{ t("matrix.paletteViridis") }}</option>
          <option value="ylorrd">{{ t("matrix.paletteYlorrd") }}</option>
        </select>
        <select v-model="scaleMode" class="subtoolbar-select" :aria-label="t('matrix.scaleAria')">
          <option value="sqrt">{{ t("matrix.scaleSqrt") }}</option>
          <option value="linear">{{ t("matrix.scaleLinear") }}</option>
        </select>
        <select v-model="triangleMode" class="subtoolbar-select" :aria-label="t('matrix.triangleAria')">
          <option value="full">{{ t("matrix.triangleFull") }}</option>
          <option value="lower">{{ t("matrix.triangleLower") }}</option>
          <option value="upper">{{ t("matrix.triangleUpper") }}</option>
        </select>
        <select v-model="density" class="subtoolbar-select" :aria-label="t('matrix.densityAria')">
          <option value="compact">{{ t("matrix.densityCompact") }}</option>
          <option value="standard">{{ t("matrix.densityStandard") }}</option>
          <option value="large">{{ t("matrix.densityLarge") }}</option>
        </select>
        <label class="subtoolbar-check">
          <input type="checkbox" v-model="showNumbers" />
          {{ t("matrix.showNumbers") }}
        </label>
      </div>

      <div class="subtoolbar-group subtoolbar-right">
        <div class="colorbar-legend" :title="t('matrix.colorbarTitle')">
          <span>0</span>
          <span class="colorbar-swatch" :style="legendGradientStyle"></span>
          <span>{{ displayMaxValue }}</span>
        </div>
        <input
          v-model="sampleQuery"
          type="text"
          class="subtoolbar-search"
          :placeholder="t('matrix.searchPlaceholder')"
          :aria-label="t('matrix.searchAria')"
        />
        <button type="button" class="btn btn-secondary btn-chip" @click="exportFilteredMatrixTsv">
          {{ t("matrix.exportTsv") }}
        </button>
        <button
          type="button"
          class="btn btn-chip"
          :class="pairDetailOpen ? 'btn-primary' : 'btn-secondary'"
          @click="pairDetailOpen ? $emit('close-pair-detail') : $emit('open-pair-detail')"
        >
          {{ t("matrix.pairDetailsBtn") }}
        </button>
      </div>
    </div>
    <div v-if="orderedView.truncated" class="status-message warn">
      {{ t("matrix.truncatedWarn", { limit: renderLimit, totalFiltered: orderedView.totalBeforeSlice, totalAll: labels.length }) }}
    </div>
    </div>

    <div class="matrix-body-split">
      <div class="matrix-scroll-stage" :style="gridStyleVars" @mouseleave="clearHover">
        <div v-if="!orderedView.labels.length" class="matrix-empty-filter">
          <h3>{{ t("matrix.emptyTitle") }}</h3>
          <p v-if="parsedThreshold !== null">
            {{ t("matrix.emptyThreshold", { threshold: parsedThreshold }) }}
            <span v-if="parsedThreshold === 0">{{ t("matrix.emptyZeroHint") }}</span>
          </p>
          <p v-else>{{ t("matrix.emptyQuery", { query: sampleQuery }) }}</p>
          <button
            type="button"
            class="btn btn-primary btn-chip"
            @click="thresholdInput = ''; sampleQuery = ''"
          >
            {{ t("matrix.clearFilters") }}
          </button>
        </div>

        <table v-else class="dm-table">
          <thead>
            <tr>
              <th class="dm-corner" :style="{ zIndex: orderedView.labels.length + 12 }">
                <span>{{ t("matrix.cornerSamples", { count: orderedView.labels.length }) }}</span>
              </th>
              <th
                v-for="(colLabel, cIdx) in orderedView.labels"
                :key="`col-${colLabel}`"
                class="dm-col-head"
                :class="{
                  hovered: hoverCol === cIdx,
                  selected: colLabel === selectedLeftLabel || colLabel === selectedRightLabel,
                }"
                :style="{ zIndex: orderedView.labels.length - cIdx + 5 }"
                :title="colLabel"
              >
                <div class="dm-col-label-wrap">
                  <span
                    v-if="annotationMap.get(colLabel)?.color"
                    class="dm-meta-dot"
                    :style="{ background: annotationMap.get(colLabel).color }"
                  ></span>
                  <span class="dm-col-text">{{ colLabel }}</span>
                </div>
              </th>
            </tr>
          </thead>
          <tbody>
            <tr
              v-for="(row, rIdx) in orderedView.matrix"
              :key="`row-${orderedView.labels[rIdx]}`"
            >
              <th
                class="dm-row-head"
                :class="{
                  hovered: hoverRow === rIdx,
                  selected:
                    orderedView.labels[rIdx] === selectedLeftLabel ||
                    orderedView.labels[rIdx] === selectedRightLabel,
                }"
                :title="orderedView.labels[rIdx]"
              >
                <span
                  v-if="annotationMap.get(orderedView.labels[rIdx])?.segments?.length"
                  class="dm-meta-strip"
                  :title="`${colorBy}: ${annotationMap.get(orderedView.labels[rIdx]).value}`"
                >
                  <span
                    v-for="(seg, sIdx) in annotationMap.get(orderedView.labels[rIdx]).segments"
                    :key="sIdx"
                    class="dm-meta-seg"
                    :style="{ background: seg.color }"
                  ></span>
                </span>
                <span class="dm-row-text">{{ orderedView.labels[rIdx] }}</span>
              </th>
              <td
                v-for="(val, cIdx) in row"
                :key="`${rIdx}-${cIdx}`"
                class="dm-td"
                :class="{
                  'is-crosshair': hoverRow === rIdx || hoverCol === cIdx,
                }"
                @mouseenter="onHoverCell(rIdx, cIdx)"
              >
                <div
                  v-if="isCellVisible(rIdx, cIdx)"
                  class="dm-tile"
                  :class="{
                    'is-diagonal': rIdx === cIdx,
                    'is-dimmed': cellVisual(rIdx, cIdx, val).dimmed,
                    'is-masked': cellVisual(rIdx, cIdx, val).masked,
                    'is-within': cellVisual(rIdx, cIdx, val).withinThreshold,
                    'is-selected': isSelectedCell(orderedView.labels[rIdx], orderedView.labels[cIdx]),
                  }"
                  :style="{
                    backgroundColor: cellVisual(rIdx, cIdx, val).bg,
                    color: cellVisual(rIdx, cIdx, val).fg,
                  }"
                  :title="cellTitle(orderedView.labels[rIdx], orderedView.labels[cIdx], val)"
                  @click="onCellClick(rIdx, cIdx)"
                >
                  <template v-if="cellVisual(rIdx, cIdx, val).masked">·</template>
                  <template v-else-if="showNumbers">{{ val }}</template>
                </div>
              </td>
            </tr>
          </tbody>
        </table>
      </div>

      <PairDetailDrawer
        :open="pairDetailOpen"
        :loading="pairDetailLoading"
        :error="pairDetailError"
        :detail="pairDetail"
        :labels="labels"
        :left-label="selectedLeftLabel"
        :right-label="selectedRightLabel"
        :threshold="parsedThreshold"
        :matching-pairs="thresholdResult.matchingPairs"
        :available-schemes="availableSchemes"
        :selected-scheme="selectedSequenceScheme"
        :has-custom-fasta="hasCustomFasta"
        :is-demo-fasta="isDemoFasta"
        :locale="locale"
        @close="$emit('close-pair-detail')"
        @select-pair="(l, r) => $emit('select-pair', l, r)"
        @update:selected-scheme="$emit('update:selectedSequenceScheme', $event)"
        @upload-fasta="(text, name) => $emit('upload-fasta', text, name)"
        @clear-fasta="$emit('clear-fasta')"
        @focus-locus="$emit('focus-locus', $event)"
      />
    </div>
  </div>
</template>
