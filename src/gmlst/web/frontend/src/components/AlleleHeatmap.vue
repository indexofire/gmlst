<script>
import { colorMapFor } from "../visualLayout.js";
import { translate } from "../i18n.js";
import {
  buildHeatmapLegend,
  buildSampleAnnotationMap,
  computeHeatmapCellColor,
  prepareHeatmapView,
} from "../matrixHeatmapUtils.js";
import PairDetailDrawer from "./PairDetailDrawer.vue";

const CHUNK_COLS = 128;

export default {
  name: "AlleleHeatmap",
  components: { PairDetailDrawer },
  props: {
    locusQuery: { type: String, default: "" },
    loci: { type: Array, default: () => [] },
    cells: { type: Array, default: () => [] },
    labels: { type: Array, default: () => [] },
    tableRows: { type: Array, default: () => [] },
    colorBy: { type: String, default: "" },
    colorScheme: { type: String, default: "okabe-ito" },
    isDark: { type: Boolean, default: false },
    renderLimit: { type: Number, default: 250 },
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
    "update:locusQuery",
    "export-tsv",
    "export-json",
    "select-pair",
    "close-pair-detail",
    "update:selectedSequenceScheme",
    "upload-fasta",
    "clear-fasta",
    "focus-locus",
  ],
  data() {
    return {
      colorMode: "consensus",
      palette: "viridis",
      rowOrder: "cluster",
      colOrder: "original",
      hideMonomorphic: false,
      maxLoci: 300,
      cellWidth: 18,
      cellHeight: 22,
      showValues: "auto",
      showGrid: true,
      showPolyTrack: true,
      referenceSample: "",
      comparePickA: "",
      comparePickB: "",
      hoverRow: -1,
      hoverCol: -1,
      tooltipX: 0,
      tooltipY: 0,
    };
  },
  computed: {
    colorMap() {
      return this.colorBy
        ? colorMapFor(this.tableRows, this.colorBy, this.colorScheme)
        : new Map();
    },
    prepared() {
      const view = prepareHeatmapView({
        labels: this.labels,
        loci: this.loci,
        cells: this.cells,
        rows: this.tableRows,
        locusQuery: this.locusQuery,
        hideMonomorphic: this.hideMonomorphic,
        maxLoci: this.maxLoci,
        rowOrder: this.rowOrder,
        colOrder: this.colOrder,
        colorBy: this.colorBy,
        colorMap: this.colorMap,
      });
      if (view.labels.length > this.renderLimit) {
        return {
          ...view,
          labels: view.labels.slice(0, this.renderLimit),
          cells: view.cells.slice(0, this.renderLimit),
          rowsTruncated: true,
          totalRowsBeforeSlice: view.labels.length,
        };
      }
      return { ...view, rowsTruncated: false, totalRowsBeforeSlice: view.labels.length };
    },
    effectiveRefSample() {
      if (this.referenceSample && this.prepared.labels.includes(this.referenceSample)) {
        return this.referenceSample;
      }
      return this.prepared.labels[0] || "";
    },
    referenceRowCells() {
      const idx = this.prepared.labels.indexOf(this.effectiveRefSample);
      return idx >= 0 ? this.prepared.cells[idx] : null;
    },
    annotationMap() {
      return buildSampleAnnotationMap(
        this.prepared.labels,
        this.tableRows,
        this.colorBy,
        this.colorMap,
      );
    },
    legend() {
      return buildHeatmapLegend(this.colorMode, this.palette, this.isDark, this.locale);
    },
    maxDistinctAlleles() {
      let max = 1;
      for (const s of this.prepared.locusStats) {
        if (s.distinctCount > max) max = s.distinctCount;
      }
      return max;
    },
    effectiveShowValues() {
      if (this.showValues === "on") return true;
      if (this.showValues === "off") return false;
      return this.cellWidth >= 26 && this.cellHeight >= 16;
    },
    totalGridWidth() {
      return this.prepared.loci.length * this.cellWidth;
    },
    totalGridHeight() {
      return this.prepared.labels.length * this.cellHeight;
    },
    canvasChunks() {
      const total = this.prepared.loci.length;
      const chunks = [];
      for (let start = 0; start < total; start += CHUNK_COLS) {
        const count = Math.min(CHUNK_COLS, total - start);
        chunks.push({
          index: chunks.length,
          startCol: start,
          colCount: count,
          width: count * this.cellWidth,
        });
      }
      return chunks;
    },
    labelStep() {
      if (this.cellWidth >= 14) return 1;
      if (this.cellWidth >= 9) return 2;
      return 4;
    },
    hoveredInfo() {
      const r = this.hoverRow;
      const c = this.hoverCol;
      if (r < 0 || c < 0) return null;
      const sample = this.prepared.labels[r];
      const locus = this.prepared.loci[c];
      const cell = this.prepared.cells[r]?.[c];
      const stat = this.prepared.locusStats[c];
      if (!sample || !locus || !cell) return null;
      const freq =
        cell.state !== "missing_token" && stat?.alleleFreqs?.has(String(cell.value))
          ? Math.round(stat.alleleFreqs.get(String(cell.value)) * 1000) / 10
          : null;
      const ann = this.annotationMap.get(sample);
      return {
        sample,
        locus,
        value: cell.value,
        isMissing: cell.state === "missing_token",
        freq,
        majorAllele: stat?.majorAllele || "-",
        majorPct: stat ? Math.round(stat.majorFreq * 1000) / 10 : 0,
        distinctCount: stat?.distinctCount || 0,
        metaLabel: this.colorBy && ann?.value ? `${this.colorBy}: ${ann.value}` : "",
      };
    },
    activeDensityPreset() {
      if (this.cellWidth <= 10) return "overview";
      if (this.cellWidth >= 32) return "detailed";
      return "standard";
    },
  },
  watch: {
    prepared: {
      handler() {
        this.scheduleDraw();
      },
      deep: false,
    },
    colorMode() {
      this.scheduleDraw();
    },
    palette() {
      this.scheduleDraw();
    },
    cellWidth() {
      this.scheduleDraw();
    },
    cellHeight() {
      this.scheduleDraw();
    },
    showValues() {
      this.scheduleDraw();
    },
    showGrid() {
      this.scheduleDraw();
    },
    referenceSample() {
      this.scheduleDraw();
    },
    isDark() {
      this.scheduleDraw();
    },
  },
  created() {
    this._canvasMap = new Map();
    this._drawRaf = 0;
  },
  mounted() {
    if (!this._canvasMap) this._canvasMap = new Map();
    this.scheduleDraw();
  },
  beforeUnmount() {
    if (this._drawRaf) window.cancelAnimationFrame(this._drawRaf);
  },
  methods: {
    t(key, params) {
      return translate(this.locale, key, params);
    },
    setCanvasRef(index, el) {
      if (!this._canvasMap) this._canvasMap = new Map();
      if (el) this._canvasMap.set(index, el);
      else this._canvasMap.delete(index);
    },
    applyDensityPreset(preset) {
      if (preset === "overview") {
        this.cellWidth = 8;
        this.cellHeight = 14;
      } else if (preset === "detailed") {
        this.cellWidth = 36;
        this.cellHeight = 26;
      } else {
        this.cellWidth = 18;
        this.cellHeight = 22;
      }
    },
    scheduleDraw() {
      if (this._drawRaf) window.cancelAnimationFrame(this._drawRaf);
      this._drawRaf = window.requestAnimationFrame(() => {
        this._drawRaf = 0;
        this.drawAllChunks();
      });
    },
    drawAllChunks() {
      if (!this._canvasMap) return;
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const cw = this.cellWidth;
      const ch = this.cellHeight;
      const rows = this.prepared.cells;
      const stats = this.prepared.locusStats;
      const rowCount = rows.length;
      const showText = this.effectiveShowValues;
      const gridColor = this.isDark ? "rgba(15, 23, 42, 0.55)" : "rgba(255, 255, 255, 0.72)";
      const hatchColor = this.isDark ? "rgba(148, 163, 184, 0.45)" : "rgba(100, 116, 139, 0.42)";
      const refCells = this.colorMode === "reference" ? this.referenceRowCells : null;

      for (const chunk of this.canvasChunks) {
        const canvas = this._canvasMap.get(chunk.index);
        if (!canvas) continue;
        const cssW = Math.max(1, chunk.width);
        const cssH = Math.max(1, this.totalGridHeight);
        const targetW = Math.round(cssW * dpr);
        const targetH = Math.round(cssH * dpr);
        if (canvas.width !== targetW || canvas.height !== targetH) {
          canvas.width = targetW;
          canvas.height = targetH;
        }
        const ctx = canvas.getContext("2d");
        if (!ctx) continue;
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        ctx.clearRect(0, 0, cssW, cssH);

        if (showText) {
          const fontSize = Math.max(9, Math.min(12, Math.floor(Math.min(cw * 0.44, ch * 0.56))));
          ctx.font = `600 ${fontSize}px "JetBrains Mono", monospace`;
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
        }

        for (let r = 0; r < rowCount; r += 1) {
          const y = r * ch;
          const row = rows[r];
          for (let offset = 0; offset < chunk.colCount; offset += 1) {
            const c = chunk.startCol + offset;
            const x = offset * cw;
            const cell = row[c];
            const visual = computeHeatmapCellColor(cell, stats[c], {
              mode: this.colorMode,
              palette: this.palette,
              refCell: refCells ? refCells[c] : null,
              isDark: this.isDark,
            });
            ctx.fillStyle = visual.bg;
            ctx.fillRect(x, y, cw, ch);

            if (visual.isMissing && cw >= 6 && ch >= 8) {
              ctx.strokeStyle = hatchColor;
              ctx.lineWidth = 1;
              ctx.beginPath();
              ctx.moveTo(x + 2, y + ch - 2);
              ctx.lineTo(x + cw - 2, y + 2);
              ctx.stroke();
            }

            if (showText && cell?.value) {
              ctx.fillStyle = visual.fg;
              const txt = String(cell.value);
              ctx.fillText(txt.length > 5 ? `${txt.slice(0, 4)}…` : txt, x + cw / 2, y + ch / 2);
            }
          }
        }

        if (this.showGrid && cw >= 5 && ch >= 8) {
          ctx.strokeStyle = gridColor;
          ctx.lineWidth = 1;
          ctx.beginPath();
          for (let offset = 0; offset <= chunk.colCount; offset += 1) {
            const gx = offset * cw + 0.5;
            ctx.moveTo(gx, 0);
            ctx.lineTo(gx, cssH);
          }
          for (let r = 0; r <= rowCount; r += 1) {
            const gy = r * ch + 0.5;
            ctx.moveTo(0, gy);
            ctx.lineTo(cssW, gy);
          }
          ctx.stroke();
        }
      }
    },
    onCanvasMouseMove(event) {
      const wrap = this.$refs.canvasWrap;
      if (!wrap) return;
      const rect = wrap.getBoundingClientRect();
      const x = event.clientX - rect.left;
      const y = event.clientY - rect.top;
      const col = Math.floor(x / this.cellWidth);
      const row = Math.floor(y / this.cellHeight);
      if (
        row >= 0 &&
        row < this.prepared.labels.length &&
        col >= 0 &&
        col < this.prepared.loci.length
      ) {
        this.hoverRow = row;
        this.hoverCol = col;
        this.tooltipX = event.clientX + 14;
        this.tooltipY = event.clientY + 14;
      } else {
        this.clearHover();
      }
    },
    clearHover() {
      this.hoverRow = -1;
      this.hoverCol = -1;
    },
    onCanvasClick() {
      if (this.hoverRow < 0) return;
      const lbl = this.prepared.labels[this.hoverRow];
      if (lbl) this.pickRowForCompare(lbl);
    },
    pickRowForCompare(label) {
      if (!this.comparePickA || this.comparePickA === label) {
        this.comparePickA = label;
        if (this.comparePickB === label) this.comparePickB = "";
        return;
      }
      if (!this.comparePickB || this.comparePickB === label) {
        this.comparePickB = label;
        return;
      }
      this.comparePickA = this.comparePickB;
      this.comparePickB = label;
    },
    comparePickedPair() {
      if (!this.comparePickA || !this.comparePickB || this.comparePickA === this.comparePickB) {
        return;
      }
      this.$emit("select-pair", this.comparePickA, this.comparePickB);
    },
    sparkBarHeight(stat) {
      if (!stat || stat.distinctCount <= 1) return 2;
      return Math.max(4, Math.round((stat.distinctCount / Math.max(2, this.maxDistinctAlleles)) * 20));
    },
  },
};
</script>
<template>
  <div class="heatmap-workspace">
    <div class="workspace-top">
    <div class="viz-subtoolbar">
      <div class="subtoolbar-group">
        <select v-model="colorMode" class="subtoolbar-select" :aria-label="t('heatmap.colorModeAria')">
          <option value="consensus">{{ t("heatmap.modeConsensus") }}</option>
          <option value="frequency">{{ t("heatmap.modeFrequency") }}</option>
          <option value="categorical">{{ t("heatmap.modeCategorical") }}</option>
          <option value="reference">{{ t("heatmap.modeReference") }}</option>
        </select>
        <select
          v-if="colorMode === 'reference'"
          v-model="referenceSample"
          class="subtoolbar-select"
          :aria-label="t('heatmap.refAria')"
        >
          <option v-for="lbl in prepared.labels" :key="`ref-${lbl}`" :value="lbl">
            {{ t("heatmap.refPrefix", { label: lbl }) }}
          </option>
        </select>
        <select v-model="palette" class="subtoolbar-select" :aria-label="t('heatmap.paletteAria')">
          <option value="viridis">{{ t("heatmap.paletteViridis") }}</option>
          <option value="ylgnbu">{{ t("heatmap.paletteYlgnbu") }}</option>
          <option value="rdylbu">{{ t("heatmap.paletteRdylbu") }}</option>
          <option value="plasma">{{ t("heatmap.palettePlasma") }}</option>
          <option value="outbreak">{{ t("heatmap.paletteOutbreak") }}</option>
        </select>
        <select v-model="rowOrder" class="subtoolbar-select" :aria-label="t('heatmap.rowOrderAria')">
          <option value="cluster">{{ t("heatmap.rowCluster") }}</option>
          <option value="metadata" :disabled="!colorBy">
            {{ t("heatmap.rowMeta", { field: colorBy || t("heatmap.rowMetaDefault") }) }}
          </option>
          <option value="variants_desc">{{ t("heatmap.rowVariantsDesc") }}</option>
          <option value="original">{{ t("heatmap.rowOriginal") }}</option>
        </select>
        <select v-model="colOrder" class="subtoolbar-select" :aria-label="t('heatmap.colOrderAria')">
          <option value="original">{{ t("heatmap.colOriginal") }}</option>
          <option value="polymorphism_desc">{{ t("heatmap.colPolyDesc") }}</option>
          <option value="missing_desc">{{ t("heatmap.colMissingDesc") }}</option>
        </select>
      </div>

      <div class="subtoolbar-group">
        <label class="subtoolbar-check" :title="t('heatmap.onlyPolyTitle')">
          <input type="checkbox" v-model="hideMonomorphic" />
          {{ t("heatmap.onlyPolyLabel", { poly: prepared.polymorphicLociCount, total: prepared.totalLoci }) }}
        </label>
        <input
          :value="locusQuery"
          type="text"
          class="subtoolbar-search"
          :placeholder="t('heatmap.filterLociPlaceholder')"
          :aria-label="t('heatmap.filterLociAria')"
          @input="$emit('update:locusQuery', $event.target.value)"
        />
        <select v-model.number="maxLoci" class="subtoolbar-select" :aria-label="t('heatmap.maxLociAria')">
          <option :value="100">{{ t("heatmap.maxLoci100") }}</option>
          <option :value="300">{{ t("heatmap.maxLoci300") }}</option>
          <option :value="600">{{ t("heatmap.maxLoci600") }}</option>
          <option :value="0">{{ t("heatmap.maxLociAll") }}</option>
        </select>
      </div>

      <div class="subtoolbar-group">
        <div class="preset-pills" role="group" :aria-label="t('heatmap.densityAria')">
          <button
            type="button"
            class="preset-pill"
            :class="{ active: activeDensityPreset === 'overview' }"
            @click="applyDensityPreset('overview')"
          >
            {{ t("heatmap.densityOverview") }}
          </button>
          <button
            type="button"
            class="preset-pill"
            :class="{ active: activeDensityPreset === 'standard' }"
            @click="applyDensityPreset('standard')"
          >
            {{ t("heatmap.densityStandard") }}
          </button>
          <button
            type="button"
            class="preset-pill"
            :class="{ active: activeDensityPreset === 'detailed' }"
            @click="applyDensityPreset('detailed')"
          >
            {{ t("heatmap.densityDetailed") }}
          </button>
        </div>
        <label class="subtoolbar-slider-label" :title="t('heatmap.widthTitle')">
          {{ t("heatmap.widthLabel", { px: cellWidth }) }}
          <input type="range" min="6" max="48" step="2" v-model.number="cellWidth" />
        </label>
        <label class="subtoolbar-slider-label" :title="t('heatmap.heightTitle')">
          {{ t("heatmap.heightLabel", { px: cellHeight }) }}
          <input type="range" min="12" max="32" step="2" v-model.number="cellHeight" />
        </label>
        <select v-model="showValues" class="subtoolbar-select" :aria-label="t('heatmap.valuesAria')">
          <option value="auto">{{ t("heatmap.valuesAuto") }}</option>
          <option value="on">{{ t("heatmap.valuesOn") }}</option>
          <option value="off">{{ t("heatmap.valuesOff") }}</option>
        </select>
        <label class="subtoolbar-check">
          <input type="checkbox" v-model="showGrid" />
          {{ t("heatmap.gridCheck") }}
        </label>
        <label class="subtoolbar-check">
          <input type="checkbox" v-model="showPolyTrack" />
          {{ t("heatmap.polyTrackCheck") }}
        </label>
      </div>

      <div class="subtoolbar-group subtoolbar-right">
        <div v-if="legend.type === 'gradient'" class="colorbar-legend">
          <span>{{ legend.startLabel }}</span>
          <span
            class="colorbar-swatch"
            :style="{ background: `linear-gradient(90deg, ${legend.stops.join(', ')})` }"
          ></span>
          <span>{{ legend.endLabel }}</span>
        </div>
        <div v-else class="hm-legend-swatches">
          <span v-for="item in legend.items" :key="item.label" class="hm-legend-item">
            <span
              class="hm-legend-box"
              :class="{ hatched: item.hatched }"
              :style="{ backgroundColor: item.color }"
            ></span>
            {{ item.label }}
          </span>
        </div>
        <button
          v-if="comparePickA && comparePickB"
          type="button"
          class="btn btn-primary btn-chip"
          @click="comparePickedPair"
        >
          {{ t("heatmap.comparePairBtn", { a: comparePickA, b: comparePickB }) }}
        </button>
        <button type="button" class="btn btn-secondary btn-chip" @click="$emit('export-tsv')">
          TSV
        </button>
        <button type="button" class="btn btn-secondary btn-chip" @click="$emit('export-json')">
          JSON
        </button>
      </div>
    </div>
    <div v-if="prepared.rowsTruncated || prepared.lociTruncated" class="status-message warn">
      {{ t("heatmap.truncatedBase", { samples: prepared.labels.length, loci: prepared.loci.length }) }}
      <span v-if="prepared.lociTruncated">{{ t("heatmap.truncatedLoci", { total: prepared.totalMatchingLoci }) }}</span>
      <span v-if="prepared.hiddenMonomorphicCount">{{ t("heatmap.truncatedMono", { count: prepared.hiddenMonomorphicCount }) }}</span>
    </div>
    </div>

    <div class="heatmap-body-split">
      <div class="heatmap-scroll-stage">
        <div v-if="!prepared.loci.length || !prepared.labels.length" class="matrix-empty-filter">
          <h3>{{ t("heatmap.emptyTitle") }}</h3>
          <p>{{ t("heatmap.emptyHint") }}</p>
        </div>

        <div v-else class="hm-canvas-layout">
          <div class="hm-sticky-top">
            <div class="hm-top-corner" :class="{ 'has-meta': Boolean(colorBy) }">
              <span>{{ t("heatmap.cornerSamples", { count: prepared.labels.length }) }}</span>
              <span v-if="colorBy" class="hm-meta-col-title">{{ colorBy }}</span>
            </div>
            <div class="hm-locus-header-strip" :style="{ width: `${totalGridWidth}px` }">
              <div class="hm-locus-names" :style="{ width: `${totalGridWidth}px` }">
                <div
                  v-for="(locus, cIdx) in prepared.loci"
                  :key="locus"
                  class="hm-locus-col"
                  :class="{ hovered: hoverCol === cIdx }"
                  :style="{ width: `${cellWidth}px` }"
                  :title="t('heatmap.locusTitle', { locus, count: prepared.locusStats[cIdx]?.distinctCount || 0 })"
                >
                  <span
                    v-if="cIdx % labelStep === 0 || hoverCol === cIdx"
                    class="hm-locus-label"
                  >
                    {{ locus }}
                  </span>
                </div>
              </div>
              <div v-if="showPolyTrack" class="hm-poly-track" :style="{ width: `${totalGridWidth}px` }">
                <div
                  v-for="(stat, cIdx) in prepared.locusStats"
                  :key="`p-${stat.locus}`"
                  class="hm-poly-cell"
                  :class="{ hovered: hoverCol === cIdx }"
                  :style="{ width: `${cellWidth}px` }"
                  :title="t('heatmap.polyTitle', { locus: stat.locus, distinct: stat.distinctCount, missing: stat.missingCount })"
                >
                  <span
                    class="hm-poly-bar"
                    :class="{ mono: !stat.polymorphic }"
                    :style="{ height: `${sparkBarHeight(stat)}px` }"
                  ></span>
                </div>
              </div>
            </div>
          </div>

          <div class="hm-main-row">
            <div class="hm-sticky-left" :class="{ 'has-meta': Boolean(colorBy) }">
              <div
                v-for="(lbl, rIdx) in prepared.labels"
                :key="lbl"
                class="hm-sample-row"
                :class="{
                  hovered: hoverRow === rIdx,
                  'pick-a': comparePickA === lbl,
                  'pick-b': comparePickB === lbl,
                }"
                :style="{ height: `${cellHeight}px` }"
                :title="t('heatmap.rowTitle', { label: lbl })"
                @click="pickRowForCompare(lbl)"
              >
                <span class="hm-sample-name">
                  <span v-if="comparePickA === lbl" class="hm-pick-badge">A</span>
                  <span v-else-if="comparePickB === lbl" class="hm-pick-badge pick-b">B</span>
                  {{ lbl }}
                </span>
                <span
                  v-if="colorBy"
                  class="hm-meta-track"
                  :title="`${colorBy}: ${annotationMap.get(lbl)?.value || '-'}`"
                >
                  <span
                    v-for="(seg, sIdx) in annotationMap.get(lbl)?.segments || []"
                    :key="sIdx"
                    class="hm-meta-seg"
                    :style="{ backgroundColor: seg.color }"
                  ></span>
                </span>
              </div>
            </div>

            <div
              ref="canvasWrap"
              class="hm-canvas-wrap"
              :style="{ width: `${totalGridWidth}px`, height: `${totalGridHeight}px` }"
              @mousemove="onCanvasMouseMove"
              @mouseleave="clearHover"
              @click="onCanvasClick"
            >
              <canvas
                v-for="chunk in canvasChunks"
                :key="chunk.index"
                :ref="(el) => setCanvasRef(chunk.index, el)"
                class="hm-canvas-chunk"
                :style="{ width: `${chunk.width}px`, height: `${totalGridHeight}px` }"
              ></canvas>

              <div
                v-if="hoverRow >= 0"
                class="hm-crosshair-row"
                :style="{ top: `${hoverRow * cellHeight}px`, height: `${cellHeight}px` }"
              ></div>
              <div
                v-if="hoverCol >= 0"
                class="hm-crosshair-col"
                :style="{ left: `${hoverCol * cellWidth}px`, width: `${cellWidth}px` }"
              ></div>
              <div
                v-if="hoverRow >= 0 && hoverCol >= 0"
                class="hm-crosshair-cell"
                :style="{
                  top: `${hoverRow * cellHeight}px`,
                  left: `${hoverCol * cellWidth}px`,
                  width: `${cellWidth}px`,
                  height: `${cellHeight}px`,
                }"
              ></div>
            </div>
          </div>
        </div>

        <div
          v-if="hoveredInfo"
          class="hm-floating-tooltip"
          :style="{ left: `${tooltipX}px`, top: `${tooltipY}px` }"
        >
          <div class="hm-tt-head">{{ hoveredInfo.sample }} · {{ hoveredInfo.locus }}</div>
          <div v-if="hoveredInfo.metaLabel" class="hm-tt-line">{{ hoveredInfo.metaLabel }}</div>
          <div class="hm-tt-line">
            {{ t("heatmap.ttAllele") }}<strong>{{ hoveredInfo.isMissing ? t("heatmap.ttMissing", { val: hoveredInfo.value }) : hoveredInfo.value }}</strong>
            <span v-if="hoveredInfo.freq !== null">{{ t("heatmap.ttFreq", { pct: hoveredInfo.freq }) }}</span>
          </div>
          <div class="hm-tt-line">
            {{ t("heatmap.ttMajor", { major: hoveredInfo.majorAllele, pct: hoveredInfo.majorPct, distinct: hoveredInfo.distinctCount }) }}
          </div>
        </div>
      </div>

      <PairDetailDrawer
        :open="pairDetailOpen"
        :loading="pairDetailLoading"
        :error="pairDetailError"
        :detail="pairDetail"
        :labels="labels"
        :left-label="selectedLeftLabel"
        :right-label="selectedRightLabel"
        :threshold="null"
        :matching-pairs="[]"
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
