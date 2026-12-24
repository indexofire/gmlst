<script>
import { formatAlignmentBlocks } from "../matrixHeatmapUtils.js";
import { readFileWithSizeCheck } from "../fileInput.js";
import { translate } from "../i18n.js";

export default {
  name: "PairDetailDrawer",
  props: {
    open: { type: Boolean, default: false },
    loading: { type: Boolean, default: false },
    error: { type: String, default: "" },
    detail: { type: Object, default: null },
    labels: { type: Array, default: () => [] },
    leftLabel: { type: String, default: "" },
    rightLabel: { type: String, default: "" },
    threshold: { type: [Number, String, Object], default: null },
    matchingPairs: { type: Array, default: () => [] },
    availableSchemes: { type: Array, default: () => [] },
    selectedScheme: { type: String, default: "auto" },
    hasCustomFasta: { type: Boolean, default: false },
    isDemoFasta: { type: Boolean, default: false },
    locale: { type: String, default: "en" },
  },
  emits: [
    "close",
    "select-pair",
    "update:selectedScheme",
    "upload-fasta",
    "clear-fasta",
    "focus-locus",
  ],
  data() {
    return {
      activeTab: "detail",
      draftLeft: this.leftLabel || "",
      draftRight: this.rightLabel || "",
      locusSearch: "",
      diffTypeFilter: "all",
      selectedLocus: "",
      windowsOnly: false,
      showFastaLoader: false,
      fastaPasteText: "",
      fastaError: "",
      pairSearch: "",
    };
  },
  watch: {
    leftLabel(val) {
      this.draftLeft = val || "";
    },
    rightLabel(val) {
      this.draftRight = val || "";
    },
    detail: {
      immediate: true,
      handler(next) {
        if (!next || !Array.isArray(next.differences)) {
          this.selectedLocus = "";
          return;
        }
        const stillExists = next.differences.some((d) => d.locus === this.selectedLocus);
        if (!stillExists) {
          const withSeq = next.differences.find((d) => d.sequence_diff?.available);
          this.selectedLocus = (withSeq || next.differences[0])?.locus || "";
        }
        const active = next.differences.find((d) => d.locus === this.selectedLocus);
        const alignLen = active?.sequence_diff?.alignment_length || 0;
        const mutCount = active?.sequence_diff?.mutations?.length || 0;
        this.windowsOnly = alignLen > 240 && mutCount > 0 && mutCount <= 12;
      },
    },
  },
  computed: {
    summary() {
      return this.detail?.summary || null;
    },
    seqSummary() {
      return this.detail?.sequence_summary || null;
    },
    differences() {
      return this.detail?.differences || [];
    },
    alleleDiffCount() {
      return this.differences.filter((d) => d.type === "allele_difference").length;
    },
    missingDiffCount() {
      return this.differences.filter((d) => d.type !== "allele_difference").length;
    },
    filteredDifferences() {
      const q = this.locusSearch.trim().toLowerCase();
      return this.differences.filter((d) => {
        if (this.diffTypeFilter === "allele_difference" && d.type !== "allele_difference") {
          return false;
        }
        if (this.diffTypeFilter === "missing" && d.type === "allele_difference") {
          return false;
        }
        if (q) {
          const hay = `${d.locus} ${d.left_raw} ${d.right_raw}`.toLowerCase();
          if (!hay.includes(q)) return false;
        }
        return true;
      });
    },
    selectedEntry() {
      if (!this.selectedLocus) return null;
      return this.differences.find((d) => d.locus === this.selectedLocus) || null;
    },
    selectedSeqDiff() {
      return this.selectedEntry?.sequence_diff || null;
    },
    alignmentBlocks() {
      const sd = this.selectedSeqDiff;
      if (!sd || !sd.aligned_left || !sd.aligned_right) return [];
      return formatAlignmentBlocks(sd.aligned_left, sd.midline || "", sd.aligned_right, {
        lineWidth: 60,
        windowsOnly: this.windowsOnly,
        contextBp: 30,
      });
    },
    minimapMarkers() {
      const sd = this.selectedSeqDiff;
      if (!sd || !sd.alignment_length || !sd.mutations?.length) return [];
      const total = Math.max(1, sd.alignment_length);
      return sd.mutations.map((m) => ({
        x: Math.max(2, Math.min(358, ((m.align_pos - 0.5) / total) * 356 + 2)),
        kind: m.kind,
        label: m.aa_change ? `${m.label} (${m.aa_change})` : m.label,
      }));
    },
    sequenceSourceBadge() {
      if (this.hasCustomFasta && !this.isDemoFasta) return this.t("pair.sourceCustomFasta");
      if (this.seqSummary?.scheme_used) {
        return this.t("pair.sourceLocalScheme", { scheme: this.seqSummary.scheme_used });
      }
      if (this.isDemoFasta && this.seqSummary?.resolved_loci_count > 0) {
        return this.t("pair.sourceDemoSeq");
      }
      if (this.seqSummary?.resolved_loci_count > 0) return this.t("pair.sourceResolvedSeq");
      return this.t("pair.sourceNone");
    },
    filteredMatchingPairs() {
      const q = this.pairSearch.trim().toLowerCase();
      const list = q
        ? this.matchingPairs.filter(
            (p) =>
              p.leftLabel.toLowerCase().includes(q) ||
              p.rightLabel.toLowerCase().includes(q),
          )
        : this.matchingPairs;
      return list.slice(0, 400);
    },
    hasActiveThreshold() {
      return this.threshold !== null && this.threshold !== "" && this.threshold !== undefined;
    },
  },
  methods: {
    t(key, params) {
      return translate(this.locale, key, params);
    },
    applyPairSelection() {
      if (!this.draftLeft || !this.draftRight || this.draftLeft === this.draftRight) return;
      this.activeTab = "detail";
      this.$emit("select-pair", this.draftLeft, this.draftRight);
    },
    swapSamples() {
      const prevL = this.draftLeft;
      this.draftLeft = this.draftRight;
      this.draftRight = prevL;
      this.applyPairSelection();
    },
    pickPair(pair) {
      this.activeTab = "detail";
      this.$emit("select-pair", pair.leftLabel, pair.rightLabel);
    },
    selectLocus(entry) {
      this.selectedLocus = entry.locus;
      if (entry.type === "allele_difference" && entry.sequence_diff && !entry.sequence_diff.aligned_left) {
        this.$emit("focus-locus", entry.locus);
      }
    },
    markerColor(kind) {
      if (kind === "transition") return "#2563eb";
      if (kind === "transversion") return "#d97706";
      return "#dc2626";
    },
    effectLabel(effect) {
      if (effect === "synonymous") return this.t("pair.effSyn");
      if (effect === "missense") return this.t("pair.effMis");
      if (effect === "nonsense") return this.t("pair.effNon");
      if (effect === "inframe_deletion" || effect === "inframe_insertion") {
        return this.t("pair.indelInFrame");
      }
      return "";
    },
    kindLabel(kind) {
      if (kind === "transition") return this.t("pair.kindTi");
      if (kind === "transversion") return this.t("pair.kindTv");
      if (kind === "insertion") return this.t("pair.kindIns");
      if (kind === "deletion") return this.t("pair.kindDel");
      return kind;
    },
    async onFastaFileChange(event) {
      const input = event.target;
      const file = input?.files?.[0];
      if (!file) return;
      this.fastaError = "";
      try {
        const text = await readFileWithSizeCheck(file);
        this.$emit("upload-fasta", text, file.name);
        this.showFastaLoader = false;
      } catch (err) {
        this.fastaError = err.message || this.t("pair.fastaReadError");
      } finally {
        if (input) {
          input.value = "";
        }
      }
    },
    applyPastedFasta() {
      if (!this.fastaPasteText.trim()) return;
      this.fastaError = "";
      this.$emit("upload-fasta", this.fastaPasteText, "pasted_alleles.fasta");
      this.showFastaLoader = false;
    },
    downloadText(filename, content, mime) {
      const blob = new Blob([content], { type: mime });
      const url = URL.createObjectURL(blob);
      const link = document.createElement("a");
      link.href = url;
      link.download = filename;
      link.click();
      URL.revokeObjectURL(url);
    },
    exportDifferencesTsv() {
      if (!this.detail) return;
      const header = [
        "locus",
        "left_sample",
        "right_sample",
        "left_allele",
        "right_allele",
        "type",
        "snps",
        "indels",
        "identity_pct",
        "mutations",
      ].join("\t");
      const rows = this.differences.map((d) => {
        const sd = d.sequence_diff;
        const muts = (sd?.mutations || [])
          .map((m) => (m.aa_change ? `${m.label}(${m.aa_change})` : m.label))
          .join(";");
        return [
          d.locus,
          this.detail.left_label,
          this.detail.right_label,
          d.left_raw,
          d.right_raw,
          d.type,
          sd ? sd.snp_count : "",
          sd ? sd.indel_events : "",
          sd ? sd.identity_pct : "",
          muts,
        ].join("\t");
      });
      this.downloadText(
        `pair_diff_${this.detail.left_sample_id}_vs_${this.detail.right_sample_id}.tsv`,
        [header, ...rows].join("\n") + "\n",
        "text/tab-separated-values;charset=utf-8",
      );
    },
    exportDifferencesJson() {
      if (!this.detail) return;
      this.downloadText(
        `pair_diff_${this.detail.left_sample_id}_vs_${this.detail.right_sample_id}.json`,
        JSON.stringify(this.detail, null, 2),
        "application/json;charset=utf-8",
      );
    },
    exportMatchingPairsTsv() {
      const header = "sample_a\tsample_b\tallele_differences";
      const rows = this.matchingPairs.map(
        (p) => `${p.leftLabel}\t${p.rightLabel}\t${p.distance}`,
      );
      this.downloadText(
        this.hasActiveThreshold
          ? `sample_pairs_le_${this.threshold}.tsv`
          : "sample_pairs_all.tsv",
        [header, ...rows].join("\n") + "\n",
        "text/tab-separated-values;charset=utf-8",
      );
    },
  },
};
</script>
<template>
  <aside v-if="open" class="pair-drawer" :aria-label="t('pair.drawerAria')">
    <div class="pair-drawer-head">
      <div class="pair-drawer-tabs" role="tablist">
        <button
          type="button"
          class="pair-tab-btn"
          :class="{ active: activeTab === 'detail' }"
          @click="activeTab = 'detail'"
        >
          {{ t("pair.tabDetail") }}
        </button>
        <button
          type="button"
          class="pair-tab-btn"
          :class="{ active: activeTab === 'pairs' }"
          @click="activeTab = 'pairs'"
        >
          {{ hasActiveThreshold ? t("pair.tabPairsThreshold", { threshold }) : t("pair.tabPairsClosest") }}
          <span class="pair-tab-count">{{ matchingPairs.length }}</span>
        </button>
      </div>
      <button
        type="button"
        class="pair-close-btn"
        :aria-label="t('pair.closeAria')"
        :title="t('pair.closeTitle')"
        @click="$emit('close')"
      >
        ✕
      </button>
    </div>

    <div v-if="activeTab === 'pairs'" class="pair-drawer-body">
      <div class="pair-list-toolbar">
        <input
          v-model="pairSearch"
          type="text"
          class="pair-mini-input"
          :placeholder="t('pair.searchSamplePlaceholder')"
        />
        <button
          type="button"
          class="btn btn-secondary btn-chip"
          :disabled="!matchingPairs.length"
          @click="exportMatchingPairsTsv"
        >
          {{ t("pair.exportTsv") }}
        </button>
      </div>
      <p v-if="!filteredMatchingPairs.length" class="pair-empty-hint">
        {{ t("pair.noMatchingPairs") }}
      </p>
      <table v-else class="pair-mini-table">
        <thead>
          <tr>
            <th>{{ t("pair.colSampleA") }}</th>
            <th>{{ t("pair.colSampleB") }}</th>
            <th class="num-col">{{ t("pair.colDiffCount") }}</th>
          </tr>
        </thead>
        <tbody>
          <tr
            v-for="pair in filteredMatchingPairs"
            :key="`${pair.leftLabel}__${pair.rightLabel}`"
            :class="{
              active:
                (pair.leftLabel === leftLabel && pair.rightLabel === rightLabel) ||
                (pair.leftLabel === rightLabel && pair.rightLabel === leftLabel),
            }"
            @click="pickPair(pair)"
          >
            <td>{{ pair.leftLabel }}</td>
            <td>{{ pair.rightLabel }}</td>
            <td class="num-col">
              <span class="pair-dist-pill">{{ pair.distance }}</span>
            </td>
          </tr>
        </tbody>
      </table>
      <p v-if="matchingPairs.length > 400" class="pair-footnote">
        {{ t("pair.pairsTruncated", { total: matchingPairs.length }) }}
      </p>
    </div>

    <div v-else class="pair-drawer-body">
      <div class="pair-selector-bar">
        <select v-model="draftLeft" class="pair-select" :aria-label="t('pair.sampleAAria')" @change="applyPairSelection">
          <option value="">{{ t("pair.selectSampleA") }}</option>
          <option v-for="lbl in labels" :key="`pl-${lbl}`" :value="lbl">{{ lbl }}</option>
        </select>
        <button
          type="button"
          class="pair-swap-btn"
          :title="t('pair.swapTitle')"
          :aria-label="t('pair.swapAria')"
          @click="swapSamples"
        >
          ⇄
        </button>
        <select v-model="draftRight" class="pair-select" :aria-label="t('pair.sampleBAria')" @change="applyPairSelection">
          <option value="">{{ t("pair.selectSampleB") }}</option>
          <option v-for="lbl in labels" :key="`pr-${lbl}`" :value="lbl">{{ lbl }}</option>
        </select>
      </div>

      <div class="pair-seq-source-bar">
        <span class="pair-source-badge" :class="{ active: (seqSummary?.resolved_loci_count || 0) > 0 }">
          {{ sequenceSourceBadge }}
        </span>
        <select
          v-if="availableSchemes.length"
          :value="selectedScheme"
          class="pair-scheme-select"
          :aria-label="t('pair.schemeAria')"
          @change="$emit('update:selectedScheme', $event.target.value)"
        >
          <option value="auto">{{ t("pair.schemeAuto") }}</option>
          <option v-for="sc in availableSchemes" :key="sc.id" :value="sc.id">
            {{ t("pair.schemeOption", { scheme: sc.scheme, provider: sc.provider, loci: sc.loci_count }) }}
          </option>
        </select>
        <button
          type="button"
          class="pair-link-btn"
          @click="showFastaLoader = !showFastaLoader"
        >
          {{ showFastaLoader ? t("pair.hideFasta") : t("pair.loadFasta") }}
        </button>
        <button
          v-if="hasCustomFasta && !isDemoFasta"
          type="button"
          class="pair-link-btn pair-link-danger"
          @click="$emit('clear-fasta')"
        >
          {{ t("pair.clearBtn") }}
        </button>
      </div>

      <div v-if="showFastaLoader" class="pair-fasta-box">
        <p class="pair-footnote">
          {{ t("pair.fastaHintPrefix") }}<code>&gt;LOC_01_1</code>{{ t("pair.fastaHintMid") }}<code>&gt;arcC_2</code>{{ t("pair.fastaHintSuffix") }}
        </p>
        <input type="file" accept=".fa,.fasta,.tfa,.fna,.txt" @change="onFastaFileChange" />
        <textarea
          v-model="fastaPasteText"
          rows="3"
          placeholder=">LOC_01_1&#10;ATGAAAGCTTAA...&#10;>LOC_01_2&#10;ATGAAAGTTTAA..."
        ></textarea>
        <div v-if="fastaError" class="pair-error-inline">{{ fastaError }}</div>
        <button type="button" class="btn btn-secondary btn-chip" @click="applyPastedFasta">
          {{ t("pair.applyFastaBtn") }}
        </button>
      </div>

      <div v-if="loading" class="pair-status-box">
        {{ t("pair.loading") }}
      </div>
      <div v-else-if="error" class="pair-error-inline">{{ error }}</div>
      <div v-else-if="!detail" class="pair-empty-hint">
        {{ t("pair.emptyIntro") }}
        <ul>
          <li>{{ t("pair.emptyBullet1") }}</li>
          <li>{{ t("pair.emptyBullet2") }}</li>
          <li>{{ t("pair.emptyBullet3") }}</li>
        </ul>
      </div>

      <template v-else>
        <div v-if="detail.left_members.length > 1 || detail.right_members.length > 1" class="pair-members-note">
          <div v-if="detail.left_members.length > 1">
            <strong>{{ t("pair.aggMembersA", { count: detail.left_members.length }) }}</strong>
            {{ detail.left_members.slice(0, 6).join(", ") }}<span v-if="detail.left_members.length > 6"> …</span>
          </div>
          <div v-if="detail.right_members.length > 1">
            <strong>{{ t("pair.aggMembersB", { count: detail.right_members.length }) }}</strong>
            {{ detail.right_members.slice(0, 6).join(", ") }}<span v-if="detail.right_members.length > 6"> …</span>
          </div>
        </div>

        <div class="pair-metrics-bento">
          <div class="pair-metric-card primary">
            <span class="pair-metric-label">{{ t("pair.metricDiffLabel") }}</span>
            <strong class="pair-metric-val">{{ summary.distance }}</strong>
            <span class="pair-metric-sub">
              {{ t("pair.metricDiffSub", { diff: summary.allele_difference_count, total: summary.total_loci }) }}
            </span>
          </div>
          <div class="pair-metric-card">
            <span class="pair-metric-label">{{ t("pair.metricIdentityLabel") }}</span>
            <strong class="pair-metric-val">{{ summary.allele_identity_pct }}%</strong>
            <span class="pair-metric-sub">
              {{ t("pair.metricIdentitySub", { identical: summary.identical_loci, comparable: summary.comparable_loci }) }}
            </span>
          </div>
          <div class="pair-metric-card">
            <span class="pair-metric-label">{{ t("pair.metricMissingLabel") }}</span>
            <strong class="pair-metric-val">
              {{ summary.left_missing_count + summary.right_missing_count + summary.both_missing_count }}
            </strong>
            <span class="pair-metric-sub">
              {{ t("pair.metricMissingSub", { left: summary.left_missing_count, right: summary.right_missing_count, both: summary.both_missing_count }) }}
            </span>
          </div>
          <div class="pair-metric-card">
            <span class="pair-metric-label">{{ t("pair.metricSeqLabel") }}</span>
            <strong class="pair-metric-val">
              <template v-if="seqSummary.resolved_loci_count > 0">
                {{ seqSummary.total_snps }} SNP
              </template>
              <template v-else>—</template>
            </strong>
            <span class="pair-metric-sub">
              <template v-if="seqSummary.resolved_loci_count > 0">
                {{ t("pair.metricSeqSub", { ti: seqSummary.total_transitions, tv: seqSummary.total_transversions, indels: seqSummary.total_indel_events, bases: seqSummary.total_indel_bases }) }}
              </template>
              <template v-else>{{ t("pair.metricSeqMissing") }}</template>
            </span>
          </div>
        </div>

        <section class="pair-section">
          <div class="pair-section-head">
            <h4>{{ t("pair.diffListTitle", { count: differences.length }) }}</h4>
            <div class="pair-section-actions">
              <button type="button" class="pair-link-btn" @click="exportDifferencesTsv">{{ t("pair.exportTsv") }}</button>
              <button type="button" class="pair-link-btn" @click="exportDifferencesJson">JSON</button>
            </div>
          </div>

          <div v-if="differences.length > 0" class="pair-filter-row">
            <input
              v-model="locusSearch"
              type="text"
              class="pair-mini-input"
              :placeholder="t('pair.searchLocusPlaceholder')"
            />
            <div class="pair-filter-pills">
              <button
                type="button"
                class="pair-pill"
                :class="{ active: diffTypeFilter === 'all' }"
                @click="diffTypeFilter = 'all'"
              >
                {{ t("pair.filterAll", { count: differences.length }) }}
              </button>
              <button
                type="button"
                class="pair-pill"
                :class="{ active: diffTypeFilter === 'allele_difference' }"
                @click="diffTypeFilter = 'allele_difference'"
              >
                {{ t("pair.filterVariant", { count: alleleDiffCount }) }}
              </button>
              <button
                v-if="missingDiffCount > 0"
                type="button"
                class="pair-pill"
                :class="{ active: diffTypeFilter === 'missing' }"
                @click="diffTypeFilter = 'missing'"
              >
                {{ t("pair.filterMissing", { count: missingDiffCount }) }}
              </button>
            </div>
          </div>

          <p v-if="!differences.length" class="pair-empty-hint">
            {{ t("pair.zeroDiffHint") }}
          </p>
          <div v-else class="pair-loci-table-wrap">
            <table class="pair-mini-table">
              <thead>
                <tr>
                  <th>{{ t("pair.colLocus") }}</th>
                  <th>{{ t("pair.colSampleA") }}</th>
                  <th>{{ t("pair.colSampleB") }}</th>
                  <th>{{ t("pair.colSeqDiff") }}</th>
                </tr>
              </thead>
              <tbody>
                <tr
                  v-for="entry in filteredDifferences"
                  :key="entry.locus"
                  :class="{ active: selectedLocus === entry.locus }"
                  @click="selectLocus(entry)"
                >
                  <td class="mono-cell">{{ entry.locus }}</td>
                  <td class="mono-cell">
                    {{ entry.left_raw }}
                  </td>
                  <td class="mono-cell">
                    {{ entry.right_raw }}
                  </td>
                  <td>
                    <span v-if="entry.type !== 'allele_difference'" class="diff-tag tag-missing">
                      {{ entry.type === "left_missing" ? t("pair.tagLeftMissing") : t("pair.tagRightMissing") }}
                    </span>
                    <span v-else-if="entry.sequence_diff" class="diff-tag tag-seq">
                      {{ entry.sequence_diff.snp_count }} SNP
                      <template v-if="entry.sequence_diff.indel_events > 0">
                        · {{ entry.sequence_diff.indel_bases }}bp Indel
                      </template>
                      ({{ entry.sequence_diff.identity_pct }}%)
                    </span>
                    <span v-else class="diff-tag tag-allele">{{ t("pair.tagAlleleOnly") }}</span>
                  </td>
                </tr>
              </tbody>
            </table>
          </div>
        </section>

        <section v-if="selectedEntry" class="pair-section pair-seq-section">
          <div class="pair-section-head">
            <h4>
              {{ t("pair.seqDetailTitle") }} · <span class="mono-inline">{{ selectedEntry.locus }}</span>
            </h4>
            <span class="pair-locus-alleles">
              {{ selectedEntry.left_raw }} → {{ selectedEntry.right_raw }}
            </span>
          </div>

          <div v-if="selectedEntry.type !== 'allele_difference'" class="pair-empty-hint">
            {{ t("pair.missingNoAlign", { left: selectedEntry.left_raw, right: selectedEntry.right_raw }) }}
          </div>
          <div v-else-if="!selectedSeqDiff" class="pair-empty-hint">
            {{ t("pair.noRefSeqPrefix") }}<code>{{ selectedEntry.locus }}</code>{{ t("pair.noRefSeqMid") }}<code>{{ selectedEntry.left_allele }}</code> / <code>{{ selectedEntry.right_allele }}</code>{{ t("pair.noRefSeqSuffix") }}
          </div>
          <template v-else>
            <div class="seq-stats-strip">
              <span>A: <strong>{{ selectedSeqDiff.left_length }} bp</strong> (GC {{ selectedSeqDiff.gc_left_pct }}%)</span>
              <span>B: <strong>{{ selectedSeqDiff.right_length }} bp</strong> (GC {{ selectedSeqDiff.gc_right_pct }}%)</span>
              <span>{{ t("pair.identityLabel") }}<strong>{{ selectedSeqDiff.identity_pct }}%</strong></span>
              <span>
                <strong>{{ selectedSeqDiff.snp_count }}</strong> SNP
                ({{ selectedSeqDiff.transitions }} Ti / {{ selectedSeqDiff.transversions }} Tv)
              </span>
              <span v-if="selectedSeqDiff.indel_events > 0">
                <strong>{{ selectedSeqDiff.indel_events }}</strong> Indel ({{ selectedSeqDiff.indel_bases }} bp)
              </span>
            </div>

            <div class="seq-minimap-wrap" :aria-label="t('pair.minimapAria')">
              <div class="seq-minimap-meta">
                <span>1 bp</span>
                <span>{{ t("pair.minimapCaption") }}</span>
                <span>{{ selectedSeqDiff.alignment_length }} bp</span>
              </div>
              <svg class="seq-minimap-svg" viewBox="0 0 360 28" preserveAspectRatio="none">
                <rect x="2" y="11" width="356" height="6" rx="3" class="seq-minimap-track" />
                <g v-for="(mk, idx) in minimapMarkers" :key="idx">
                  <line
                    :x1="mk.x"
                    y1="4"
                    :x2="mk.x"
                    y2="24"
                    :stroke="markerColor(mk.kind)"
                    stroke-width="2.2"
                  />
                  <circle :cx="mk.x" cy="14" r="3" :fill="markerColor(mk.kind)">
                    <title>{{ mk.label }}</title>
                  </circle>
                </g>
              </svg>
            </div>

            <div v-if="selectedSeqDiff.mutations.length" class="seq-mut-table-wrap">
              <table class="pair-mini-table">
                <thead>
                  <tr>
                    <th>{{ t("pair.colPos") }}</th>
                    <th>{{ t("pair.colBaseChange") }}</th>
                    <th>{{ t("pair.colType") }}</th>
                    <th>{{ t("pair.colCodonAa") }}</th>
                  </tr>
                </thead>
                <tbody>
                  <tr v-for="(mut, idx) in selectedSeqDiff.mutations" :key="idx">
                    <td class="mono-cell">{{ mut.pos }}</td>
                    <td class="mono-cell">
                      <span class="mut-label">{{ mut.label }}</span>
                    </td>
                    <td>
                      <span class="mut-kind-pill" :class="`kind-${mut.kind}`">
                        {{ kindLabel(mut.kind) }}
                      </span>
                    </td>
                    <td class="mono-cell">
                      <template v-if="mut.aa_change">
                        {{ mut.codon_left }}→{{ mut.codon_right }}
                        <span class="aa-effect-tag" :class="`eff-${mut.effect}`">
                          {{ mut.aa_change }} ({{ effectLabel(mut.effect) }})
                        </span>
                      </template>
                      <template v-else-if="mut.kind === 'insertion' || mut.kind === 'deletion'">
                        {{ mut.length % 3 === 0 ? t("pair.indelInFrame") : t("pair.indelFrameshift") }} ({{ mut.length }} bp)
                      </template>
                      <template v-else>—</template>
                    </td>
                  </tr>
                </tbody>
              </table>
            </div>

            <div class="seq-align-head">
              <strong>{{ t("pair.alignTitle") }}</strong>
              <label class="seq-toggle-inline">
                <input type="checkbox" v-model="windowsOnly" />
                {{ t("pair.windowsOnly") }}
              </label>
            </div>

            <div v-if="alignmentBlocks.length" class="seq-align-viewer">
              <div v-for="(blk, bIdx) in alignmentBlocks" :key="bIdx" class="seq-align-block">
                <div class="seq-align-row">
                  <span class="seq-row-tag">A</span>
                  <span class="seq-row-coord">{{ blk.leftStart }}</span>
                  <span class="seq-bases">
                    <span
                      v-for="(c, cIdx) in blk.cols"
                      :key="cIdx"
                      class="seq-ch"
                      :class="`ch-${c.kind}`"
                    >{{ c.l }}</span>
                  </span>
                  <span class="seq-row-coord">{{ blk.leftEnd }}</span>
                </div>
                <div class="seq-align-row seq-mid-row">
                  <span class="seq-row-tag"></span>
                  <span class="seq-row-coord"></span>
                  <span class="seq-bases">
                    <span
                      v-for="(c, cIdx) in blk.cols"
                      :key="cIdx"
                      class="seq-ch"
                      :class="`mid-${c.kind}`"
                    >{{ c.m }}</span>
                  </span>
                  <span class="seq-row-coord"></span>
                </div>
                <div class="seq-align-row">
                  <span class="seq-row-tag">B</span>
                  <span class="seq-row-coord">{{ blk.rightStart }}</span>
                  <span class="seq-bases">
                    <span
                      v-for="(c, cIdx) in blk.cols"
                      :key="cIdx"
                      class="seq-ch"
                      :class="`ch-${c.kind}`"
                    >{{ c.r }}</span>
                  </span>
                  <span class="seq-row-coord">{{ blk.rightEnd }}</span>
                </div>
              </div>
            </div>
          </template>
        </section>
      </template>
    </div>
  </aside>
</template>
