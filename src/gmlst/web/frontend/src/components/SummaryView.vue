<script>
import { formatNumber } from "../format.js";
import { translate } from "../i18n.js";

export default {
  name: "SummaryView",
  props: {
    summary: { type: Object, default: null },
    locale: { type: String, default: "en" },
  },
  methods: {
    formatNumber,
    t(key, params) {
      return translate(this.locale, key, params);
    },
  },
};
</script>
<template>
  <div class="stats-view">
    <div v-if="!summary" class="stats-empty">
      <p>{{ t("summary.empty") }}</p>
    </div>
    <div v-else class="summary-container">
      <div class="summary-hero">
        <div class="summary-hero-metric">
          <strong>{{ formatNumber(summary.sample_count) }}</strong>
          <span>{{ t("summary.samples") }}</span>
        </div>
        <div class="summary-hero-metric">
          <strong>{{ formatNumber(summary.mst_summary.edges) }}</strong>
          <span>{{ t("summary.edges") }}</span>
        </div>
        <div class="summary-hero-metric">
          <strong>{{ formatNumber(summary.mst_summary.weight_median) }}</strong>
          <span>{{ t("summary.medianWeight") }}</span>
        </div>
        <div class="summary-hero-metric">
          <strong>{{ formatNumber(summary.cluster_count) }}</strong>
          <span>{{ t("summary.clusters") }}</span>
        </div>
      </div>
      <div v-if="summary.outliers.length" class="summary-section summary-section-warn">
        <h3>{{ t("summary.outliersTitle") }}</h3>
        <div
          v-for="(o, idx) in summary.outliers"
          :key="`${o.source}-${o.target}-${o.weight}-${idx}`"
          class="summary-outlier-row"
        >
          <strong>{{ o.source }} ↔ {{ o.target }}</strong>
          <span class="summary-outlier-w">{{ t("summary.weightEq", { weight: o.weight }) }}</span>
        </div>
      </div>
      <div class="summary-section">
        <h3>{{ t("summary.hubsTitle") }}</h3>
        <div class="summary-hubs">
          <div v-for="nd in summary.top_variable_nodes" :key="nd.label" class="summary-hub">
            <span>{{ nd.label }}</span>
            <strong>{{ nd.degree }}</strong>
          </div>
        </div>
      </div>
      <div class="summary-section">
        <h3>{{ t("summary.suggestedTitle") }}</h3>
        <ul class="summary-suggestions">
          <li v-for="(s, i) in summary.suggested_analysis" :key="i">{{ s }}</li>
        </ul>
      </div>
    </div>
  </div>
</template>
