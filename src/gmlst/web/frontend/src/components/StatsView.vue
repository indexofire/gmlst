<script>
import { formatNumber } from "../format.js";
import { translate } from "../i18n.js";

export default {
  name: "StatsView",
  props: {
    stats: { type: Object, default: null },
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
    <div v-if="!stats" class="stats-empty">
      <p>{{ t("stats.empty") }}</p>
    </div>
    <div v-else class="stats-grid">
      <div class="stats-card">
        <h3>{{ t("stats.overview") }}</h3>
        <div class="stats-metrics">
          <div class="stats-metric"><span>{{ t("stats.samples") }}</span><strong>{{ formatNumber(stats.nodeCount) }}</strong></div>
          <div class="stats-metric"><span>{{ t("stats.edges") }}</span><strong>{{ formatNumber(stats.edgeCount) }}</strong></div>
          <div class="stats-metric"><span>{{ t("stats.clusters") }}</span><strong>{{ formatNumber(stats.clusterCount) }}</strong></div>
          <div class="stats-metric"><span>{{ t("stats.zeroWeightPairs") }}</span><strong>{{ formatNumber(stats.zeroWeightCount) }}</strong></div>
        </div>
      </div>
      <div class="stats-card">
        <h3>{{ t("stats.edgeWeightDist") }}</h3>
        <div class="stats-quartiles">
          <span>{{ t("stats.min") }}: {{ stats.weightMin }}</span>
          <span>{{ t("stats.q25") }}: {{ stats.weightQ25 }}</span>
          <span>{{ t("stats.median") }}: {{ stats.weightMedian }}</span>
          <span>{{ t("stats.q75") }}: {{ stats.weightQ75 }}</span>
          <span>{{ t("stats.max") }}: {{ stats.weightMax }}</span>
        </div>
        <div class="stats-histogram">
          <div
            v-for="bin in stats.histogram"
            :key="bin.label"
            class="stats-hist-bar"
            :style="{ height: Math.max(4, bin.pct * 1.8) + 'px' }"
            :title="`${bin.label}: ${bin.count} (${bin.pct}%)`"
          />
        </div>
        <div class="stats-hist-labels">
          <span>{{ stats.weightMin }}</span>
          <span>{{ stats.weightMax }}</span>
        </div>
      </div>
      <div class="stats-card">
        <h3>{{ t("stats.topDegree") }}</h3>
        <table class="stats-table">
          <thead>
            <tr><th>{{ t("stats.nodeCol") }}</th><th>{{ t("stats.degreeCol") }}</th></tr>
          </thead>
          <tbody>
            <tr v-for="nd in stats.topDegree" :key="nd.label">
              <td>{{ nd.label }}</td>
              <td class="stats-num">{{ formatNumber(nd.degree) }}</td>
            </tr>
          </tbody>
        </table>
      </div>
      <div v-if="stats.outliers.length" class="stats-card stats-card-warning">
        <h3>{{ t("stats.outlierAlerts") }}</h3>
        <div
          v-for="(o, idx) in stats.outliers"
          :key="`${o.source}-${o.target}-${o.weight}-${idx}`"
          class="stats-outlier"
        >
          <span class="stats-outlier-pair">{{ o.source }} ↔ {{ o.target }}</span>
          <span class="stats-outlier-w">w={{ o.weight }}</span>
        </div>
      </div>
    </div>
  </div>
</template>
