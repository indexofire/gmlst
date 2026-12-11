<script>
import { translate } from "../i18n.js";

export default {
  name: "EmptyState",
  props: {
    hasProfileInput: { type: Boolean, default: false },
    locale: { type: String, default: "en" },
  },
  emits: [
    "build-mst",
    "build-distance-matrix",
    "build-allele-heatmap",
    "compare-results",
    "load-demo",
  ],
  methods: {
    t(key, params) {
      return translate(this.locale, key, params);
    },
  },
};
</script>
<template>
  <div class="empty-state">
    <div class="empty-state-intro">
      <div class="empty-state-badge-row">
        <div class="empty-state-badge">{{ t("empty.badge") }}</div>
        <button
          type="button"
          class="btn btn-demo-pill"
          @click="$emit('load-demo')"
        >
          {{ t("empty.tryDemo") }}
        </button>
      </div>
      <h2>{{ t("empty.heading") }}</h2>
      <p>{{ t("empty.intro") }}</p>
    </div>
    <div class="empty-state-workflow">
      <p class="section-title">{{ t("empty.workflowTitle") }}</p>
      <div class="workflow-steps workflow-steps-analysis">
        <div class="workflow-step is-active">{{ t("empty.step1") }}</div>
        <div class="workflow-step">{{ t("empty.step2") }}</div>
        <div class="workflow-step is-muted">{{ t("empty.step3") }}</div>
      </div>
    </div>
    <div class="empty-state-entry-grid">
      <button
        class="empty-state-entry empty-state-entry-primary"
        :disabled="!hasProfileInput"
        @click="$emit('build-mst')"
      >
        <span class="empty-state-entry-label">{{ t("empty.entryMstLabel") }}</span>
        <strong>{{ t("empty.entryMstTitle") }}</strong>
        <span>{{ t("empty.entryMstDesc") }}</span>
      </button>
      <button
        class="empty-state-entry"
        :disabled="!hasProfileInput"
        @click="$emit('build-distance-matrix')"
      >
        <span class="empty-state-entry-label">{{ t("empty.entryMatrixLabel") }}</span>
        <strong>{{ t("empty.entryMatrixTitle") }}</strong>
        <span>{{ t("empty.entryMatrixDesc") }}</span>
      </button>
      <button
        class="empty-state-entry"
        :disabled="!hasProfileInput"
        @click="$emit('build-allele-heatmap')"
      >
        <span class="empty-state-entry-label">{{ t("empty.entryHeatmapLabel") }}</span>
        <strong>{{ t("empty.entryHeatmapTitle") }}</strong>
        <span>{{ t("empty.entryHeatmapDesc") }}</span>
      </button>
      <button class="empty-state-entry" @click="$emit('compare-results')">
        <span class="empty-state-entry-label">{{ t("empty.entryCompareLabel") }}</span>
        <strong>{{ t("empty.entryCompareTitle") }}</strong>
        <span>{{ t("empty.entryCompareDesc") }}</span>
      </button>
    </div>
    <div class="empty-state-help-grid">
      <div class="empty-state-help-card">
        <strong>{{ t("empty.helpPassTitle") }}</strong>
        <ul class="empty-state-list">
          <li>{{ t("empty.helpPass1") }}</li>
          <li>{{ t("empty.helpPass2") }}</li>
          <li>{{ t("empty.helpPass3") }}</li>
        </ul>
      </div>
      <div class="empty-state-help-card">
        <strong>{{ t("empty.helpBeforeTitle") }}</strong>
        <ul class="empty-state-list">
          <li v-if="hasProfileInput">{{ t("empty.helpBeforeReady") }}</li>
          <li v-else>{{ t("empty.helpBeforeNeed") }}</li>
          <li>{{ t("empty.helpBeforeHeader") }}</li>
          <li>{{ t("empty.helpBeforeCompare") }}</li>
        </ul>
      </div>
    </div>
  </div>
</template>
