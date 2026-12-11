<script>
import { translate } from "../i18n.js";

const STATUS_KEY_MAP = {
  same_st: "compare.sameSt",
  different_st: "compare.differentSt",
  left_only: "compare.leftOnly",
  right_only: "compare.rightOnly",
};

export default {
  name: "CompareTable",
  props: {
    summary: { type: Object, default: null },
    rows: { type: Array, default: () => [] },
    statusOptions: { type: Array, default: () => [] },
    statusFilter: { type: String, default: "" },
    locale: { type: String, default: "en" },
  },
  emits: ["update:statusFilter"],
  methods: {
    t(key, params) {
      return translate(this.locale, key, params);
    },
    statusLabel(status) {
      const key = STATUS_KEY_MAP[status];
      return key ? this.t(key) : status;
    },
  },
};
</script>
<template>
  <div class="matrix-panel">
    <div v-if="summary" class="compare-summary-grid">
      <div class="metric"><span>{{ t("compare.matched") }}</span><strong>{{ summary.matched_samples }}</strong></div>
      <div class="metric"><span>{{ t("compare.sameSt") }}</span><strong>{{ summary.same_st }}</strong></div>
      <div class="metric"><span>{{ t("compare.differentSt") }}</span><strong>{{ summary.different_st }}</strong></div>
      <div class="metric"><span>{{ t("compare.locusDiff") }}</span><strong>{{ summary.samples_with_locus_differences }}</strong></div>
      <div class="metric"><span>{{ t("compare.leftOnly") }}</span><strong>{{ summary.left_only }}</strong></div>
      <div class="metric"><span>{{ t("compare.rightOnly") }}</span><strong>{{ summary.right_only }}</strong></div>
    </div>
    <div class="table-toolbar">
      <select
        :value="statusFilter"
        @change="$emit('update:statusFilter', $event.target.value)"
      >
        <option value="">{{ t("compare.allStatuses") }}</option>
        <option v-for="option in statusOptions" :key="option.value" :value="option.value">
          {{ statusLabel(option.value) }}
        </option>
      </select>
    </div>
    <table class="isolate-table">
      <thead>
        <tr>
          <th>{{ t("compare.colSample") }}</th>
          <th>{{ t("compare.colLeftSt") }}</th>
          <th>{{ t("compare.colRightSt") }}</th>
          <th>{{ t("compare.colDiffLoci") }}</th>
          <th>{{ t("compare.colStatus") }}</th>
        </tr>
      </thead>
      <tbody>
        <tr v-for="row in rows" :key="row.sample_id">
          <td>{{ row.sample_id }}</td>
          <td>{{ row.left_st || '-' }}</td>
          <td>{{ row.right_st || '-' }}</td>
          <td>{{ row.differing_loci_count }}</td>
          <td>{{ statusLabel(row.status) }}</td>
        </tr>
      </tbody>
    </table>
  </div>
</template>
