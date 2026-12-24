<script>
import { translate } from "../i18n.js";
import {
  buildSampleAlleleEntries,
  filterSampleAlleleEntries,
  sampleProfileToTsv,
  summarizeProfileKey,
} from "../sampleProfile.js";
import { downloadBlob } from "../tableExport.js";

const PAGE_STEP = 120;

export default {
  name: "SampleProfileDrawer",
  props: {
    open: { type: Boolean, default: false },
    row: { type: Object, default: null },
    locusNames: { type: Array, default: () => [] },
    metadataFields: { type: Array, default: () => [] },
    locale: { type: String, default: "en" },
  },
  emits: ["close", "select-compare"],
  data() {
    return {
      alleleQuery: "",
      statusFilter: "all",
      displayLimit: PAGE_STEP,
      copiedNotice: false,
      _copyTimer: null,
    };
  },
  watch: {
    row() {
      this.alleleQuery = "";
      this.statusFilter = "all";
      this.displayLimit = PAGE_STEP;
      this.copiedNotice = false;
    },
    alleleQuery() {
      this.displayLimit = PAGE_STEP;
    },
    statusFilter() {
      this.displayLimit = PAGE_STEP;
    },
  },
  beforeUnmount() {
    if (this._copyTimer) {
      window.clearTimeout(this._copyTimer);
      this._copyTimer = null;
    }
  },
  computed: {
    profileSummary() {
      return summarizeProfileKey(this.row?.profile_key || "");
    },
    allEntries() {
      return buildSampleAlleleEntries(this.row?.profile_key || "", this.locusNames);
    },
    filteredEntries() {
      return filterSampleAlleleEntries(this.allEntries, {
        query: this.alleleQuery,
        status: this.statusFilter,
      });
    },
    visibleEntries() {
      return this.filteredEntries.slice(0, this.displayLimit);
    },
    remainingCount() {
      return Math.max(0, this.filteredEntries.length - this.visibleEntries.length);
    },
    metadataPairs() {
      if (!this.row) return [];
      const meta = this.row.meta || {};
      const seen = new Set();
      const pairs = [];
      for (const field of this.metadataFields || []) {
        const val = meta[field];
        if (val !== undefined && val !== null && String(val).trim() !== "") {
          pairs.push({ key: field, value: String(val) });
          seen.add(field);
        }
      }
      for (const [key, val] of Object.entries(meta)) {
        if (seen.has(key)) continue;
        if (val !== undefined && val !== null && String(val).trim() !== "") {
          pairs.push({ key, value: String(val) });
        }
      }
      return pairs;
    },
    memberList() {
      return Array.isArray(this.row?.members) ? this.row.members : [];
    },
    hasCluster() {
      const cid = this.row?.cluster_id;
      return cid !== undefined && cid !== null && String(cid) !== "" && Number(cid) >= 0;
    },
  },
  methods: {
    t(key, params) {
      return translate(this.locale, key, params);
    },
    showMore() {
      this.displayLimit += PAGE_STEP;
    },
    showAll() {
      this.displayLimit = this.filteredEntries.length;
    },
    async copyProfile() {
      if (!this.row) return;
      const text = sampleProfileToTsv(this.row.sample_id, this.filteredEntries);
      try {
        if (navigator?.clipboard?.writeText) {
          await navigator.clipboard.writeText(text);
        }
        this.copiedNotice = true;
        if (this._copyTimer) window.clearTimeout(this._copyTimer);
        this._copyTimer = window.setTimeout(() => {
          this.copiedNotice = false;
        }, 1800);
      } catch {
        // Fallback: trigger TSV download if clipboard is unavailable
        this.exportProfileTsv();
      }
    },
    exportProfileTsv() {
      if (!this.row) return;
      const safeName = String(this.row.sample_id || "sample").replace(/[^a-zA-Z0-9._-]+/g, "_");
      const content = sampleProfileToTsv(this.row.sample_id, this.filteredEntries);
      downloadBlob(`${safeName}_alleles.tsv`, content, "text/tab-separated-values;charset=utf-8");
    },
  },
};
</script>

<template>
  <div
    v-if="open && row"
    class="profile-drawer-backdrop"
    role="dialog"
    aria-modal="true"
    :aria-label="t('profileDrawer.aria', { sample: row.sample_id })"
    @click.self="$emit('close')"
  >
    <aside class="profile-drawer">
      <header class="profile-drawer-head">
        <div class="profile-drawer-title-group">
          <h2 class="profile-drawer-title" :title="row.sample_id">{{ row.sample_id }}</h2>
          <div class="profile-drawer-badges">
            <span v-if="row.meta?.ST" class="profile-meta-badge accent">ST {{ row.meta.ST }}</span>
            <span v-if="hasCluster" class="profile-meta-badge">
              {{ t("studio.clusterTitle", { id: row.cluster_id }) }}
            </span>
            <span v-if="row.member_count > 1" class="profile-meta-badge">
              {{ t("profileDrawer.membersCount", { count: row.member_count }) }}
            </span>
          </div>
        </div>
        <button
          type="button"
          class="pair-close-btn"
          :title="t('profileDrawer.close')"
          :aria-label="t('profileDrawer.close')"
          @click="$emit('close')"
        >
          ✕
        </button>
      </header>

      <div class="profile-drawer-body">
        <!-- Typing & Metadata Summary -->
        <section v-if="metadataPairs.length || memberList.length > 1" class="profile-drawer-section">
          <div class="profile-section-head">
            <span class="profile-section-title">{{ t("profileDrawer.typingMetaTitle") }}</span>
          </div>
          <div v-if="metadataPairs.length" class="profile-meta-grid">
            <div v-for="item in metadataPairs" :key="item.key" class="profile-meta-cell">
              <span class="profile-meta-key">{{ item.key }}</span>
              <span class="profile-meta-val" :title="item.value">{{ item.value }}</span>
            </div>
          </div>
          <div v-if="memberList.length > 1" class="profile-members-box">
            <span class="profile-meta-key">
              {{ t("profileDrawer.aggregatedSamples", { count: memberList.length }) }}
            </span>
            <div class="profile-members-chips">
              <span v-for="m in memberList.slice(0, 30)" :key="m" class="profile-member-chip">
                {{ m }}
              </span>
              <span v-if="memberList.length > 30" class="profile-member-chip muted">
                +{{ memberList.length - 30 }}
              </span>
            </div>
          </div>
        </section>

        <!-- Allele Completeness & Actions -->
        <section class="profile-drawer-section">
          <div class="profile-section-head">
            <span class="profile-section-title">
              {{ t("profileDrawer.allelesTitle", { total: profileSummary.total }) }}
            </span>
            <div class="profile-section-actions">
              <button type="button" class="studio-field-chip" @click="copyProfile">
                {{ copiedNotice ? t("profileDrawer.copied") : t("profileDrawer.copyTsv") }}
              </button>
              <button type="button" class="studio-field-chip" @click="exportProfileTsv">
                {{ t("profileDrawer.downloadTsv") }}
              </button>
              <button
                type="button"
                class="studio-field-chip accent"
                @click="$emit('select-compare', row.sample_id)"
              >
                {{ t("profileDrawer.useForDiff") }}
              </button>
            </div>
          </div>

          <div class="profile-completeness-card">
            <div class="profile-completeness-stats">
              <span>
                <strong>{{ profileSummary.called }}</strong> / {{ profileSummary.total }}
                {{ t("profileDrawer.calledLabel") }}
              </span>
              <span class="profile-completeness-pct">{{ profileSummary.completenessPct }}%</span>
            </div>
            <div class="profile-completeness-track" aria-hidden="true">
              <span
                class="profile-completeness-fill"
                :style="{ width: `${profileSummary.completenessPct}%` }"
              ></span>
            </div>
          </div>

          <!-- Search + Status Filter -->
          <div class="profile-allele-controls">
            <input
              v-model="alleleQuery"
              type="text"
              class="table-search"
              :placeholder="t('profileDrawer.searchPlaceholder')"
            />
            <div class="profile-filter-pills" role="tablist">
              <button
                type="button"
                class="profile-filter-pill"
                :class="{ active: statusFilter === 'all' }"
                @click="statusFilter = 'all'"
              >
                {{ t("profileDrawer.filterAll", { count: profileSummary.total }) }}
              </button>
              <button
                type="button"
                class="profile-filter-pill"
                :class="{ active: statusFilter === 'called' }"
                @click="statusFilter = 'called'"
              >
                {{ t("profileDrawer.filterCalled", { count: profileSummary.called }) }}
              </button>
              <button
                type="button"
                class="profile-filter-pill"
                :class="{ active: statusFilter === 'missing' }"
                @click="statusFilter = 'missing'"
              >
                {{ t("profileDrawer.filterMissing", { count: profileSummary.missing }) }}
              </button>
            </div>
          </div>

          <!-- Allele List -->
          <div v-if="filteredEntries.length === 0" class="profile-empty">
            {{ t("profileDrawer.noMatchingLoci") }}
          </div>
          <div v-else class="profile-allele-table-wrap">
            <table class="profile-allele-table">
              <thead>
                <tr>
                  <th class="col-idx">#</th>
                  <th>{{ t("profileDrawer.colLocus") }}</th>
                  <th class="col-allele">{{ t("profileDrawer.colAllele") }}</th>
                </tr>
              </thead>
              <tbody>
                <tr
                  v-for="entry in visibleEntries"
                  :key="entry.index"
                  :class="{ 'is-missing': entry.missing }"
                >
                  <td class="col-idx">{{ entry.index }}</td>
                  <td class="col-locus" :title="entry.locus">{{ entry.locus }}</td>
                  <td class="col-allele">
                    <span class="allele-pill" :class="{ missing: entry.missing }">
                      {{ entry.allele }}
                    </span>
                  </td>
                </tr>
              </tbody>
            </table>
            <div v-if="remainingCount > 0" class="profile-load-more">
              <span class="profile-load-meta">
                {{
                  t("profileDrawer.showingCount", {
                    shown: visibleEntries.length,
                    total: filteredEntries.length,
                  })
                }}
              </span>
              <div class="profile-load-btns">
                <button type="button" class="studio-field-chip" @click="showMore">
                  {{ t("profileDrawer.showMore", { count: Math.min(120, remainingCount) }) }}
                </button>
                <button type="button" class="studio-field-chip" @click="showAll">
                  {{ t("profileDrawer.showAll", { total: filteredEntries.length }) }}
                </button>
              </div>
            </div>
          </div>
        </section>
      </div>
    </aside>
  </div>
</template>

<style></style>
