<script>
import { translate } from "../i18n.js";

export default {
  name: "BuildPrompt",
  props: {
    title: { type: String, required: true },
    description: { type: String, default: "" },
    actionLabel: { type: String, default: "" },
    hasInput: { type: Boolean, default: true },
    inputHint: { type: String, default: "" },
    locale: { type: String, default: "en" },
  },
  emits: ["action"],
  methods: {
    t(key, params) {
      return translate(this.locale, key, params);
    },
  },
};
</script>
<template>
  <div class="build-prompt">
    <span class="build-prompt-badge">{{ t("prompt.notBuiltBadge") }}</span>
    <h3>{{ title }}</h3>
    <p v-if="description" class="build-prompt-copy">{{ description }}</p>
    <p v-if="!hasInput" class="build-prompt-hint">{{ inputHint || t("prompt.defaultHint") }}</p>
    <button
      class="btn btn-primary build-prompt-action"
      type="button"
      :disabled="!hasInput"
      @click="$emit('action')"
    >
      {{ actionLabel || t("prompt.defaultAction") }}
    </button>
  </div>
</template>
