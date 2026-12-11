import test from "node:test";
import assert from "node:assert/strict";

import {
  LOCALE_STORAGE_KEY,
  MESSAGES,
  SUPPORTED_LOCALES,
  detectInitialLocale,
  normalizeLocale,
  translate,
} from "./i18n.js";

function extractTokens(text) {
  return [...String(text).matchAll(/\{(\w+)\}/g)].map((m) => m[1]).sort();
}

test("i18n catalogs have complete zh/en key and placeholder parity with zero CJK in en", () => {
  assert.deepEqual(SUPPORTED_LOCALES, ["zh", "en"]);
  assert.equal(LOCALE_STORAGE_KEY, "gmlst-locale");

  const zhKeys = Object.keys(MESSAGES.zh).sort();
  const enKeys = Object.keys(MESSAGES.en).sort();
  assert.deepEqual(zhKeys, enKeys);

  for (const key of zhKeys) {
    const zhVal = MESSAGES.zh[key];
    const enVal = MESSAGES.en[key];
    assert.equal(typeof zhVal, "string", `zh.${key} must be string`);
    assert.equal(typeof enVal, "string", `en.${key} must be string`);
    assert.ok(zhVal.length > 0, `zh.${key} must be non-empty`);
    assert.ok(enVal.length > 0, `en.${key} must be non-empty`);
    assert.deepEqual(
      extractTokens(zhVal),
      extractTokens(enVal),
      `Placeholder tokens mismatch for key "${key}"`,
    );
    assert.equal(
      /[\u4e00-\u9fff]/.test(enVal),
      false,
      `en.${key} must not contain CJK characters: "${enVal}"`,
    );
  }
});

test("detectInitialLocale respects query > storage > navigator > fallback priority", () => {
  assert.equal(normalizeLocale("zh-CN"), "zh");
  assert.equal(normalizeLocale("en-US"), "en");
  assert.equal(normalizeLocale("fr-FR"), null);

  assert.equal(
    detectInitialLocale({ search: "?lang=zh", storageLocale: "en", navigatorLanguage: "en-US" }),
    "zh",
  );
  assert.equal(
    detectInitialLocale({ search: "?lang=en", storageLocale: "zh", navigatorLanguage: "zh-CN" }),
    "en",
  );
  assert.equal(
    detectInitialLocale({ search: "?lang=invalid", storageLocale: "zh", navigatorLanguage: "en-US" }),
    "zh",
  );
  assert.equal(
    detectInitialLocale({ search: "", storageLocale: "", navigatorLanguage: "zh-Hans-CN" }),
    "zh",
  );
  assert.equal(
    detectInitialLocale({ search: "", storageLocale: "", navigatorLanguage: "en-GB" }),
    "en",
  );
  assert.equal(detectInitialLocale({}), "en");
});

test("translate interpolates parameters and falls back safely", () => {
  assert.equal(
    translate("zh", "studio.profilePreview", { samples: 52, columns: 51 }),
    "已识别 52 个样本 · 51 列",
  );
  assert.equal(
    translate("en", "studio.profilePreview", { samples: 52, columns: 51 }),
    "Detected 52 samples · 51 columns",
  );
  assert.equal(translate("unknown", "views.graph"), "Graph");
  assert.equal(translate("zh", "missing.key.name"), "missing.key.name");
});
