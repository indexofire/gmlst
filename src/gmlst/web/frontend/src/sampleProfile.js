/**
 * Pure helpers for compact table rendering and interactive sample allele inspection.
 *
 * Keeps cgMLST / wgMLST profile keys (often 1,500–3,000+ pipe-separated alleles)
 * from stretching HTML tables while providing fast locus-level search, filtering,
 * and single-sample TSV export.
 */

const NON_LOCUS_HEADERS = new Set([
  "file",
  "sample",
  "sample_id",
  "isolate",
  "id",
  "name",
  "strain",
  "genome",
  "scheme",
  "st",
  "cc",
  "clonal_complex",
  "species",
  "organism",
  "cluster",
  "cluster_id",
  "members",
  "member_count",
  "profile",
  "profile_key",
]);

/**
 * Split a single header line by tab (preferred) or comma, trimming quotes/BOM.
 *
 * @param {string} line
 * @returns {string[]}
 */
function splitHeaderLine(line) {
  const cleaned = String(line || "").replace(/^\uFEFF/, "");
  const delimiter = cleaned.includes("\t") ? "\t" : ",";
  return cleaned.split(delimiter).map((cell) => {
    const trimmed = cell.trim();
    if (
      trimmed.length >= 2 &&
      ((trimmed.startsWith('"') && trimmed.endsWith('"')) ||
        (trimmed.startsWith("'") && trimmed.endsWith("'")))
    ) {
      return trimmed.slice(1, -1).trim();
    }
    return trimmed;
  });
}

/**
 * Extract ordered locus column names from the first header row of a profile TSV.
 *
 * @param {string} tsvText
 * @param {string[]} [metadataFields=[]]
 * @returns {string[]}
 */
export function extractLocusNamesFromTsv(tsvText, metadataFields = []) {
  const text = String(tsvText || "");
  if (!text.trim()) return [];
  const lines = text.split(/\r?\n/);
  const headerLine = lines.find((line) => line.trim().length > 0 && !line.trimStart().startsWith("#"));
  if (!headerLine) return [];

  const headers = splitHeaderLine(headerLine);
  if (headers.length <= 1) return [];

  const metaSet = new Set(
    (metadataFields || []).map((field) => String(field || "").trim().toLowerCase()),
  );

  // Skip index 0 (always the sample identifier column in gmlst profile tables)
  // plus known typing/metadata columns.
  const loci = [];
  for (let i = 1; i < headers.length; i += 1) {
    const col = headers[i];
    if (!col) continue;
    const lower = col.toLowerCase();
    if (NON_LOCUS_HEADERS.has(lower) || metaSet.has(lower)) {
      continue;
    }
    loci.push(col);
  }
  return loci;
}

const _DEFAULT_INLINE_MAX_LOCI = 8;
const _DEFAULT_INLINE_MAX_CHARS = 32;
const _SUMMARY_CACHE_MAX = 4096;
const _SUMMARY_CACHE = new Map();
const _EMPTY_SUMMARY = Object.freeze({
  total: 0,
  called: 0,
  missing: 0,
  completenessPct: 0,
  isCompact: true,
  previewText: "-",
  compactLabel: "-",
});

/**
 * Summarize a pipe-separated `profile_key` into compact table-friendly metrics.
 *
 * Uses an allocation-free scan for long cgMLST/wgMLST profile keys and a
 * bounded LRU Map cache so repeated table renders stay O(1).
 *
 * @param {string} profileKey
 * @param {object} [options]
 * @returns {{
 *   total: number,
 *   called: number,
 *   missing: number,
 *   completenessPct: number,
 *   isCompact: boolean,
 *   previewText: string,
 *   compactLabel: string,
 * }}
 */
export function summarizeProfileKey(
  profileKey,
  { inlineMaxLoci = _DEFAULT_INLINE_MAX_LOCI, inlineMaxChars = _DEFAULT_INLINE_MAX_CHARS } = {},
) {
  const raw = String(profileKey ?? "");
  if (!raw) {
    return _EMPTY_SUMMARY;
  }

  const useCache =
    inlineMaxLoci === _DEFAULT_INLINE_MAX_LOCI &&
    inlineMaxChars === _DEFAULT_INLINE_MAX_CHARS;
  if (useCache) {
    const cached = _SUMMARY_CACHE.get(raw);
    if (cached !== undefined) {
      _SUMMARY_CACHE.delete(raw);
      _SUMMARY_CACHE.set(raw, cached);
      return cached;
    }
  }

  let total = 0;
  let called = 0;
  let isCompact = false;
  let previewText = "";

  if (raw.length > inlineMaxChars) {
    // Allocation-free single scan for long cgMLST/wgMLST keys (guaranteed non-compact).
    total = 1;
    let hasNonWs = false;
    const len = raw.length;
    for (let i = 0; i < len; i += 1) {
      const code = raw.charCodeAt(i);
      if (code === 124) {
        if (hasNonWs) {
          called += 1;
          hasNonWs = false;
        }
        total += 1;
      } else if (!hasNonWs && code > 32 && code !== 160 && code !== 65279) {
        hasNonWs = true;
      }
    }
    if (hasNonWs) {
      called += 1;
    }
    isCompact = false;
    previewText = `${called}/${total}`;
  } else {
    const parts = raw.split("|");
    total = parts.length;
    for (let i = 0; i < total; i += 1) {
      if (parts[i].trim() !== "") {
        called += 1;
      }
    }
    isCompact = total <= inlineMaxLoci && raw.length <= inlineMaxChars;
    previewText = isCompact
      ? parts.map((v) => (v.trim() === "" ? "-" : v.trim())).join(" | ")
      : `${called}/${total}`;
  }

  const missing = total - called;
  const completenessPct = total > 0 ? Math.round((called / total) * 1000) / 10 : 0;
  const compactLabel = isCompact
    ? previewText
    : `${called}/${total} (${completenessPct.toFixed(completenessPct % 1 === 0 ? 0 : 1)}%)`;

  const result = Object.freeze({
    total,
    called,
    missing,
    completenessPct,
    isCompact,
    previewText,
    compactLabel,
  });

  if (useCache) {
    if (_SUMMARY_CACHE.size >= _SUMMARY_CACHE_MAX) {
      const oldestKey = _SUMMARY_CACHE.keys().next().value;
      _SUMMARY_CACHE.delete(oldestKey);
    }
    _SUMMARY_CACHE.set(raw, result);
  }
  return result;
}

/**
 * Expand a `profile_key` into locus-indexed allele entries for the drawer inspector.
 *
 * @param {string} profileKey
 * @param {string[]} [locusNames=[]]
 * @returns {Array<{ index: number, locus: string, allele: string, missing: boolean }>}
 */
export function buildSampleAlleleEntries(profileKey, locusNames = []) {
  const raw = String(profileKey ?? "");
  if (!raw) return [];
  const parts = raw.split("|");
  const useNames = Array.isArray(locusNames) && locusNames.length === parts.length;
  return parts.map((val, idx) => {
    const trimmed = val.trim();
    const missing = trimmed === "";
    return {
      index: idx + 1,
      locus: useNames ? locusNames[idx] : `Locus ${idx + 1}`,
      allele: missing ? "-" : trimmed,
      missing,
    };
  });
}

/**
 * Filter sample allele entries by call status (`all` | `called` | `missing`) and query.
 *
 * @param {Array<{ index: number, locus: string, allele: string, missing: boolean }>} entries
 * @param {object} [options]
 * @returns {Array<{ index: number, locus: string, allele: string, missing: boolean }>}
 */
export function filterSampleAlleleEntries(entries, { query = "", status = "all" } = {}) {
  const list = Array.isArray(entries) ? entries : [];
  const q = String(query || "").trim().toLowerCase();
  return list.filter((entry) => {
    if (status === "called" && entry.missing) return false;
    if (status === "missing" && !entry.missing) return false;
    if (!q) return true;
    return (
      entry.locus.toLowerCase().includes(q) ||
      entry.allele.toLowerCase().includes(q)
    );
  });
}

/**
 * Serialize a sample's locus-allele entries into a 2-column TSV string.
 *
 * @param {string} sampleId
 * @param {Array<{ locus: string, allele: string }>} entries
 * @returns {string}
 */
export function sampleProfileToTsv(sampleId, entries) {
  const header = `Locus\t${sampleId || "Allele"}`;
  const rows = (entries || []).map((entry) => `${entry.locus}\t${entry.allele}`);
  return [header, ...rows].join("\n") + "\n";
}

/**
 * Order table columns for comfortable scanning (putting `profile_key` after metadata
 * so compact typing & metadata fields are immediately visible) and filter hidden keys.
 *
 * Always keeps `sample_id` visible so rows remain identifiable.
 *
 * @param {Array<{ key: string, label: string }>} columns
 * @param {Record<string, boolean>} [hiddenKeys={}]
 * @returns {Array<{ key: string, label: string }>}
 */
export function orderDisplayTableColumns(columns, hiddenKeys = {}) {
  const list = Array.isArray(columns) ? columns : [];
  const profileCols = [];
  const otherCols = [];
  for (const col of list) {
    if (col.key === "profile_key") {
      profileCols.push(col);
    } else {
      otherCols.push(col);
    }
  }
  const ordered = [...otherCols, ...profileCols];
  const hidden = hiddenKeys || {};
  return ordered.filter((col) => col.key === "sample_id" || !hidden[col.key]);
}
