/**
 * Pure MST API client functions for the VisualApp.
 *
 * Each function performs a single HTTP POST to the Flask backend and returns
 * the parsed JSON response. Error handling (status check + message extraction)
 * is included. Vue reactive-state writes remain in App.vue's wrapper methods.
 */

/**
 * @param {string} endpoint
 * @param {object} payload
 * @returns {Promise<object>} parsed JSON response
 * @throws {Error} on network failure or non-2xx status
 */
async function postJson(endpoint, payload, signal) {
  const init = {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload),
  };
  if (signal) {
    init.signal = signal;
  }
  const response = await fetch(endpoint, init);
  if (!response.ok) {
    let message = `request failed (status ${response.status})`;
    try {
      const data = await response.json();
      if (data.error) message = data.error;
    } catch {
      // Non-JSON body (e.g. 413 HTML page) — keep the status-based message
    }
    throw new Error(message);
  }
  const data = await response.json();
  return data;
}

/**
 * Parse an optional non-negative integer cluster threshold.
 * Rejects empty/blank strings, null, undefined, booleans, and non-finite or
 * negative values so cleared inputs omit `cluster_threshold` and fall back to
 * the backend default instead of coercing to 0.
 *
 * @param {unknown} value
 * @returns {number | null}
 */
export function parseClusterThreshold(value) {
  if (value === undefined || value === null || typeof value === "boolean") {
    return null;
  }
  if (typeof value === "string" && value.trim() === "") {
    return null;
  }
  if (typeof value === "object") {
    return null;
  }
  const parsed = Number(value);
  if (!Number.isFinite(parsed) || parsed < 0) {
    return null;
  }
  return Math.floor(parsed);
}

/**
 * Build a minimum spanning tree from profile TSV.
 * @param {object} params
 * @returns {Promise<object>}
 */
export async function fetchMst({
  tsv,
  metadataTsv,
  includeMissing,
  aggregateProfiles,
  method,
  clusterThreshold,
  signal,
}) {
  const payload = {
    tsv,
    metadata_tsv: metadataTsv,
    include_missing: includeMissing,
    aggregate_profiles: aggregateProfiles,
  };
  if (method) {
    payload.method = method;
  }
  const parsedThreshold = parseClusterThreshold(clusterThreshold);
  if (parsedThreshold !== null) {
    payload.cluster_threshold = parsedThreshold;
  }
  return postJson("/api/mst", payload, signal);
}

/**
 * Build a pairwise distance matrix from profile TSV.
 * @param {object} params
 * @returns {Promise<object>}
 */
export async function fetchDistanceMatrix({
  tsv,
  metadataTsv,
  includeMissing,
  aggregateProfiles,
  clusterThreshold,
  signal,
}) {
  const payload = {
    tsv,
    metadata_tsv: metadataTsv,
    include_missing: includeMissing,
    aggregate_profiles: aggregateProfiles,
  };
  const parsedThreshold = parseClusterThreshold(clusterThreshold);
  if (parsedThreshold !== null) {
    payload.cluster_threshold = parsedThreshold;
  }
  return postJson("/api/distance-matrix", payload, signal);
}

/**
 * Build an allele heatmap from profile TSV.
 * @param {object} params
 * @returns {Promise<object>}
 */
export async function fetchAlleleHeatmap({ tsv, metadataTsv, aggregateProfiles, signal }) {
  return postJson("/api/allele-heatmap", {
    tsv,
    metadata_tsv: metadataTsv,
    aggregate_profiles: aggregateProfiles,
  }, signal);
}

/**
 * Compare two profile TSV results.
 * @param {object} params
 * @returns {Promise<object>}
 */
export async function fetchCompareResults({ leftTsv, rightTsv, metadataTsv, signal }) {
  return postJson("/api/compare-results", {
    left_tsv: leftTsv,
    right_tsv: rightTsv,
    metadata_tsv: metadataTsv,
  }, signal);
}

/**
 * Compare loci between two samples.
 * @param {object} params
 * @returns {Promise<object>}
 */
export async function fetchCompareLoci({ tsv, metadataTsv, includeMissing, leftLabel, rightLabel, signal }) {
  return postJson("/api/locus-diff", {
    tsv,
    metadata_tsv: metadataTsv,
    include_missing: includeMissing,
    left_label: leftLabel,
    right_label: rightLabel,
  }, signal);
}

/**
 * List locally cached schemes available for allele sequence lookups.
 * @param {object} [params]
 * @returns {Promise<object>}
 */
export async function fetchAvailableSchemes({ signal } = {}) {
  const init = { method: "GET" };
  if (signal) init.signal = signal;
  const response = await fetch("/api/schemes", init);
  if (!response.ok) {
    throw new Error(`request failed (status ${response.status})`);
  }
  return response.json();
}

/**
 * Fetch detailed pairwise allele and nucleotide sequence differences.
 * @param {object} params
 * @returns {Promise<object>}
 */
export async function fetchPairDetail({
  tsv,
  metadataTsv,
  includeMissing,
  aggregateProfiles,
  leftLabel,
  rightLabel,
  scheme,
  alleleFasta,
  focusLocus,
  signal,
}) {
  const payload = {
    tsv,
    metadata_tsv: metadataTsv || "",
    include_missing: Boolean(includeMissing),
    aggregate_profiles: aggregateProfiles !== false,
    left_label: leftLabel,
    right_label: rightLabel,
  };
  if (scheme) payload.scheme = scheme;
  if (alleleFasta) payload.allele_fasta = alleleFasta;
  if (focusLocus) payload.focus_locus = focusLocus;
  return postJson("/api/pair-detail", payload, signal);
}
