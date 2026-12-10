/**
 * Pure explicit state machine helpers for the VisualApp.
 *
 * Centralizes async job lifecycles, timeline stepping, highlight/dimming
 * precedence, pinned inspection preservation, and pointer gesture states
 * so impossible state combinations cannot occur and transitions are unit tested.
 */

/**
 * @returns {{ status: "idle" | "loading" | "ready" | "error", error: string, requestId: number }}
 */
export function createJobState() {
  return {
    status: "idle",
    error: "",
    requestId: 0,
  };
}

/**
 * Transition a job into the loading state with a monotonically increasing id.
 */
export function startJob(job) {
  return {
    status: "loading",
    error: "",
    requestId: (job?.requestId || 0) + 1,
  };
}

/**
 * Transition a job into the ready state if the response belongs to the latest request.
 */
export function finishJob(job, requestId) {
  if (!job || job.requestId !== requestId) {
    return job;
  }
  return {
    status: "ready",
    error: "",
    requestId: job.requestId,
  };
}

/**
 * Transition a job into the error state if the failure belongs to the latest request.
 */
export function failJob(job, requestId, message) {
  if (!job || job.requestId !== requestId) {
    return job;
  }
  return {
    status: "error",
    error: String(message || "Request failed"),
    requestId: job.requestId,
  };
}

/**
 * Clear an error banner without bumping requestId or clobbering loading state.
 */
export function dismissJobError(job) {
  if (!job || job.status !== "error") {
    return job;
  }
  return {
    status: "idle",
    error: "",
    requestId: job.requestId,
  };
}

/**
 * Detect AbortError from fetch/AbortController cancellation.
 */
export function isAbortError(error) {
  return Boolean(error && (error.name === "AbortError" || error.code === 20));
}

/**
 * Extract sorted distinct positive numeric steps (e.g. years) for timeline playback.
 *
 * @param {Array<object>} nodes
 * @param {string} field
 * @returns {number[]}
 */
export function extractTimelineSteps(nodes, field) {
  if (!field || !Array.isArray(nodes) || !nodes.length) {
    return [];
  }
  const unique = new Set();
  for (const node of nodes) {
    const raw = node?.meta?.[field];
    const parsed = parseInt(String(raw ?? ""), 10);
    if (Number.isFinite(parsed) && parsed > 0) {
      unique.add(parsed);
    }
  }
  return [...unique].sort((a, b) => a - b);
}

/**
 * Advance the timeline to the next distinct value, resuming from currentValue.
 *
 * @param {number[]} steps - sorted ascending distinct timeline values
 * @param {number} currentValue - 0 means "all" / before first step
 * @returns {{ value: number, done: boolean }}
 */
export function nextTimelineValue(steps, currentValue) {
  if (!Array.isArray(steps) || !steps.length) {
    return { value: 0, done: true };
  }
  const current = Number(currentValue) || 0;
  const maxStep = steps[steps.length - 1];
  if (current <= 0 || current >= maxStep) {
    return { value: steps[0], done: steps.length === 1 };
  }
  const next = steps.find((step) => step > current);
  if (next === undefined) {
    return { value: maxStep, done: true };
  }
  return { value: next, done: next >= maxStep };
}

/**
 * Resolve node search/legend/timeline highlight flags without shadowing.
 */
export function resolveNodeHighlight({
  hasTextSearch,
  labelMatches,
  legendSelectValue,
  legendValue,
  hiddenLegendValues,
  colorBy,
  timelineVisible,
}) {
  const hasLegendSelect = Boolean(legendSelectValue);
  const legendMatches = hasLegendSelect ? legendValue === legendSelectValue : true;
  const textMatches = hasTextSearch ? Boolean(labelMatches) : true;
  const hasHighlight = hasTextSearch || hasLegendSelect;
  const searchMatch = hasHighlight ? textMatches && legendMatches : true;
  const searchDimmed = (hasHighlight ? !searchMatch : false) || !timelineVisible;
  const legendDimmed = Boolean(
    colorBy && hiddenLegendValues && hiddenLegendValues.size > 0 && hiddenLegendValues.has(legendValue),
  );
  return {
    hasHighlight,
    searchMatch,
    searchDimmed,
    legendDimmed,
  };
}

/**
 * Decide whether a graph redraw may replace inspectedItem with the layout summary.
 * Pinned node selections survive redraws as long as the node still exists.
 */
export function shouldRefreshLayoutInspection(inspectedItem, tooltipVisible, graphNodeIds) {
  if (tooltipVisible) {
    return false;
  }
  if (!inspectedItem || inspectedItem.kind === "layout") {
    return true;
  }
  if (inspectedItem.kind === "node") {
    if (!graphNodeIds || typeof graphNodeIds.has !== "function") {
      return false;
    }
    return !graphNodeIds.has(inspectedItem.nodeId);
  }
  return false;
}

/**
 * Discriminated pointer gesture state machine (`idle | pan | pinch`).
 */
export function createGestureState() {
  return { kind: "idle" };
}

export function beginPanGesture(start) {
  return { kind: "pan", start };
}

export function beginPinchGesture(start) {
  return { kind: "pinch", start };
}

export function endGesture() {
  return { kind: "idle" };
}
