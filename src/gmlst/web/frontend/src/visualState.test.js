import test from "node:test";
import assert from "node:assert/strict";

import {
  createJobState,
  startJob,
  finishJob,
  failJob,
  dismissJobError,
  isAbortError,
  extractTimelineSteps,
  nextTimelineValue,
  resolveNodeHighlight,
  shouldRefreshLayoutInspection,
  createGestureState,
  beginPanGesture,
  beginPinchGesture,
  endGesture,
} from "./visualState.js";

test("async job state machine guards stale responses and clears errors cleanly", () => {
  const s0 = createJobState();
  assert.equal(s0.status, "idle");

  const s1 = startJob(s0);
  assert.equal(s1.status, "loading");
  assert.equal(s1.requestId, 1);

  const s2 = startJob(s1);
  assert.equal(s2.requestId, 2);

  // Stale response from request 1 must not overwrite request 2
  const afterStale = finishJob(s2, 1);
  assert.equal(afterStale.status, "loading");

  const failed = failJob(s2, 2, "bad TSV");
  assert.equal(failed.status, "error");
  assert.equal(failed.error, "bad TSV");

  const dismissed = dismissJobError(failed);
  assert.equal(dismissed.status, "idle");
  assert.equal(dismissed.error, "");
});

test("isAbortError detects standard AbortError", () => {
  const err = new Error("aborted");
  err.name = "AbortError";
  assert.equal(isAbortError(err), true);
  assert.equal(isAbortError(new Error("boom")), false);
});

test("extractTimelineSteps and nextTimelineValue step over sorted distinct years", () => {
  const nodes = [
    { meta: { year: "2024" } },
    { meta: { year: "2020" } },
    { meta: { year: "2022" } },
    { meta: { year: "2020" } },
    { meta: { year: "" } },
  ];
  const steps = extractTimelineSteps(nodes, "year");
  assert.deepEqual(steps, [2020, 2022, 2024]);

  assert.deepEqual(nextTimelineValue(steps, 0), { value: 2020, done: false });
  assert.deepEqual(nextTimelineValue(steps, 2020), { value: 2022, done: false });
  assert.deepEqual(nextTimelineValue(steps, 2022), { value: 2024, done: true });
  // Restarting from the end begins again at the first distinct year
  assert.deepEqual(nextTimelineValue(steps, 2024), { value: 2020, done: false });
});

test("resolveNodeHighlight dims non-matching nodes for legend selection and timeline", () => {
  const matched = resolveNodeHighlight({
    hasTextSearch: false,
    labelMatches: true,
    legendSelectValue: "USA",
    legendValue: "USA",
    hiddenLegendValues: new Set(),
    colorBy: "country",
    timelineVisible: true,
  });
  assert.equal(matched.hasHighlight, true);
  assert.equal(matched.searchMatch, true);
  assert.equal(matched.searchDimmed, false);

  const other = resolveNodeHighlight({
    hasTextSearch: false,
    labelMatches: true,
    legendSelectValue: "USA",
    legendValue: "UK",
    hiddenLegendValues: new Set(),
    colorBy: "country",
    timelineVisible: true,
  });
  assert.equal(other.searchMatch, false);
  assert.equal(other.searchDimmed, true);

  const timelineHidden = resolveNodeHighlight({
    hasTextSearch: false,
    labelMatches: true,
    legendSelectValue: "",
    legendValue: "USA",
    hiddenLegendValues: new Set(),
    colorBy: "country",
    timelineVisible: false,
  });
  assert.equal(timelineHidden.searchDimmed, true);
});

test("shouldRefreshLayoutInspection preserves pinned node selection across redraws", () => {
  const nodeIds = new Set([1, 2]);
  assert.equal(shouldRefreshLayoutInspection(null, false, nodeIds), true);
  assert.equal(shouldRefreshLayoutInspection({ kind: "layout" }, false, nodeIds), true);
  assert.equal(
    shouldRefreshLayoutInspection({ kind: "node", nodeId: 1 }, false, nodeIds),
    false,
  );
  // If the pinned node was removed/filtered out, fall back to layout summary
  assert.equal(
    shouldRefreshLayoutInspection({ kind: "node", nodeId: 99 }, false, nodeIds),
    true,
  );
});

test("pointer gesture state transitions are mutually exclusive", () => {
  const idle = createGestureState();
  assert.equal(idle.kind, "idle");
  const pan = beginPanGesture({ x: 1, y: 2 });
  assert.equal(pan.kind, "pan");
  const pinch = beginPinchGesture({ dist: 42 });
  assert.equal(pinch.kind, "pinch");
  assert.equal(endGesture().kind, "idle");
});
