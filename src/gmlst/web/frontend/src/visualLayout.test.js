import test from "node:test";
import assert from "node:assert/strict";

import {
  edgeKey,
  highlightedPathEdges,
  highlightedPathNodes,
  colorValueForNode,
  edgeLength,
  getDescendants,
  parseMaxWeight,
  aggregateGraph,
  resolveCollapsedNodeSet,
  filteredEdges,
  grapetreeGap,
  nodeRadius,
  nodeShapePath,
  legendItemStyle,
  nodeCategoryCounts,
  effectiveBranchWeight,
  computeNodeLabelPlacement,
  selectVisibleLabels,
  computeGrapeTreePositions,
  countProperEdgeCrossings,
  colorMapFor,
  COLOR_SCHEMES,
  PALETTE,
  greedyRadialLayout,
  correctBranchLengths,
  buildNewick,
} from "./visualLayout.js";

test("edgeKey builds an undirected key regardless of argument order", () => {
  assert.equal(edgeKey(1, 2), "1:2");
  assert.equal(edgeKey(2, 1), "1:2");
  assert.equal(edgeKey(10, 5), "5:10");
});

test("highlightedPathEdges collects edge keys along the parent chain", () => {
  const parentMap = new Map([
    [3, 2],
    [2, 1],
    [1, -1],
  ]);
  const keys = highlightedPathEdges(3, parentMap, edgeKey);
  assert.deepEqual(keys, new Set(["2:3", "1:2"]));
  assert.equal(highlightedPathEdges(1, parentMap, edgeKey).size, 0);
});

test("highlightedPathNodes collects node ids along the parent chain", () => {
  const parentMap = new Map([
    [3, 2],
    [2, 1],
    [1, -1],
  ]);
  assert.deepEqual(highlightedPathNodes(3, parentMap), new Set([3, 2, 1]));
  assert.deepEqual(highlightedPathNodes(1, parentMap), new Set([1]));
});

test("colorValueForNode reads cluster_id or metadata fields", () => {
  const node = { cluster_id: 5, meta: { Country: "CN" } };
  assert.equal(colorValueForNode(node, "Country"), "CN");
  assert.equal(colorValueForNode(node, "cluster_id"), "5");
  assert.equal(colorValueForNode(node, ""), "");
  assert.equal(colorValueForNode({ meta: {} }, "Country"), "");
});

test("edgeLength scales weights according to the chosen mode", () => {
  assert.equal(edgeLength(2, "linear", 50), 100);
  assert.equal(edgeLength(0, "linear", 50), 50);
  assert.ok(Math.abs(edgeLength(2, "log", 50) - 50 * Math.log2(3)) < 1e-9);
  assert.ok(Math.abs(edgeLength(4, "sqrt", 50) - 50 * Math.sqrt(4)) < 1e-9);
  assert.equal(edgeLength("3", "linear", 50), 150);
});

test("getDescendants returns all ids under a node", () => {
  const parentMap = new Map([
    [1, 0],
    [2, 1],
    [3, 1],
    [0, -1],
  ]);
  assert.deepEqual(getDescendants(0, parentMap), [1, 2, 3]);
  assert.deepEqual(getDescendants(1, parentMap), [2, 3]);
  assert.deepEqual(getDescendants(3, parentMap), []);
});

test("parseMaxWeight parses non-negative integers from raw input", () => {
  assert.equal(parseMaxWeight("10"), 10);
  assert.equal(parseMaxWeight("  4  "), 4);
  assert.equal(parseMaxWeight(3.7), 3);
  assert.equal(parseMaxWeight(""), null);
  assert.equal(parseMaxWeight("abc"), null);
  assert.equal(parseMaxWeight("-5"), null);
  assert.equal(parseMaxWeight(null), null);
});

test("aggregateGraph groups identical profiles and keeps the lightest edge", () => {
  const nodes = [
    { id: 1, label: "A", profile_key: "p1", meta: {} },
    { id: 2, label: "B", profile_key: "p1", meta: {} },
    { id: 3, label: "C", profile_key: "p2", meta: {} },
  ];
  const edges = [
    { source: 1, target: 3, weight: 5 },
    { source: 2, target: 3, weight: 2 },
  ];
  const aggregated = aggregateGraph(nodes, edges);
  assert.equal(aggregated.nodes.length, 2);
  assert.equal(aggregated.nodes[0].member_count, 2);
  assert.equal(aggregated.nodes[0].label, "A (+1)");
  assert.equal(aggregated.edges.length, 1);
  assert.equal(aggregated.edges[0].weight, 2);
});

test("aggregateGraph ignores self-loops after aggregation", () => {
  const nodes = [
    { id: 1, label: "A", profile_key: "p1", meta: {} },
    { id: 2, label: "B", profile_key: "p1", meta: {} },
  ];
  const edges = [{ source: 1, target: 2, weight: 1 }];
  const aggregated = aggregateGraph(nodes, edges);
  assert.equal(aggregated.nodes.length, 1);
  assert.equal(aggregated.edges.length, 0);
});

test("resolveCollapsedNodeSet returns manual collapses when threshold is off", () => {
  const nodes = [{ id: 1 }, { id: 2 }];
  const edges = [{ source: 1, target: 2, weight: 1 }];
  const parentMap = new Map([[2, 1], [1, -1]]);
  const collapsed = { 2: true };
  const set = resolveCollapsedNodeSet(nodes, edges, parentMap, collapsed, 0, edgeKey);
  assert.deepEqual(set, new Set(["2"]));
});

test("resolveCollapsedNodeSet adds parents whose edge weight exceeds threshold", () => {
  const nodes = [{ id: 1 }, { id: 2 }];
  const edges = [{ source: 1, target: 2, weight: 5 }];
  const parentMap = new Map([[2, 1], [1, -1]]);
  const set = resolveCollapsedNodeSet(nodes, edges, parentMap, {}, 3, edgeKey);
  assert.deepEqual(set, new Set(["1"]));
});

test("resolveCollapsedNodeSet does not auto-collapse when threshold is zero", () => {
  const nodes = [{ id: 1 }, { id: 2 }];
  const edges = [{ source: 1, target: 2, weight: 5 }];
  const parentMap = new Map([[2, 1], [1, -1]]);
  const set = resolveCollapsedNodeSet(nodes, edges, parentMap, {}, 0, edgeKey);
  assert.deepEqual(set, new Set([]));
});

test("filteredEdges passes edges through or filters by max weight", () => {
  const edges = [
    { source: 1, target: 2, weight: 1 },
    { source: 2, target: 3, weight: 3 },
    { source: 3, target: 4, weight: 5 },
  ];
  assert.equal(filteredEdges(edges, null).length, 3);
  assert.equal(filteredEdges(edges, 2).length, 1);
  assert.deepEqual(filteredEdges(edges, 2), [edges[0]]);
  assert.equal(filteredEdges(edges, 0).length, 0);
});

test("nodeRadius respects the scale flag and clamps large counts", () => {
  assert.equal(nodeRadius({ member_count: 1 }, false), 8);
  assert.equal(nodeRadius({ member_count: 2 }, false), 11);
  assert.equal(nodeRadius({ member_count: 1 }, true), 7 + Math.sqrt(1) * 4.5);
  assert.equal(nodeRadius({ member_count: 100 }, true), 26);
});

test("legendItemStyle dims hidden legend values with theme-safe CSS tokens", () => {
  const item = { value: "X", color: "#ff0000" };
  assert.deepEqual(legendItemStyle(item, { X: true }), {
    background: "var(--surface-2)",
    borderColor: "var(--border)",
    color: "var(--text-3)",
    cursor: "pointer",
  });
  assert.deepEqual(legendItemStyle(item, {}), {
    background: "color-mix(in srgb, #ff0000 15%, var(--surface))",
    borderColor: "color-mix(in srgb, #ff0000 50%, var(--border-strong))",
    color: "var(--text-1)",
    cursor: "pointer",
  });
});

test("nodeCategoryCounts and colorMapFor extract atomic categories from meta_breakdown", () => {
  const nodes = [
    {
      id: 0,
      member_count: 10,
      meta: { Region: "East | North | South" },
      meta_breakdown: { Region: { East: 5, North: 3, South: 2 } },
    },
    {
      id: 1,
      member_count: 2,
      meta: { Region: "West | East" },
      meta_breakdown: { Region: { West: 1, East: 1 } },
    },
  ];
  assert.deepEqual(nodeCategoryCounts(nodes[0], "Region"), [
    ["East", 5],
    ["North", 3],
    ["South", 2],
  ]);
  const map = colorMapFor(nodes, "Region", "default");
  assert.deepEqual([...map.keys()], ["East", "North", "South", "West"]);
  assert.equal(map.has("East | North | South"), false);
  assert.equal(map.has("West | East"), false);
});

test("aggregateGraph sums member_count and merges meta_breakdown for pie nodes", () => {
  const nodes = [
    { id: 1, label: "S1", profile_key: "p1", member_count: 2, members: ["S1a", "S1b"], meta: { Region: "East" }, meta_breakdown: { Region: { East: 2 } } },
    { id: 2, label: "S2", profile_key: "p1", member_count: 1, members: ["S2"], meta: { Region: "West" }, meta_breakdown: { Region: { West: 1 } } },
  ];
  const agg = aggregateGraph(nodes, []);
  assert.equal(agg.nodes.length, 1);
  assert.equal(agg.nodes[0].member_count, 3);
  assert.equal(agg.nodes[0].label, "S1 (+2)");
  assert.deepEqual(agg.nodes[0].meta_breakdown.Region, { East: 2, West: 1 });
  assert.equal(agg.nodes[0].meta.Region, "East | West");
});

test("effectiveBranchWeight compresses only weights exceeding threshold in shorten mode", () => {
  assert.equal(effectiveBranchWeight(50, "normal", 10), 50);
  assert.equal(effectiveBranchWeight(8, "shorten", 10), 8);
  const compressed = effectiveBranchWeight(50, "shorten", 10);
  assert.ok(compressed > 10 && compressed < 25, `unexpected compressed weight ${compressed}`);
  assert.ok(effectiveBranchWeight(100, "shorten", 10) > compressed);
});

test("computeNodeLabelPlacement projects leaves outward and offsets internal tree nodes", () => {
  const leftLeaf = computeNodeLabelPlacement({ x: 100, y: 200, radius: 10 }, "grapetree", [200, 200], false);
  assert.equal(leftLeaf.textAnchor, "end");
  assert.ok(leftLeaf.dx < 0);

  const rightLeaf = computeNodeLabelPlacement({ x: 300, y: 200, radius: 10 }, "grapetree", [200, 200], false);
  assert.equal(rightLeaf.textAnchor, "start");
  assert.ok(rightLeaf.dx > 0);

  const internalTree = computeNodeLabelPlacement({ x: 100, y: 100, radius: 12 }, "tree", [0, 100], true);
  assert.equal(internalTree.textAnchor, "end");
  assert.ok(internalTree.dy < 0);
});

test("selectVisibleLabels hides lower-priority overlapping labels and reveals on zoom-in", () => {
  const items = [
    { id: "hub", x: 100, y: 100, width: 60, height: 16, textAnchor: "start", priority: 5000, alwaysShow: true },
    { id: "leaf", x: 110, y: 102, width: 60, height: 15, textAnchor: "start", priority: 1, alwaysShow: false },
  ];
  const circles = [
    { id: "hub", x: 80, y: 100, radius: 12 },
    { id: "leaf", x: 96, y: 102, radius: 8 },
  ];
  const zoomedOut = selectVisibleLabels(items, circles, 0.5, "auto");
  assert.equal(zoomedOut.has("hub"), true);
  assert.equal(zoomedOut.has("leaf"), false);

  const forcedAll = selectVisibleLabels(items, circles, 0.5, "all");
  assert.equal(forcedAll.has("leaf"), true);

  const hiddenAll = selectVisibleLabels(items, circles, 1.0, "off");
  assert.equal(hiddenAll.size, 0);
});

test("computeGrapeTreePositions guarantees zero edge crossings on skewed 250-node multi-clade trees and forests", () => {
  // Deterministic PRNG so the test is 100% reproducible.
  let seed = 42;
  const rand = () => {
    seed = (seed * 1664525 + 1013904223) >>> 0;
    return seed / 0x100000000;
  };

  // Build a skewed 250-node tree: clade 1 holds >65% of nodes (testing reflex
  // root-sector convexity clamping), mixed with 0-weight bursts and 500-allele outliers.
  const n = 250;
  const children = new Map(Array.from({ length: n }, (_, i) => [i, []]));
  const linkWeightByChild = new Map();
  const nodeRadiusById = new Map();
  const edges = [];

  for (let i = 0; i < n; i += 1) {
    nodeRadiusById.set(i, i === 0 ? 18 : i % 17 === 0 ? 13 : 8);
  }
  const attach = (p, c, w) => {
    children.get(p).push(c);
    linkWeightByChild.set(c, w);
    edges.push({ source: p, target: c, weight: w });
  };

  // Dominant clade 1 (nodes 1..170) off root 0
  attach(0, 1, 25);
  for (let i = 2; i <= 170; i += 1) {
    const parent = i < 20 ? 1 : 1 + Math.floor(rand() * (i - 1));
    const weight = i % 9 === 0 ? 0 : i % 15 === 0 ? 180 : 1 + Math.floor(rand() * 8);
    attach(parent, i, weight);
  }
  // Clade 2 (nodes 171..210)
  attach(0, 171, 60);
  for (let i = 172; i <= 210; i += 1) {
    const parent = 171 + Math.floor(rand() * (i - 171));
    attach(parent, i, 1 + Math.floor(rand() * 5));
  }
  // Local 1-allele star burst around root 0 (nodes 211..248) + distant outlier 249
  for (let i = 211; i <= 248; i += 1) {
    const parent = i % 3 === 0 ? 0 : 211 + Math.floor((i - 211) / 3) * 3;
    attach(parent < i ? parent : 0, i, i % 5 === 0 ? 0 : 1);
  }
  attach(0, 249, 450);

  const gapOf = (w) => grapetreeGap(w, 450, "log", 1);
  const positions = computeGrapeTreePositions({
    componentRoots: [0],
    children,
    linkWeightByChild,
    gapOf,
    nodeRadiusById,
  });

  assert.equal(positions.size, n);
  assert.equal(countProperEdgeCrossings(positions, edges), 0);

  // Also test a 3-component forest to confirm dynamic component packing never crosses.
  const fChildren = new Map(Array.from({ length: 45 }, (_, i) => [i, []]));
  const fWeights = new Map();
  const fRadii = new Map(Array.from({ length: 45 }, (_, i) => [i, 9]));
  const fEdges = [];
  for (const root of [0, 15, 30]) {
    for (let k = 1; k < 15; k += 1) {
      const p = root + Math.floor((k - 1) / 3);
      const c = root + k;
      fChildren.get(p).push(c);
      fWeights.set(c, k * 4);
      fEdges.push({ source: p, target: c, weight: k * 4 });
    }
  }
  const fPositions = computeGrapeTreePositions({
    componentRoots: [0, 15, 30],
    children: fChildren,
    linkWeightByChild: fWeights,
    gapOf: (w) => grapetreeGap(w, 60, "linear", 1),
    nodeRadiusById: fRadii,
  });
  assert.equal(fPositions.size, 45);
  assert.equal(countProperEdgeCrossings(fPositions, fEdges), 0);
});

test("selectVisibleLabels spatial hash handles 2000 labels rapidly", () => {
  const items = Array.from({ length: 2000 }, (_, i) => ({
    id: String(i),
    x: (i % 50) * 90,
    y: Math.floor(i / 50) * 32,
    width: 48,
    height: 14,
    textAnchor: "start",
    priority: 2000 - i,
    alwaysShow: i === 0,
  }));
  const circles = items.map((it) => ({ id: it.id, x: it.x - 14, y: it.y, radius: 6 }));
  const t0 = performance.now();
  const visible = selectVisibleLabels(items, circles, 0.8, "auto");
  const elapsedMs = performance.now() - t0;
  assert.ok(visible.has("0"));
  assert.ok(visible.size > 500, `expected >500 visible labels, got ${visible.size}`);
  assert.ok(elapsedMs < 50, `spatial hash LOD took ${elapsedMs.toFixed(1)}ms`);
});

test("colorMapFor assigns colors by frequency and supports schemes", () => {
  const nodes = [
    { meta: { Country: "CN" } },
    { meta: { Country: "CN" } },
    { meta: { Country: "JP" } },
  ];
  const map = colorMapFor(nodes, "Country", "default");
  assert.equal(map.get("CN"), PALETTE[0]);
  assert.equal(map.get("JP"), PALETTE[1]);
});

test("colorMapFor falls back to generated colors for many values", () => {
  const count = PALETTE.length + 1;
  const nodes = Array.from({ length: count }, (_, index) => ({
    meta: { Group: `G${String(index).padStart(2, "0")}` },
  }));
  const map = colorMapFor(nodes, "Group", "default");
  const lastValue = `G${String(PALETTE.length).padStart(2, "0")}`;
  const lastColor = map.get(lastValue);
  assert.ok(lastColor.startsWith("hcl("));
});

test("colorMapFor selects the requested color scheme", () => {
  const nodes = [{ meta: { Country: "CN" } }];
  const map = colorMapFor(nodes, "Country", "pastel");
  assert.equal(map.get("CN"), COLOR_SCHEMES.pastel[0]);
});

test("greedyRadialLayout assigns a position to every node", () => {
  const nodes = [
    { id: 0, member_count: 1 },
    { id: 1, member_count: 1 },
    { id: 2, member_count: 1 },
  ];
  const edges = [
    { source: 0, target: 1, weight: 1 },
    { source: 0, target: 2, weight: 1 },
  ];
  const depthMap = new Map([[0, 0], [1, 1], [2, 1]]);
  const positions = greedyRadialLayout(nodes, edges, 0, depthMap);
  assert.equal(positions.size, 3);
  for (const position of positions.values()) {
    assert.equal(position.length, 2);
  }
  const [rootX, rootY] = positions.get(0);
  assert.equal(rootX, 700);
  assert.equal(rootY, 450);
});

test("correctBranchLengths snaps children to target depth rings", () => {
  const nodes = [
    { id: 0, member_count: 1 },
    { id: 1, member_count: 1 },
  ];
  const edges = [{ source: 0, target: 1, weight: 1 }];
  const depthMap = new Map([[0, 0], [1, 1]]);
  const positions = new Map([
    [0, [700, 450]],
    [1, [700, 500]],
  ]);
  const corrected = correctBranchLengths(nodes, edges, positions, depthMap);
  const [x, y] = corrected.get(1);
  const distance = Math.hypot(x - 700, y - 450);
  assert.equal(distance, 380);
});

test("buildNewick builds a recursive Newick string", () => {
  const nodes = [
    { id: 0, label: "A" },
    { id: 1, label: "B" },
    { id: 2, label: "C" },
  ];
  const childrenMap = new Map([
    [0, [1, 2]],
    [1, []],
    [2, []],
  ]);
  const weightMap = new Map([
    ["1", 2.5],
    ["2", 3.5],
  ]);
  const newick = buildNewick(0, null, weightMap, childrenMap, new Set(), nodes);
  assert.equal(newick, "(B:2.50,C:3.50)A");
});

test("buildNewick sanitizes labels and handles leaf nodes", () => {
  const nodes = [{ id: 0, label: "sample 1" }];
  const childrenMap = new Map([[0, []]]);
  const weightMap = new Map();
  const leaf = buildNewick(0, 1, weightMap, childrenMap, new Set(), nodes);
  assert.equal(leaf, "sample_1");
});

test("greedyRadialLayout keeps zero-weight subtrees in the tree (no crossings)", () => {
  // 0-1 and 1-2 are identical profiles (weight 0), so equal accumulated
  // depths. A depth-comparison hierarchy dropped them and produced
  // crossing chords; BFS parentage must keep every node attached.
  const nodes = [0, 1, 2, 3, 4, 5].map((id) => ({ id, member_count: 1 }));
  const edges = [
    { source: 0, target: 1, weight: 0 },
    { source: 1, target: 2, weight: 1 },
    { source: 0, target: 3, weight: 2 },
    { source: 3, target: 4, weight: 0 },
    { source: 3, target: 5, weight: 3 },
  ];
  const depthMap = new Map([[0, 0], [1, 0], [2, 1], [3, 2], [4, 2], [5, 5]]);
  const positions = greedyRadialLayout(nodes, edges, 0, depthMap);

  assert.equal(positions.size, 6);
  for (const position of positions.values()) {
    assert.ok(Number.isFinite(position[0]) && Number.isFinite(position[1]));
  }

  // No two rendered edges may properly cross.
  const segments = edges.map((edge) => {
    const a = positions.get(edge.source);
    const b = positions.get(edge.target);
    return [a, b];
  });
  const orient = (a, b, c) => (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
  const proper = (a, b, c, d) =>
    orient(a, b, c) * orient(a, b, d) < 0 && orient(c, d, a) * orient(c, d, b) < 0;
  for (let i = 0; i < segments.length; i += 1) {
    for (let j = i + 1; j < segments.length; j += 1) {
      const [a, b] = segments[i];
      const [c, d] = segments[j];
      const shares = [a, b].some((p) => [c, d].some((q) => p[0] === q[0] && p[1] === q[1]));
      if (shares) continue;
      assert.ok(!proper(a, b, c, d), `edges ${i} and ${j} cross`);
    }
  }
});

test("grapetreeGap is zero for identical profiles and scales with the slider", () => {
  assert.equal(grapetreeGap(0, 500, "linear"), 0);
  assert.equal(grapetreeGap(0, 500, "log"), 0);
  const base = grapetreeGap(50, 500, "log", 1);
  assert.ok(Math.abs(grapetreeGap(50, 500, "log", 2) - base * 2) < 1e-9);
  assert.ok(grapetreeGap(50, 500, "log", 0.5) < base);
});

test("grapetreeGap keeps the mode's proportionality and caps at max_link_scale", () => {
  // Linear: gap is proportional to the allele distance.
  assert.equal(grapetreeGap(5, 500, "linear"), 5);
  assert.equal(grapetreeGap(250, 500, "linear"), 250);
  assert.equal(grapetreeGap(500, 500, "linear"), 500);
  // The largest branch always maps onto GrapeTree's 500-unit link scale.
  assert.equal(grapetreeGap(9999, 500, "linear"), 500);
  assert.equal(grapetreeGap(9999, 500, "sqrt"), 500);
  assert.ok(Math.abs(grapetreeGap(9999, 500, "log") - 500) < 1e-9);
  // Log compresses the 1 vs 500 spread to a legible ratio.
  const ratio = grapetreeGap(500, 500, "log") / grapetreeGap(1, 500, "log");
  assert.ok(ratio > 5 && ratio < 12, `ratio was ${ratio}`);
});

test("buildNewick handles deep chains without overflowing the stack", () => {
  const depth = 20000;
  const nodes = Array.from({ length: depth }, (_, index) => ({
    id: index,
    label: `S${index}`,
  }));
  const children = new Map();
  const weights = new Map();
  for (let index = 1; index < depth; index += 1) {
    children.set(index - 1, [index]);
    weights.set(String(index), 1);
  }
  const newick = buildNewick(0, null, weights, children, new Set(), nodes);
  assert.ok(newick.startsWith("("));
  assert.ok(newick.includes("S19999:1.00"));
  assert.ok(newick.endsWith("S0"));
});

test("nodeShapePath draws every shape around the local origin", () => {
  for (let index = 0; index < 5; index += 1) {
    const path = nodeShapePath(index, 10);
    const numbers = (path.match(/-?\d+(\.\d+)?/g) || []).map(Number);
    assert.ok(numbers.length > 0);
    assert.ok(
      numbers.every((value) => Math.abs(value) <= 30),
      `shape ${index} is not centred on the node: ${path}`,
    );
  }
  assert.ok(nodeShapePath(1, 10).startsWith("M-9,-9"));
});
