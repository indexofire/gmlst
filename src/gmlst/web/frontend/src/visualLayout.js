/**
 * Pure layout and graph utilities used by the VisualApp Vue component.
 *
 * These functions never reference `this` and operate only on their arguments,
 * making them safe to unit test and easy to move out of the App.vue monolith.
 */

/** Default categorical color palette (60 colors). */
export const PALETTE = [
  "#2563eb", "#dc2626", "#16a34a", "#d97706", "#7c3aed",
  "#0891b2", "#ea580c", "#0284c7", "#4f46e5", "#db2777",
  "#059669", "#ca8a04", "#6366f1", "#be123c", "#0d9488",
  "#c2410c", "#4338ca", "#9333ea", "#15803d", "#b91c1c",
  "#0369a1", "#a21caf", "#4f46e5", "#b45309", "#0f766e",
  "#9a3412", "#6d28d9", "#be185d", "#166534", "#991b1b",
  "#1e40af", "#7e22ce", "#92400e", "#065f46", "#9f1239",
  "#1d4ed8", "#a855f7", "#65a30d", "#e11d48", "#0e7490",
  "#d946ef", "#84cc16", "#f43f5e", "#14b8a6", "#f97316",
  "#8b5cf6", "#22c55e", "#ef4444", "#06b6d4", "#eab308",
  "#ec4899", "#10b981", "#f59e0b", "#3b82f6", "#e879f9",
  "#34d399", "#fb923c", "#818cf8", "#f472b6", "#a3e635",
];

/** Named color schemes for categorical node coloring. */
export const COLOR_SCHEMES = {
  default: PALETTE,
  pastel: [
    "#a1c9f4", "#ffb482", "#8de5a1", "#ff9f9b", "#d0bbff",
    "#debb9b", "#fab0e4", "#cfcfcf", "#ff3154", "#9bf4d4",
    "#67d5cd", "#f7c0bb", "#96ceb4", "#ffeaa7", "#dfe6e9",
    "#fd79a8", "#6c5ce7", "#00b894", "#fdcb6e", "#e17055",
  ],
  vivid: [
    "#e6194b", "#3cb44b", "#ffe119", "#4363d8", "#f58231",
    "#911eb4", "#42d4f4", "#f032e6", "#bfef45", "#fabed4",
    "#469990", "#dcbeff", "#9a6324", "#fffac8", "#800000",
    "#aaffc3", "#808000", "#ffd8b1", "#000075", "#a9a9a9",
  ],
  warm: [
    "#e74c3c", "#e67e22", "#f39c12", "#d35400", "#c0392b",
    "#ff6b6b", "#ffa07a", "#ff8c42", "#e84393", "#fd79a8",
    "#fab1a0", "#f8a5c2", "#f78fb3", "#e77f67", "#cf6a87",
    "#c44569", "#f19066", "#f5cd79", "#e15f41", "#b33939",
  ],
  cool: [
    "#2980b9", "#27ae60", "#1abc9c", "#16a085", "#2ecc71",
    "#3498db", "#0984e3", "#00b894", "#6c5ce7", "#a29bfe",
    "#74b9ff", "#55efc4", "#81ecec", "#00cec9", "#0984e3",
    "#6a89cc", "#82ccdd", "#78e08f", "#b8e994", "#38ada9",
  ],
};

/** Horizontal center for radial layouts. */
export const LAYOUT_CENTER_X = 700;
/** Vertical center for radial layouts. */
export const LAYOUT_CENTER_Y = 450;
/** Maximum radius for radial layouts. */
export const LAYOUT_MAX_RADIUS = 380;

/**
 * Build an undirected edge key from two node identifiers.
 *
 * @param {number|string} source
 * @param {number|string} target
 * @returns {string}
 */
export function edgeKey(source, target) {
  const left = Math.min(source, target);
  const right = Math.max(source, target);
  return `${left}:${right}`;
}

/**
 * Compute the set of edge keys along the parent path from `nodeId` to the root.
 *
 * @param {number|string} nodeId
 * @param {Map} parentMap
 * @param {function} edgeKeyFn
 * @returns {Set<string>}
 */
export function highlightedPathEdges(nodeId, parentMap, edgeKeyFn) {
  const edgeKeys = new Set();
  let current = nodeId;
  while (parentMap.has(current) && parentMap.get(current) !== -1) {
    const parent = parentMap.get(current);
    edgeKeys.add(edgeKeyFn(current, parent));
    current = parent;
  }
  return edgeKeys;
}

/**
 * Compute the set of node ids along the parent path from `nodeId` to the root.
 *
 * @param {number|string} nodeId
 * @param {Map} parentMap
 * @returns {Set<number|string>}
 */
export function highlightedPathNodes(nodeId, parentMap) {
  const nodeIds = new Set([nodeId]);
  let current = nodeId;
  while (parentMap.has(current) && parentMap.get(current) !== -1) {
    const parent = parentMap.get(current);
    nodeIds.add(parent);
    current = parent;
  }
  return nodeIds;
}

/**
 * Extract the categorical value used to color a node.
 *
 * @param {object} node
 * @param {string} field
 * @returns {string}
 */
export function colorValueForNode(node, field) {
  if (!field) return "";
  return String(field === "cluster_id" ? node.cluster_id ?? "" : node.meta?.[field] ?? "");
}

/**
 * Convert a graph edge weight into a rendered length.
 *
 * @param {number|string} weight
 * @param {string} mode - "linear", "log", or "sqrt"
 * @param {number} scale
 * @returns {number}
 */
export function edgeLength(weight, mode, scale) {
  const w = Math.max(1, Number(weight) || 1);
  const s = Number(scale) || 50;
  if (mode === "log") {
    return s * Math.log2(w + 1);
  }
  if (mode === "sqrt") {
    return s * Math.sqrt(w);
  }
  return s * w;
}

/**
 * Return every descendant node id under `nodeId` according to `parentMap`.
 *
 * @param {number|string} nodeId
 * @param {Map} parentMap
 * @returns {Array<number|string>}
 */
export function getDescendants(nodeId, parentMap) {
  const children = new Map();
  for (const [childId, parentId] of parentMap.entries()) {
    if (parentId !== -1 && parentId !== undefined) {
      if (!children.has(parentId)) {
        children.set(parentId, []);
      }
      children.get(parentId).push(childId);
    }
  }
  const result = [];
  const queue = children.get(nodeId) || [];
  while (queue.length) {
    const id = queue.shift();
    result.push(id);
    const kids = children.get(id);
    if (kids) {
      queue.push(...kids);
    }
  }
  return result;
}

/**
 * Parse a non-negative integer weight ceiling from user input.
 *
 * @param {string|number|null|undefined} rawString
 * @returns {number|null}
 */
export function parseMaxWeight(rawString) {
  const raw = String(rawString ?? "").trim();
  if (!raw) {
    return null;
  }
  const parsed = Number(raw);
  if (!Number.isFinite(parsed) || parsed < 0) {
    return null;
  }
  return Math.floor(parsed);
}

/**
 * Aggregate nodes that share the same profile key and collapse parallel edges.
 *
 * @param {Array<object>} nodes
 * @param {Array<object>} edges
 * @returns {{nodes: Array<object>, edges: Array<object>}}
 */
export function aggregateGraph(nodes, edges) {
  const groupByKey = new Map();
  const nodeToGroup = new Map();

  for (const node of nodes) {
    const key = node.profile_key || `id:${node.id}`;
    if (!groupByKey.has(key)) {
      groupByKey.set(key, []);
    }
    groupByKey.get(key).push(node);
  }

  const aggNodes = [];
  for (const members of groupByKey.values()) {
    const first = members[0];
    const totalCount = members.reduce(
      (sum, member) => sum + Math.max(1, Number(member.member_count || 1)),
      0,
    );
    const mergedMembers = [];
    const mergedMetaValues = new Map();
    const mergedBreakdown = {};

    for (const member of members) {
      const mCount = Math.max(1, Number(member.member_count || 1));
      if (Array.isArray(member.members) && member.members.length) {
        mergedMembers.push(...member.members);
      } else if (member.label) {
        mergedMembers.push(member.label);
      }

      const breakdown = member.meta_breakdown;
      if (breakdown && typeof breakdown === "object" && Object.keys(breakdown).length > 0) {
        for (const [field, counts] of Object.entries(breakdown)) {
          if (!counts || typeof counts !== "object") continue;
          if (!mergedBreakdown[field]) mergedBreakdown[field] = {};
          if (!mergedMetaValues.has(field)) mergedMetaValues.set(field, []);
          const seenVals = mergedMetaValues.get(field);
          for (const [val, cnt] of Object.entries(counts)) {
            if (!val || !(Number(cnt) > 0)) continue;
            mergedBreakdown[field][val] = (mergedBreakdown[field][val] || 0) + Number(cnt);
            if (!seenVals.includes(val)) seenVals.push(val);
          }
        }
      } else if (member.meta && typeof member.meta === "object") {
        for (const [field, rawVal] of Object.entries(member.meta)) {
          const val = String(rawVal ?? "").trim();
          if (!val) continue;
          if (!mergedBreakdown[field]) mergedBreakdown[field] = {};
          if (!mergedMetaValues.has(field)) mergedMetaValues.set(field, []);
          const seenVals = mergedMetaValues.get(field);
          mergedBreakdown[field][val] = (mergedBreakdown[field][val] || 0) + mCount;
          if (!seenVals.includes(val)) seenVals.push(val);
        }
      }
    }

    const mergedMeta = { ...(first.meta || {}) };
    for (const [field, values] of mergedMetaValues.entries()) {
      if (values.length) {
        mergedMeta[field] = values.join(" | ");
      }
    }

    const baseLabel = String(first.label || "").replace(/\s*\(\+\d+\)$/, "");
    const label =
      totalCount === 1
        ? first.label
        : `${baseLabel} (+${totalCount - 1})`;
    // Keep the representative id and carry its fields (cluster_id, meta,
    // profile_key, ...). Renumbering to 0..n-1 broke cluster filters and
    // every dataset-keyed override (colours, hide, table selection).
    const aggNode = {
      ...first,
      id: first.id,
      label,
      meta: mergedMeta,
      meta_breakdown: Object.keys(mergedBreakdown).length ? mergedBreakdown : first.meta_breakdown,
      members: mergedMembers.length ? mergedMembers : first.members,
      member_count: totalCount,
    };
    aggNodes.push(aggNode);
    for (const member of members) {
      nodeToGroup.set(member.id, first.id);
    }
  }

  const edgeMap = new Map();
  for (const edge of edges) {
    const source = nodeToGroup.get(edge.source);
    const target = nodeToGroup.get(edge.target);
    if (source === undefined || target === undefined || source === target) {
      continue;
    }
    const left = Math.min(source, target);
    const right = Math.max(source, target);
    const key = `${left}:${right}`;
    const previous = edgeMap.get(key);
    if (!previous || edge.weight < previous.weight) {
      edgeMap.set(key, {
        source: left,
        target: right,
        weight: edge.weight,
      });
    }
  }

  return {
    nodes: aggNodes,
    edges: Array.from(edgeMap.values()),
  };
}

/**
 * Determine which nodes should be collapsed given manual + threshold rules.
 *
 * @param {Array<object>} nodes
 * @param {Array<object>} edges
 * @param {Map} parentMap
 * @param {object} collapsedNodes
 * @param {number} threshold
 * @param {function} edgeKeyFn
 * @returns {Set<string>}
 */
export function resolveCollapsedNodeSet(
  nodes,
  edges,
  parentMap,
  collapsedNodes,
  threshold,
  edgeKeyFn,
) {
  const manual = new Set(
    Object.keys(collapsedNodes || {}).filter((id) => collapsedNodes[id]),
  );
  if (threshold <= 0 || !nodes.length || !edges.length || !parentMap) {
    return manual;
  }
  const edgeByKey = new Map();
  for (const edge of edges) {
    edgeByKey.set(edgeKeyFn(edge.source, edge.target), edge);
  }
  for (const node of nodes) {
    if (manual.has(String(node.id))) {
      continue;
    }
    const parentId = parentMap.get(node.id);
    if (parentId === undefined || parentId === -1) {
      continue;
    }
    const edge = edgeByKey.get(edgeKeyFn(node.id, parentId));
    if (edge && Number(edge.weight) > threshold) {
      manual.add(String(parentId));
    }
  }
  return manual;
}

/**
 * Filter edges by an upper weight bound.
 *
 * @param {Array<object>} edges
 * @param {number|null} maxWeight
 * @returns {Array<object>}
 */
export function filteredEdges(edges, maxWeight) {
  if (maxWeight === null || maxWeight === undefined) {
    return edges;
  }
  return edges.filter((edge) => Number(edge.weight) <= maxWeight);
}

/**
 * Compute the rendered radius for a node.
 *
 * @param {object} node
 * @param {boolean} scaleNodeSize
 * @returns {number}
 */
/**
 * Gap between two node outlines in the GrapeTree layout.
 *
 * GrapeTree (d3_m_tree.js) renders a link as
 * `node radii + scaled allele distance`, with distances mapped onto
 * `max_link_scale` (500 units) using either a linear, square-root or
 * logarithmic scale. Near-identical profiles therefore sit close together
 * while inter-cluster jumps stay long and readable.
 *
 * @param {number} weight allele distance of the branch
 * @param {number} maxWeight largest allele distance in the graph
 * @param {string} mode "linear" | "sqrt" | "log"
 * @param {number} gapScale multiplier from the branch-length slider
 * @returns {number} gap in layout units (0 for identical profiles)
 */
export function grapetreeGap(weight, maxWeight, mode, gapScale = 1) {
  const maxLink = Math.max(1, Number(maxWeight) || 1);
  const value = Math.min(Math.max(0, Number(weight) || 0), maxLink);
  let normalized;
  if (mode === "log") {
    normalized = Math.log2(value + 1) / Math.log2(maxLink + 1);
  } else if (mode === "sqrt") {
    normalized = Math.sqrt(value) / Math.sqrt(maxLink);
  } else {
    normalized = value / maxLink;
  }
  return 500 * Math.max(0.2, Number(gapScale) || 0) * normalized;
}

/**
 * Bounding box of drawn node circles.
 *
 * `SVGGraphicsElement.getBBox()` on a full MST (hundreds of nodes plus edge
 * labels) takes seconds in Chromium because every text run is measured.
 * Node positions and radii are already known, so the view fit can use this
 * cheap approximation instead.
 *
 * @param {Array<{x:number,y:number,radius?:number}>} nodes
 * @returns {{minX:number,minY:number,maxX:number,maxY:number}|null}
 */
export function graphBounds(nodes) {
  let minX = Infinity;
  let minY = Infinity;
  let maxX = -Infinity;
  let maxY = -Infinity;
  for (const node of nodes || []) {
    const x = Number(node.x);
    const y = Number(node.y);
    if (!Number.isFinite(x) || !Number.isFinite(y)) {
      continue;
    }
    const radius = Math.max(0, Number(node.radius) || 0);
    minX = Math.min(minX, x - radius);
    maxX = Math.max(maxX, x + radius);
    minY = Math.min(minY, y - radius);
    maxY = Math.max(maxY, y + radius);
  }
  if (!Number.isFinite(minX)) {
    return null;
  }
  return { minX, minY, maxX, maxY };
}

/**
 * SVG path for the node shape at a given index.
 *
 * Coordinates are **local** (centred on 0,0): node groups are already
 * translated to their layout position, so drawing at the node's absolute
 * (x, y) here would double the offset and detach the shapes from the tree.
 *
 * @param {number} index 0 circle, 1 square, 2 triangle, 3 diamond, 4 hexagon
 * @param {number} radius
 * @returns {string}
 */
export function nodeShapePath(index, radius) {
  const r = Math.max(0, Number(radius) || 0);
  switch (index) {
    case 0:
      return `M${-r},0 a${r},${r} 0 1,0 ${r * 2},0 a${r},${r} 0 1,0 ${-r * 2},0`;
    case 1:
      return `M${-r * 0.9},${-r * 0.9} h${r * 1.8} v${r * 1.8} h${-r * 1.8} z`;
    case 2:
      return `M0,${-r} L${r * 0.95},${r * 0.7} L${-r * 0.95},${r * 0.7} z`;
    case 3:
      return `M0,${-r} L${r},0 L0,${r} L${-r},0 z`;
    default: {
      const ir = r * 0.5;
      return (
        `M${-r},${-r * 0.4} L${-ir},${-r} L${ir},${-r} L${r},${-r * 0.4} ` +
        `L${r},${r * 0.4} L${ir},${r} L${-ir},${r} L${-r},${r * 0.4} z`
      );
    }
  }
}

/**
 * Automatic radius multiplier for dense graphs.
 *
 * At fit zoom a 600-node tree needs smaller circles relative to its branch
 * lengths, otherwise adjacent leaves merge into blobs. The user-facing node
 * size slider multiplies this factor.
 *
 * @param {number} nodeCount
 * @returns {number}
 */
export function autoNodeScale(nodeCount) {
  const count = Math.max(0, Number(nodeCount) || 0);
  if (count <= 25) {
    return 0.92;
  }
  if (count <= 80) {
    return 0.84;
  }
  if (count <= 250) {
    return 0.74;
  }
  if (count <= 600) {
    return 0.62;
  }
  if (count <= 1500) {
    return 0.50;
  }
  return 0.40;
}

export function nodeRadius(node, scaleNodeSize) {
  const count = Number(node.member_count || 1);
  if (!scaleNodeSize) {
    return count > 1 ? 11 : 8;
  }
  return Math.min(26, 7 + Math.sqrt(Math.max(1, count)) * 4.5);
}

/**
 * Extract atomic `[categoryValue, sampleCount]` pairs for a node's color field.
 *
 * Aggregated profile nodes store joined display strings in `node.meta[field]`
 * (e.g. `"East | North | South"`) alongside exact per-category counts in
 * `node.meta_breakdown[field]`. Reading `meta_breakdown` first ensures color
 * maps, legends, and pie slices operate strictly on true atomic categories.
 *
 * @param {object} node
 * @param {string} colorField
 * @returns {Array<[string, number]>}
 */
export function nodeCategoryCounts(node, colorField) {
  if (!colorField || !node) {
    return [];
  }
  const fallbackCount = Math.max(1, Number(node.member_count || 1));
  if (colorField === "cluster_id") {
    const cid = node.cluster_id;
    if (cid === undefined || cid === null || String(cid) === "-1" || String(cid) === "") {
      return [];
    }
    return [[String(cid), fallbackCount]];
  }
  const breakdown = node.meta_breakdown?.[colorField];
  if (breakdown && typeof breakdown === "object") {
    const entries = Object.entries(breakdown)
      .filter(([key, count]) => String(key).trim() !== "" && Number(count) > 0)
      .map(([key, count]) => [String(key).trim(), Number(count)])
      .sort((a, b) => (b[1] !== a[1] ? b[1] - a[1] : a[0].localeCompare(b[0])));
    if (entries.length > 0) {
      return entries;
    }
  }
  const raw = node.meta?.[colorField];
  if (raw === undefined || raw === null) {
    return [];
  }
  const text = String(raw).trim();
  if (!text) {
    return [];
  }
  if (text.includes(" | ")) {
    const parts = text
      .split(" | ")
      .map((part) => part.trim())
      .filter(Boolean);
    if (parts.length > 1) {
      const share = fallbackCount / parts.length;
      return parts.map((part) => [part, share]);
    }
  }
  return [[text, fallbackCount]];
}

/**
 * Build the inline style object for a legend item chip.
 *
 * Uses theme CSS custom properties and `color-mix` so chips stay legible in
 * both light and dark modes and work with hex or `hsl(...)` fallback colors.
 *
 * @param {object} item
 * @param {object} hiddenLegendValues
 * @returns {object}
 */
export function legendItemStyle(item, hiddenLegendValues) {
  const isHidden = Boolean(hiddenLegendValues?.[item.value]);
  return {
    background: isHidden
      ? "var(--surface-2)"
      : `color-mix(in srgb, ${item.color} 15%, var(--surface))`,
    borderColor: isHidden
      ? "var(--border)"
      : `color-mix(in srgb, ${item.color} 50%, var(--border-strong))`,
    color: isHidden ? "var(--text-3)" : "var(--text-1)",
    cursor: "pointer",
  };
}

/**
 * Map categorical field values to colors, ordered by total isolate count.
 *
 * @param {Array<object>} nodes
 * @param {string} colorField
 * @param {string} schemeName
 * @returns {Map<string, string>}
 */
export function colorMapFor(nodes, colorField, schemeName) {
  if (!colorField) {
    return new Map();
  }
  const activePalette = COLOR_SCHEMES[schemeName] || PALETTE;
  const counts = new Map();
  for (const node of nodes) {
    for (const [value, count] of nodeCategoryCounts(node, colorField)) {
      counts.set(value, (counts.get(value) || 0) + count);
    }
  }
  const values = Array.from(counts.entries())
    .sort((left, right) => {
      if (right[1] !== left[1]) {
        return right[1] - left[1];
      }
      return left[0].localeCompare(right[0]);
    })
    .map(([value]) => value);
  const mapping = new Map();
  values.forEach((value, index) => {
    if (index < activePalette.length) {
      mapping.set(value, activePalette[index]);
    } else {
      const hue = Math.round((index * 137.508) % 360);
      const saturation = 62 + (index % 3) * 10;
      const lightness = 42 + (index % 4) * 6;
      mapping.set(value, `hsl(${hue}, ${saturation}%, ${lightness}%)`);
    }
  });
  return mapping;
}

/**
 * Compute effective branch weight for layout geometry.
 *
 * When `longBranchMode === "shorten"` and `weight > longBranchThreshold`,
 * excess weight above the threshold is compressed logarithmically so distant
 * outliers pull closer while preserving monotonic branch ordering.
 *
 * @param {number} weight
 * @param {string} longBranchMode
 * @param {number} longBranchThreshold
 * @returns {number}
 */
export function effectiveBranchWeight(weight, longBranchMode, longBranchThreshold) {
  const w = Math.max(0, Number(weight) || 0);
  const threshold = Number(longBranchThreshold) || 0;
  if (longBranchMode === "shorten" && threshold > 0 && w > threshold) {
    return threshold + Math.log2(1 + (w - threshold)) * 1.5;
  }
  return w;
}

/**
 * Compute outward, branch-avoiding label placement relative to a node center.
 *
 * @param {object} node - `{ x, y, radius, isRoot }`
 * @param {string} layoutMode - `"grapetree" | "radial" | "tree"`
 * @param {[number, number]|null} parentPoint
 * @param {boolean} [hasChildren=false]
 * @returns {{ dx: number, dy: number, textAnchor: "start"|"end"|"middle" }}
 */
export function computeNodeLabelPlacement(
  node,
  layoutMode,
  parentPoint,
  hasChildren = false,
) {
  const r = Number(node.radius) || 8;
  if (layoutMode === "tree") {
    if (hasChildren) {
      return {
        dx: -(r + 6),
        dy: -(r + 3),
        textAnchor: "end",
      };
    }
    return {
      dx: r + 7,
      dy: 4,
      textAnchor: "start",
    };
  }

  let angle = -Math.PI / 4;
  if (parentPoint && Array.isArray(parentPoint)) {
    const vx = node.x - parentPoint[0];
    const vy = node.y - parentPoint[1];
    if (Math.hypot(vx, vy) > 1e-3) {
      angle = Math.atan2(vy, vx);
    }
  } else if (layoutMode === "radial") {
    const vx = node.x - LAYOUT_CENTER_X;
    const vy = node.y - LAYOUT_CENTER_Y;
    if (Math.hypot(vx, vy) > 1e-3) {
      angle = Math.atan2(vy, vx);
    }
  }

  const cos = Math.cos(angle);
  const sin = Math.sin(angle);
  const pad = r + 7;

  // Internal hubs / chain nodes in grapetree & radial have children continuing
  // outward along `angle`, so offset their labels cleanly perpendicular to the
  // incoming branch (preferring above the line) to avoid sitting on child edges.
  if (hasChildren && !node.isRoot) {
    let nx = -sin;
    let ny = cos;
    if (ny > 0.25) {
      nx = -nx;
      ny = -ny;
    }
    const offset = r + 9;
    return {
      dx: nx * offset,
      dy: ny * offset + 3,
      textAnchor: Math.abs(nx) < 0.35 ? "middle" : nx < 0 ? "end" : "start",
    };
  }

  if (Math.abs(cos) < 0.25) {
    return {
      dx: cos * pad,
      dy: sin >= 0 ? pad + 8 : -(pad + 2),
      textAnchor: "middle",
    };
  }
  if (cos < 0) {
    return {
      dx: cos * pad - 2,
      dy: sin * pad + 3.5,
      textAnchor: "end",
    };
  }
  return {
    dx: cos * pad + 2,
    dy: sin * pad + 3.5,
    textAnchor: "start",
  };
}

/**
 * Priority-sorted screen-space label collision filter for semantic zoom LOD.
 *
 * @param {Array<{ id: number|string, x: number, y: number, width: number, height: number, textAnchor: string, priority: number, alwaysShow?: boolean }>} items
 * @param {Array<{ id: number|string, x: number, y: number, radius: number }>} circles
 * @param {number} scale
 * @param {"auto"|"all"|"off"} [mode="auto"]
 * @returns {Set<number|string>}
 */
export function selectVisibleLabels(items, circles, scale, mode = "auto") {
  const visible = new Set();
  if (!Array.isArray(items) || items.length === 0 || mode === "off") {
    return visible;
  }
  if (mode === "all") {
    for (const item of items) {
      visible.add(item.id);
    }
    return visible;
  }

  const s = Math.max(0.05, Number(scale) || 1);
  const sorted = [...items].sort((a, b) => (b.priority || 0) - (a.priority || 0));
  const margin = 3;
  const CELL = 64;
  const cellKey = (gx, gy) => `${gx},${gy}`;

  const toScreenRect = (item) => {
    const sx = item.x * s;
    const sy = item.y * s;
    const w = item.width;
    const h = item.height;
    let left = sx;
    if (item.textAnchor === "end") {
      left = sx - w;
    } else if (item.textAnchor === "middle") {
      left = sx - w / 2;
    }
    return {
      left: left - margin,
      right: left + w + margin,
      top: sy - h * 0.78 - margin,
      bottom: sy + h * 0.28 + margin,
    };
  };

  const overlapsRect = (a, b) =>
    a.left < b.right && a.right > b.left && a.top < b.bottom && a.bottom > b.top;

  // Uniform 2D spatial hash grid for node circles (O(1) average lookup)
  const circleGrid = new Map();
  if (Array.isArray(circles)) {
    for (let i = 0; i < circles.length; i += 1) {
      const c = circles[i];
      const cx = c.x * s;
      const cy = c.y * s;
      const r = Math.max(2, c.radius * s - 1);
      const entry = { id: c.id, cx, cy, r, r2: r * r };
      const x0 = Math.floor((cx - r) / CELL);
      const x1 = Math.floor((cx + r) / CELL);
      const y0 = Math.floor((cy - r) / CELL);
      const y1 = Math.floor((cy + r) / CELL);
      for (let gx = x0; gx <= x1; gx += 1) {
        for (let gy = y0; gy <= y1; gy += 1) {
          const key = cellKey(gx, gy);
          let bucket = circleGrid.get(key);
          if (!bucket) {
            bucket = [];
            circleGrid.set(key, bucket);
          }
          bucket.push(entry);
        }
      }
    }
  }

  // Uniform 2D spatial hash grid for accepted label rectangles
  const rectGrid = new Map();
  const insertRect = (rect) => {
    const x0 = Math.floor(rect.left / CELL);
    const x1 = Math.floor(rect.right / CELL);
    const y0 = Math.floor(rect.top / CELL);
    const y1 = Math.floor(rect.bottom / CELL);
    for (let gx = x0; gx <= x1; gx += 1) {
      for (let gy = y0; gy <= y1; gy += 1) {
        const key = cellKey(gx, gy);
        let bucket = rectGrid.get(key);
        if (!bucket) {
          bucket = [];
          rectGrid.set(key, bucket);
        }
        bucket.push(rect);
      }
    }
  };

  for (let idx = 0; idx < sorted.length; idx += 1) {
    const item = sorted[idx];
    const rect = toScreenRect(item);
    if (item.alwaysShow) {
      visible.add(item.id);
      insertRect(rect);
      continue;
    }

    const x0 = Math.floor(rect.left / CELL);
    const x1 = Math.floor(rect.right / CELL);
    const y0 = Math.floor(rect.top / CELL);
    const y1 = Math.floor(rect.bottom / CELL);

    let blocked = false;
    rectLoop: for (let gx = x0; gx <= x1; gx += 1) {
      for (let gy = y0; gy <= y1; gy += 1) {
        const bucket = rectGrid.get(cellKey(gx, gy));
        if (!bucket) continue;
        for (let k = 0; k < bucket.length; k += 1) {
          if (overlapsRect(rect, bucket[k])) {
            blocked = true;
            break rectLoop;
          }
        }
      }
    }

    if (!blocked && circleGrid.size > 0) {
      const innerLeft = rect.left + margin;
      const innerRight = rect.right - margin;
      const innerTop = rect.top + margin;
      const innerBottom = rect.bottom - margin;
      circleLoop: for (let gx = x0; gx <= x1; gx += 1) {
        for (let gy = y0; gy <= y1; gy += 1) {
          const bucket = circleGrid.get(cellKey(gx, gy));
          if (!bucket) continue;
          for (let k = 0; k < bucket.length; k += 1) {
            const c = bucket[k];
            if (c.id === item.id) continue;
            const closestX = Math.max(innerLeft, Math.min(c.cx, innerRight));
            const closestY = Math.max(innerTop, Math.min(c.cy, innerBottom));
            const dx = c.cx - closestX;
            const dy = c.cy - closestY;
            if (dx * dx + dy * dy < c.r2) {
              blocked = true;
              break circleLoop;
            }
          }
        }
      }
    }

    if (!blocked) {
      visible.add(item.id);
      insertRect(rect);
    }
  }

  return visible;
}

/**
 * Strictly planar, convex-cone GrapeTree layout for spanning trees & forests.
 *
 * Planarity guarantee:
 *  - Every non-root node is assigned a strictly convex angular cone of span
 *    `<= 0.92 * Math.PI < Math.PI`.
 *  - Every internal node partitions its cone into strictly contiguous,
 *    pairwise-disjoint sub-cones (zero inflation, zero overlap) and steps
 *    each child along its sub-cone's center ray.
 *  - Because convex cones are closed under positive vector addition, every
 *    descendant edge of a subtree stays strictly inside its own disjoint cone,
 *    making edge crossings mathematically impossible for any tree topology or
 *    branch-length distribution.
 *  - Disconnected components are packed via measured bounding boxes so
 *    separate trees never overlap.
 *
 * @param {object} params
 * @param {Array<number|string>} params.componentRoots
 * @param {Map<number|string, Array<number|string>>} params.children
 * @param {Map<number|string, number>} params.linkWeightByChild
 * @param {(weight: number) => number} params.gapOf
 * @param {Map<number|string, number>} params.nodeRadiusById
 * @returns {Map<number|string, [number, number]>}
 */
export function computeGrapeTreePositions({
  componentRoots,
  children,
  linkWeightByChild,
  gapOf,
  nodeRadiusById,
}) {
  const leafCount = new Map();
  for (const rootId of componentRoots) {
    const stack = [[rootId, false]];
    while (stack.length > 0) {
      const frame = stack[stack.length - 1];
      const [nodeId, expanded] = frame;
      const kids = children.get(nodeId) || [];
      if (!expanded && kids.length > 0) {
        frame[1] = true;
        for (let i = 0; i < kids.length; i += 1) {
          stack.push([kids[i], false]);
        }
        continue;
      }
      let leaves = 0;
      for (let i = 0; i < kids.length; i += 1) {
        leaves += leafCount.get(kids[i]) || 1;
      }
      leafCount.set(nodeId, leaves || 1);
      stack.pop();
    }
  }

  const interleaveKids = (kids) => {
    if (kids.length <= 2) return kids;
    const sorted = [...kids].sort(
      (a, b) => (leafCount.get(b) || 1) - (leafCount.get(a) || 1),
    );
    const arranged = new Array(sorted.length);
    let left = 0;
    let right = sorted.length - 1;
    let toggle = true;
    for (let i = 0; i < sorted.length; i += 1) {
      if (toggle) {
        arranged[left++] = sorted[i];
      } else {
        arranged[right--] = sorted[i];
      }
      toggle = !toggle;
    }
    return arranged;
  };

  const MAX_CONVEX_HALF = Math.PI * 0.46; // 165.6° < 180° => strictly convex cone

  const layoutComponent = (rootId) => {
    const localPos = new Map();
    localPos.set(rootId, [0, 0]);
    const pending = [[rootId, 0, 0, -Math.PI, Math.PI, true]];

    while (pending.length > 0) {
      const [parentId, px, py, startAngle, endAngle, isRoot] = pending.pop();
      const rawKids = children.get(parentId) || [];
      if (rawKids.length === 0) {
        continue;
      }
      const kids = isRoot ? interleaveKids(rawKids) : rawKids;
      const parentR = nodeRadiusById.get(parentId) ?? 10;
      const exponent = isRoot ? 0.9 : 0.94;
      const weights = kids.map((kidId) => Math.pow(leafCount.get(kidId) || 1, exponent));
      const totalWeight = weights.reduce((sum, w) => sum + w, 0) || 1;
      const span = endAngle - startAngle;

      let cursor = startAngle;
      for (let i = 0; i < kids.length; i += 1) {
        const kidId = kids[i];
        const share = weights[i] / totalWeight;
        const subStart = cursor;
        const subEnd = i === kids.length - 1 ? endAngle : cursor + span * share;
        cursor = subEnd;

        const theta = (subStart + subEnd) / 2;
        const halfSpan = (subEnd - subStart) / 2;
        const childR = nodeRadiusById.get(kidId) ?? 8;
        const rawGap = gapOf(linkWeightByChild.get(kidId) || 0);
        const baseDist = parentR + childR + Math.max(6, rawGap);

        // Optional gentle ray-only clearance when >= 3 siblings share a tight
        // hub wedge. Stepping strictly along ray `theta` inside `(subStart,
        // subEnd)` preserves 100% convex-cone planarity with zero crossings.
        let dist = baseDist;
        if (kids.length >= 3 && halfSpan < Math.PI / 2) {
          const sinHalf = Math.sin(halfSpan);
          if (sinHalf > 1e-4 && baseDist * sinHalf < childR + 1.5) {
            const needed = (childR + 1.5) / Math.max(0.12, sinHalf);
            dist = Math.min(baseDist * 1.45, Math.max(baseDist, needed));
          }
        }

        const cx = px + Math.cos(theta) * dist;
        const cy = py + Math.sin(theta) * dist;
        localPos.set(kidId, [cx, cy]);

        // Clamp every non-root child's outgoing interval strictly inside
        // `[subStart, subEnd]` AND strictly narrower than 180° so every
        // subtree lives in a convex cone.
        const childStart = Math.max(subStart, theta - MAX_CONVEX_HALF);
        const childEnd = Math.min(subEnd, theta + MAX_CONVEX_HALF);
        pending.push([kidId, cx, cy, childStart, childEnd, false]);
      }
    }

    let minX = Infinity;
    let maxX = -Infinity;
    let minY = Infinity;
    let maxY = -Infinity;
    for (const [id, [x, y]] of localPos.entries()) {
      const r = nodeRadiusById.get(id) ?? 8;
      if (x - r < minX) minX = x - r;
      if (x + r > maxX) maxX = x + r;
      if (y - r < minY) minY = y - r;
      if (y + r > maxY) maxY = y + r;
    }
    if (!Number.isFinite(minX)) {
      minX = maxX = minY = maxY = 0;
    }
    return { localPos, minX, maxX, minY, maxY };
  };

  const components = componentRoots.map(layoutComponent);
  const positions = new Map();
  if (components.length === 1) {
    const comp = components[0];
    for (const [id, [x, y]] of comp.localPos.entries()) {
      positions.set(id, [LAYOUT_CENTER_X + x, LAYOUT_CENTER_Y + y]);
    }
    return positions;
  }

  const gapBetween = 140;
  const totalWidth =
    components.reduce((sum, c) => sum + (c.maxX - c.minX), 0) +
    gapBetween * Math.max(0, components.length - 1);
  let cursorX = LAYOUT_CENTER_X - totalWidth / 2;

  for (const comp of components) {
    const offsetX = cursorX - comp.minX;
    const offsetY = LAYOUT_CENTER_Y - (comp.minY + comp.maxY) / 2;
    for (const [id, [x, y]] of comp.localPos.entries()) {
      positions.set(id, [x + offsetX, y + offsetY]);
    }
    cursorX += comp.maxX - comp.minX + gapBetween;
  }

  return positions;
}

/**
 * Count proper edge-segment crossings in a 2D drawing (excluding edges that
 * share an endpoint). Useful for verifying tree planarity in tests.
 *
 * @param {Map<number|string, [number, number]>} positions
 * @param {Array<{ source: number|string, target: number|string }>} edges
 * @returns {number}
 */
export function countProperEdgeCrossings(positions, edges) {
  const segments = [];
  for (const edge of edges) {
    const a = positions.get(edge.source);
    const b = positions.get(edge.target);
    if (!a || !b) continue;
    segments.push({ source: edge.source, target: edge.target, a, b });
  }
  const orient = (p, q, r) =>
    (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
  const eps = 1e-7;
  let crossings = 0;
  for (let i = 0; i < segments.length; i += 1) {
    const s1 = segments[i];
    for (let j = i + 1; j < segments.length; j += 1) {
      const s2 = segments[j];
      if (
        s1.source === s2.source ||
        s1.source === s2.target ||
        s1.target === s2.source ||
        s1.target === s2.target
      ) {
        continue;
      }
      const o1 = orient(s1.a, s1.b, s2.a);
      const o2 = orient(s1.a, s1.b, s2.b);
      const o3 = orient(s2.a, s2.b, s1.a);
      const o4 = orient(s2.a, s2.b, s1.b);
      if (o1 * o2 < -eps && o3 * o4 < -eps) {
        crossings += 1;
      }
    }
  }
  return crossings;
}

/**
 * Assign radial positions to tree nodes using a greedy angle-allocation strategy.
 *
 * @param {Array<object>} nodes
 * @param {Array<object>} edges
 * @param {number|string} rootId
 * @param {Map} depthMap
 * @returns {Map<number|string, [number, number]>}
 */
export function greedyRadialLayout(nodes, edges, rootId, depthMap) {
  const nodeById = new Map(nodes.map((node) => [node.id, node]));
  const children = new Map(nodes.map((node) => [node.id, []]));
  const adjacency = new Map(nodes.map((node) => [node.id, []]));
  const parentMap = new Map();

  for (const edge of edges) {
    adjacency.get(edge.source)?.push(edge.target);
    adjacency.get(edge.target)?.push(edge.source);
  }

  // Build the hierarchy with breadth-first traversal, not by comparing
  // accumulated depths: zero-weight edges (identical profiles) leave the
  // parent and child at the same depth, and a strict depth comparison
  // silently drops those subtrees from the tree — they then become
  // "roots" with their own angular sectors and the drawing degenerates
  // into crossing chords.
  const roots = [];
  const visitFrom = (startId) => {
    roots.push(startId);
    parentMap.set(startId, -1);
    const queue = [startId];
    while (queue.length) {
      const current = queue.shift();
      for (const next of adjacency.get(current) || []) {
        if (parentMap.has(next)) {
          continue;
        }
        parentMap.set(next, current);
        children.get(current)?.push(next);
        queue.push(next);
      }
    }
  };
  if (nodeById.has(rootId)) {
    visitFrom(rootId);
  }
  for (const node of nodes) {
    if (!parentMap.has(node.id)) {
      visitFrom(node.id);
    }
  }

  children.forEach((childList) => {
    childList.sort((left, right) => {
      const leftCount = Number(nodeById.get(left)?.member_count || 1);
      const rightCount = Number(nodeById.get(right)?.member_count || 1);
      return rightCount - leftCount;
    });
  });

  const leafCount = new Map();
  const computeLeaves = (nodeId) => {
    const kids = children.get(nodeId) || [];
    if (kids.length === 0) {
      leafCount.set(nodeId, 1);
      return 1;
    }
    let total = 0;
    for (const kid of kids) {
      total += computeLeaves(kid);
    }
    leafCount.set(nodeId, total);
    return total;
  };

  const uniqueRoots = [...new Set(roots.filter((nodeId) => nodeById.has(nodeId)))];
  for (const nodeId of uniqueRoots) {
    computeLeaves(nodeId);
  }

  const nodeAngles = new Map();
  const nodeRadii = new Map();
  const maxWeightedDepth = Math.max(...nodes.map((node) => depthMap.get(node.id) || 0), 1);
  const maxRadius = LAYOUT_MAX_RADIUS;

  const assignAngles = (nodeId, startAngle, endAngle) => {
    nodeAngles.set(nodeId, (startAngle + endAngle) / 2);
    nodeRadii.set(nodeId, ((depthMap.get(nodeId) || 0) / maxWeightedDepth) * maxRadius);

    const kids = children.get(nodeId) || [];
    if (kids.length === 0) {
      return;
    }

    const totalLeaves = leafCount.get(nodeId) || kids.length;
    let currentAngle = startAngle;

    for (const kid of kids) {
      const kidLeaves = leafCount.get(kid) || 1;
      const kidSpan = (endAngle - startAngle) * (kidLeaves / totalLeaves);
      assignAngles(kid, currentAngle, currentAngle + kidSpan);
      currentAngle += kidSpan;
    }
  };

  if (uniqueRoots.length === 1) {
    assignAngles(uniqueRoots[0], 0, 2 * Math.PI);
  } else {
    const rootSpan = (2 * Math.PI) / uniqueRoots.length;
    uniqueRoots.forEach((nodeId, index) => {
      assignAngles(nodeId, index * rootSpan, (index + 1) * rootSpan);
    });
  }

  const centerX = LAYOUT_CENTER_X;
  const centerY = LAYOUT_CENTER_Y;
  const positions = new Map();
  for (const node of nodes) {
    const angle = (nodeAngles.get(node.id) || 0) - Math.PI / 2;
    const radius = nodeRadii.get(node.id) || 0;
    positions.set(node.id, [
      centerX + radius * Math.cos(angle),
      centerY + radius * Math.sin(angle),
    ]);
  }

  return positions;
}

/**
 * Adjust radial positions so children lie on concentric depth rings.
 *
 * @param {Array<object>} nodes
 * @param {Array<object>} edges
 * @param {Map} positions
 * @param {Map} depthMap
 * @returns {Map<number|string, [number, number]>}
 */
export function correctBranchLengths(nodes, edges, positions, depthMap) {
  const parentMap = new Map();
  const kids = new Map(nodes.map((node) => [node.id, []]));
  const adjacency = new Map(nodes.map((node) => [node.id, []]));

  for (const edge of edges) {
    adjacency.get(edge.source)?.push({ id: edge.target, weight: edge.weight });
    adjacency.get(edge.target)?.push({ id: edge.source, weight: edge.weight });
  }

  // BFS from lowest-depth node per component so zero-weight edges (equal depth)
  // are preserved instead of silently dropped.
  const sortedNodes = [...nodes].sort(
    (a, b) => (depthMap.get(a.id) ?? 0) - (depthMap.get(b.id) ?? 0),
  );
  const visitedInit = new Set();
  const roots = [];
  for (const node of sortedNodes) {
    if (visitedInit.has(node.id)) {
      continue;
    }
    roots.push(node);
    visitedInit.add(node.id);
    const queue = [node.id];
    while (queue.length) {
      const current = queue.shift();
      for (const next of adjacency.get(current) || []) {
        if (visitedInit.has(next.id)) {
          continue;
        }
        visitedInit.add(next.id);
        parentMap.set(next.id, { id: current, weight: next.weight });
        kids.get(current)?.push(next.id);
        queue.push(next.id);
      }
    }
  }
  if (!roots.length) {
    return positions;
  }

  const maxWeightedDepth = Math.max(...nodes.map((node) => depthMap.get(node.id) || 0), 1);
  const maxRadius = LAYOUT_MAX_RADIUS;
  const centerX = LAYOUT_CENTER_X;
  const centerY = LAYOUT_CENTER_Y;
  const order = [];
  const visited = new Set();

  for (const root of roots) {
    if (visited.has(root.id)) {
      continue;
    }
    visited.add(root.id);
    const queue = [root.id];
    while (queue.length) {
      const current = queue.shift();
      order.push(current);
      for (const child of kids.get(current) || []) {
        if (!visited.has(child)) {
          visited.add(child);
          queue.push(child);
        }
      }
    }
  }

  const corrected = new Map(positions);
  for (let iteration = 0; iteration < 6; iteration += 1) {
    for (const current of order) {
      const parentInfo = parentMap.get(current);
      if (!parentInfo) {
        continue;
      }

      const parentPos = corrected.get(parentInfo.id);
      const currentPos = corrected.get(current);
      if (!parentPos || !currentPos) {
        continue;
      }

      const targetDist = ((depthMap.get(current) || 0) / maxWeightedDepth) * maxRadius;
      const dx = currentPos[0] - centerX;
      const dy = currentPos[1] - centerY;
      const angle = Math.atan2(dy, dx);
      const currentDist = Math.sqrt(dx * dx + dy * dy);

      if (Math.abs(currentDist - targetDist) > 2) {
        corrected.set(current, [
          centerX + targetDist * Math.cos(angle),
          centerY + targetDist * Math.sin(angle),
        ]);
      }
    }
  }

  return corrected;
}

/**
 * Recursively build a Newick string from a rooted tree.
 *
 * @param {number|string} nodeId
 * @param {number|string|null} parent
 * @param {Map} weightMap
 * @param {Map} childrenMap
 * @param {Set} visited
 * @param {Array<object>} nodes
 * @returns {string}
 */
export function buildNewick(nodeId, parent, weightMap, childrenMap, visited, nodes) {
  // Iterative post-order: a 10k-node MST used to overflow the call stack
  // with the recursive version (chains deeper than ~5k nodes).
  const labels = new Map((nodes || []).map((node) => [node.id, node.label]));
  visited.add(nodeId);
  const stack = [
    {
      id: nodeId,
      parent,
      kids: childrenMap.get(nodeId) || [],
      next: 0,
      parts: [],
    },
  ];
  while (stack.length > 0) {
    const frame = stack[stack.length - 1];
    if (frame.next < frame.kids.length) {
      const kidId = frame.kids[frame.next];
      frame.next += 1;
      if (visited.has(kidId)) {
        continue;
      }
      visited.add(kidId);
      stack.push({
        id: kidId,
        parent: frame.id,
        kids: childrenMap.get(kidId) || [],
        next: 0,
        parts: [],
      });
      continue;
    }
    const label = labels.get(frame.id) ?? String(frame.id);
    let result = "";
    if (frame.parts.length > 0) {
      result += `(${frame.parts.join(",")})`;
    }
    result += String(label).replace(/[\s()[\]{}:;,]/g, "_");
    if (frame.parent !== null) {
      const weight = weightMap.get(String(frame.id));
      if (weight !== undefined) {
        result += `:${Number(weight).toFixed(2)}`;
      }
    }
    stack.pop();
    if (stack.length === 0) {
      return result;
    }
    stack[stack.length - 1].parts.push(result);
  }
  return "";
}
