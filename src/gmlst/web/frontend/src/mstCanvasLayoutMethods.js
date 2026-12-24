/**
 * SVG scale bar, in-graph legend, overlap relief, and base layout coordinate
 * computation methods for VisualApp.
 */

import * as d3 from "d3";

import { appendSvgLegendElement, computeSvgLegendLayout } from "./svgLegend.js";
import {
  LAYOUT_CENTER_X,
  LAYOUT_CENTER_Y,
  LAYOUT_MAX_RADIUS,
  computeGrapeTreePositions,
  edgeKey,
  edgeLength,
  effectiveBranchWeight,
  grapetreeGap,
  highlightedPathEdges,
  highlightedPathNodes,
  nodeRadius,
} from "./visualLayout.js";

export const mstCanvasLayoutMethods = {
  _drawScaleBar(svg) {
    svg?.querySelector(".scale-bar")?.remove();
    if (!svg || !this.graphGroup) {
      return;
    }

    const viewScale = Number(this.view.scale) || 1;
    const minBarPx = 40;
    const maxBarPx = 150;
    const targetBarPx = 100;
    const candidates = [];

    for (let exponent = 0; exponent <= 6; exponent += 1) {
      const base = 10 ** exponent;
      candidates.push(base, 2 * base, 5 * base);
    }

    // Never label the ruler with a weight the data does not contain:
    // at strong zoom-out the rendered lengths of huge candidates happen
    // to land in the pixel range (e.g. "1000000 alleles" on a cgMLST
    // tree whose longest edge is ~600).
    const dataMax = Number(this.edgeWeightMax) || 0;
    const pool = dataMax
      ? candidates.filter((value) => value <= dataMax)
      : candidates;
    const allowed = pool.length ? pool : [Math.max(1, dataMax)];

    let barWeight = allowed[0];
    let bestInRange = null;
    let bestFallback = null;

    for (const value of allowed) {
      const renderedLength = this._edgeUnitFor && Number(this._edgeUnitPx) > 0
        ? this._edgeUnitFor(value) * Number(this._edgeUnitPx) * viewScale
        : edgeLength(value, this.edgeLengthMode, this.edgeLengthScale) * viewScale;
      const candidate = {
        value,
        renderedLength,
        distanceToTarget: Math.abs(renderedLength - targetBarPx),
      };
      if (renderedLength >= minBarPx && renderedLength <= maxBarPx) {
        if (!bestInRange || candidate.distanceToTarget < bestInRange.distanceToTarget) {
          bestInRange = candidate;
        }
        continue;
      }
      if (!bestFallback || candidate.distanceToTarget < bestFallback.distanceToTarget) {
        bestFallback = candidate;
      }
    }

    if (bestInRange) {
      barWeight = bestInRange.value;
    } else if (bestFallback) {
      barWeight = bestFallback.value;
    }

    const unitFor = this._edgeUnitFor;
    const unitPx = Number(this._edgeUnitPx) || 0;
    const barLen = unitFor && unitPx > 0
      ? unitFor(barWeight) * unitPx * viewScale
      : edgeLength(barWeight, this.edgeLengthMode, this.edgeLengthScale) * viewScale;
    if (barLen < 12) {
      return; // too small to read; omit instead of drawing a fake ruler
    }
    const vb = svg.viewBox.baseVal;
    const svgH = vb.height || 900;
    const x = 30;
    const y = svgH - 30;
    const ns = "http://www.w3.org/2000/svg";

    const g = document.createElementNS(ns, "g");
    g.setAttribute("class", "scale-bar");
    g.setAttribute("transform", `translate(${x}, ${y})`);

    const bg = document.createElementNS(ns, "rect");
    bg.setAttribute("x", "-8");
    bg.setAttribute("y", "-22");
    bg.setAttribute("width", String(barLen + 16));
    bg.setAttribute("height", "30");
    bg.setAttribute("rx", "6");
    const gtheme = this.graphTheme();
    bg.setAttribute("fill", gtheme.scaleBg);
    bg.setAttribute("stroke", gtheme.scaleStroke);
    bg.setAttribute("stroke-width", "0.8");
    g.appendChild(bg);

    const line = document.createElementNS(ns, "line");
    line.setAttribute("x1", "0");
    line.setAttribute("y1", "0");
    line.setAttribute("x2", String(barLen));
    line.setAttribute("y2", "0");
    line.setAttribute("stroke", gtheme.edgeLabel);
    line.setAttribute("stroke-width", "2");
    g.appendChild(line);

    const leftTick = document.createElementNS(ns, "line");
    leftTick.setAttribute("x1", "0");
    leftTick.setAttribute("y1", "-5");
    leftTick.setAttribute("x2", "0");
    leftTick.setAttribute("y2", "5");
    leftTick.setAttribute("stroke", gtheme.edgeLabel);
    leftTick.setAttribute("stroke-width", "2");
    g.appendChild(leftTick);

    const rightTick = document.createElementNS(ns, "line");
    rightTick.setAttribute("x1", String(barLen));
    rightTick.setAttribute("y1", "-5");
    rightTick.setAttribute("x2", String(barLen));
    rightTick.setAttribute("y2", "5");
    rightTick.setAttribute("stroke", gtheme.edgeLabel);
    rightTick.setAttribute("stroke-width", "2");
    g.appendChild(rightTick);

    const text = document.createElementNS(ns, "text");
    const modeSuffix =
      this.edgeLengthMode === "log"
        ? this.t("hud.scaleBarModeLog")
        : this.edgeLengthMode === "sqrt"
          ? this.t("hud.scaleBarModeSqrt")
          : "";
    const baseStr =
      barWeight === 1
        ? this.t("hud.scaleBarOneAllele")
        : this.t("hud.scaleBarAlleles", { n: barWeight });
    const labelStr = `${baseStr}${modeSuffix}`;
    const cjkCount = (labelStr.match(/[\u4e00-\u9fff]/g) || []).length;
    const estTextW = cjkCount * 11.5 + (labelStr.length - cjkCount) * 6.8;
    const bgWidth = Math.max(barLen + 20, estTextW + 20);
    bg.setAttribute("width", String(bgWidth));
    text.setAttribute("x", String(Math.max(barLen / 2, (bgWidth - 16) / 2)));
    text.setAttribute("y", "-7");
    text.setAttribute("text-anchor", "middle");
    text.setAttribute("font-size", "11");
    text.setAttribute("fill", gtheme.edgeLabel);
    text.setAttribute("font-family", '"IBM Plex Sans", sans-serif');
    text.setAttribute("font-weight", "600");
    text.textContent = labelStr;
    g.appendChild(text);

    svg.appendChild(g);
  },
  _buildShapeLegendItems() {
    if (!this.shapeBy) return [];
    const nodes = this.currentCollapseSourceGraph?.nodes || this.graphSource?.nodes || [];
    const counts = new Map();
    for (const node of nodes) {
      const raw = node.meta?.[this.shapeBy];
      if (raw === undefined || raw === null) continue;
      const val = String(raw).trim();
      if (!val) continue;
      counts.set(val, (counts.get(val) || 0) + Math.max(1, Number(node.member_count || 1)));
    }
    return Array.from(counts.entries())
      .sort((a, b) => (b[1] !== a[1] ? b[1] - a[1] : a[0].localeCompare(b[0])))
      .map(([value, count]) => ({
        value,
        count: Math.round(count),
        shapeIndex: this.shapeIndexFor(value),
      }));
  },
  _drawSvgLegend(svg) {
    svg?.querySelector(".svg-legend")?.remove();
    if (!svg || !this.graphGroup || !this.showSvgLegend) {
      return;
    }
    const vb = svg.viewBox?.baseVal;
    const svgW = (vb && vb.width) || 1400;
    const svgH = (vb && vb.height) || 900;
    const colorTitle =
      this.colorBy === "cluster_id" ? this.t("studio.colorCluster") : this.colorBy;
    const layout = computeSvgLegendLayout({
      colorBy: this.colorBy,
      colorTitle,
      legendItems: this.legendItems,
      hiddenLegendValues: this.hiddenLegendValues,
      shapeBy: this.shapeBy,
      shapeItems: this._buildShapeLegendItems(),
      svgWidth: svgW,
      svgHeight: svgH,
      position: this.svgLegendPos,
      moreLabelFn: (count) => this.t("legend.more", { count }),
    });
    if (!layout) {
      return;
    }
    const g = appendSvgLegendElement(svg, layout, {
      theme: this.graphTheme(),
      dragHint: this.t("legend.dragHint"),
    });
    g.addEventListener("dblclick", (event) => {
      event.stopPropagation();
      this.svgLegendPos = null;
      this._drawSvgLegend(svg);
    });
    g.addEventListener("mousedown", (event) => {
      if (event.button !== 0) return;
      event.stopPropagation();
      event.preventDefault();
      const rect = svg.getBoundingClientRect();
      if (!rect.width || !rect.height) return;
      const scaleX = svgW / rect.width;
      const scaleY = svgH / rect.height;
      const startClientX = event.clientX;
      const startClientY = event.clientY;
      const startX = layout.x;
      const startY = layout.y;
      const maxX = Math.max(8, svgW - layout.width - 8);
      const maxY = Math.max(8, svgH - layout.height - 8);
      g.classList.add("is-dragging");
      const onMove = (moveEvent) => {
        const nextX = Math.max(
          8,
          Math.min(maxX, Math.round(startX + (moveEvent.clientX - startClientX) * scaleX)),
        );
        const nextY = Math.max(
          8,
          Math.min(maxY, Math.round(startY + (moveEvent.clientY - startClientY) * scaleY)),
        );
        this.svgLegendPos = { x: nextX, y: nextY };
        g.setAttribute("transform", `translate(${nextX}, ${nextY})`);
      };
      const onUp = () => {
        g.classList.remove("is-dragging");
        window.removeEventListener("mousemove", onMove);
        window.removeEventListener("mouseup", onUp);
      };
      window.addEventListener("mousemove", onMove);
      window.addEventListener("mouseup", onUp);
    });
  },
  _getNodePosition(nodeId) {
    if (this.nodePositionOverrides[nodeId]) {
      return this.nodePositionOverrides[nodeId];
    }
    if (!this.currentLayout?.positions) {
      return null;
    }
    return this.currentLayout.positions.get(nodeId) || null;
  },
  applyOverlapRelief(nodes, edges, positions) {
    if (!this.overlapRelief || nodes.length <= 2) {
      return positions;
    }
    const simNodes = nodes
      .map((node) => {
        const point = positions.get(node.id);
        if (!point) {
          return null;
        }
        return {
          id: node.id,
          x: point[0],
          y: point[1],
          baseX: point[0],
          baseY: point[1],
          radius:
            nodeRadius(node, this.scaleNodeSize) *
            this.nodeScale *
            this._autoNodeScale,
        };
      })
      .filter(Boolean);
    const simNodeById = new Map(simNodes.map((node) => [node.id, node]));
    const simLinks = edges
      .filter((edge) => simNodeById.has(edge.source) && simNodeById.has(edge.target))
      .map((edge) => ({ source: edge.source, target: edge.target, weight: edge.weight }));

    const simulation = d3
      .forceSimulation(simNodes)
      .force(
        "x",
        d3
          .forceX((node) => node.baseX)
          .strength(0.18),
      )
      .force(
        "y",
        d3
          .forceY((node) => node.baseY)
          .strength(0.18),
      )
      .force(
        "link",
        d3
          .forceLink(simLinks)
          .id((node) => node.id)
          .distance(
            (edge) => edgeLength(edge.weight, this.edgeLengthMode, this.edgeLengthScale) * 0.6,
          )
          .strength(0.08),
      )
      .force(
        "collide",
        d3.forceCollide((node) => node.radius + 8).iterations(2),
      )
      .stop();

    const tickCount = Math.min(120, Math.max(30, nodes.length));
    for (let index = 0; index < tickCount; index += 1) {
      simulation.tick();
    }
    simulation.stop();

    const relaxed = new Map(positions);
    simNodes.forEach((node) => {
      if (!(node.id in this.nodePositionOverrides)) {
        relaxed.set(node.id, [node.x, node.y]);
      }
    });
    return relaxed;
  },
  computePositions(
    nodes,
    edges,
    layoutMode,
    rootId,
    cacheSlot = "default",
    cacheExtraKey = "",
  ) {
    const baseKey = [
      layoutMode,
      rootId ?? "",
      this.manualRootId ?? "",
      this.longBranchMode,
      this.longBranchThreshold,
      this.edgeLengthMode,
      this.edgeLengthScale,
      this.scaleNodeSize ? 1 : 0,
      this.nodeScale,
      this._autoNodeScale,
      this.overlapRelief ? 1 : 0,
    ].join("|");
    if (!this._baseLayoutCache) {
      this._baseLayoutCache = {};
    }
    const cached = this._baseLayoutCache[cacheSlot];
    let baseEntry = null;
    if (cached && cached.baseKey === baseKey) {
      const sameGraph = cacheExtraKey
        ? cached.extraKey === cacheExtraKey &&
          cached.nNodes === nodes.length &&
          cached.nEdges === edges.length
        : cached.nodesRef === nodes && cached.edgesRef === edges;
      if (sameGraph) {
        baseEntry = cached;
        this._edgeUnitFor = cached.edgeUnitFor;
        this._edgeUnitPx = cached.edgeUnitPx;
      }
    }
    if (!baseEntry) {
      const result = this._computeBasePositions(nodes, edges, layoutMode, rootId);
      baseEntry = {
        baseKey,
        extraKey: cacheExtraKey,
        nodesRef: nodes,
        edgesRef: edges,
        nNodes: nodes.length,
        nEdges: edges.length,
        result,
        edgeUnitFor: this._edgeUnitFor,
        edgeUnitPx: this._edgeUnitPx,
      };
      this._baseLayoutCache[cacheSlot] = baseEntry;
    }

    const overrides = this.nodePositionOverrides || {};
    const overrideEntries = Object.entries(overrides);
    if (!overrideEntries.length) {
      return baseEntry.result;
    }
    const positions = new Map(baseEntry.result.positions);
    for (const [nodeId, point] of overrideEntries) {
      const numId = Number(nodeId);
      if (positions.has(numId)) {
        positions.set(numId, point);
      }
    }
    return {
      ...baseEntry.result,
      positions:
        layoutMode === "radial" && this.overlapRelief
          ? this.applyOverlapRelief(nodes, edges, positions)
          : positions,
    };
  },
  _computeBasePositions(nodes, edges, layoutMode, rootId) {
    const nodeById = new Map(nodes.map((node) => [node.id, node]));
    const adjacency = new Map(nodes.map((node) => [node.id, []]));
    for (const edge of edges) {
      adjacency.get(edge.source)?.push({ id: edge.target, weight: edge.weight });
      adjacency.get(edge.target)?.push({ id: edge.source, weight: edge.weight });
    }

    const fallbackRoot = [...nodes].sort((left, right) => {
      const leftCount = Number(left.member_count || 1);
      const rightCount = Number(right.member_count || 1);
      if (rightCount !== leftCount) {
        return rightCount - leftCount;
      }
      return String(left.label).localeCompare(String(right.label));
    })[0]?.id;
    const requestedRoot = nodeById.has(this.manualRootId) ? this.manualRootId : rootId;
    const effectiveRoot = nodeById.has(requestedRoot) ? requestedRoot : fallbackRoot;

    const parent = new Map();
    const depth = new Map();
    const hop = new Map();
    const componentByNode = new Map();
    const children = new Map(nodes.map((node) => [node.id, []]));
    const componentRoots = [];
    const sortNeighbors = (left, right) => {
      const leftNode = nodeById.get(left.id);
      const rightNode = nodeById.get(right.id);
      const leftCount = Number(leftNode?.member_count || 1);
      const rightCount = Number(rightNode?.member_count || 1);
      if (rightCount !== leftCount) {
        return rightCount - leftCount;
      }
      if (left.weight !== right.weight) {
        return left.weight - right.weight;
      }
      return String(leftNode?.label || "").localeCompare(String(rightNode?.label || ""));
    };

    // Branch units: one global, monotonic mapping from allele distance to
    // drawn length. When longBranchMode === "shorten", excess weight beyond
    // longBranchThreshold is smoothly compressed so outlier clades pull in.
    const effWeight = (weight) =>
      effectiveBranchWeight(weight, this.longBranchMode, this.longBranchThreshold);
    const maxLink = Math.max(
      1,
      ...edges.map((edge) => effWeight(edge.weight)),
    );
    const unitFor = (weight) =>
      grapetreeGap(effWeight(weight), maxLink, this.edgeLengthMode, 1);
    // Branch-length scale slider: ratios in data units (fitView then
    // normalises the drawing, so this changes branches relative to nodes).
    const layoutScale = Math.max(0.2, Number(this.edgeLengthScale) / 50);
    this._edgeUnitFor = unitFor;

    const nodeRadiusById = new Map(
      nodes.map((node) => [
        node.id,
        nodeRadius(node, this.scaleNodeSize) *
          this.nodeScale *
          this._autoNodeScale,
      ]),
    );

    const linkWeightByChild = new Map();
    const visit = (startId, componentIndex) => {
      componentRoots.push(startId);
      const queue = [startId];
      parent.set(startId, -1);
      depth.set(startId, 0);
      hop.set(startId, 0);
      componentByNode.set(startId, componentIndex);
      while (queue.length) {
        const current = queue.shift();
        const neighbors = [...(adjacency.get(current) || [])].sort(sortNeighbors);
        for (const next of neighbors) {
          if (parent.has(next.id)) {
            continue;
          }
          parent.set(next.id, current);
          linkWeightByChild.set(next.id, Number(next.weight) || 0);
          depth.set(
            next.id,
            (depth.get(current) || 0) + unitFor(next.weight),
          );
          hop.set(next.id, (hop.get(current) || 0) + 1);
          componentByNode.set(next.id, componentIndex);
          children.get(current)?.push(next.id);
          queue.push(next.id);
        }
      }
    };

    if (effectiveRoot !== undefined) {
      visit(effectiveRoot, 0);
    }
    let componentIndex = componentRoots.length;
    for (const node of nodes) {
      if (!parent.has(node.id)) {
        visit(node.id, componentIndex);
        componentIndex += 1;
      }
    }

    const buildHierarchyNode = (rootItemId) => {
      const root = {
        id: rootItemId,
        label: nodeById.get(rootItemId)?.label || String(rootItemId),
        nodeRef: nodeById.get(rootItemId),
        children: [],
      };
      const pending = [root];
      while (pending.length > 0) {
        const current = pending.pop();
        for (const childId of children.get(current.id) || []) {
          const child = {
            id: childId,
            label: nodeById.get(childId)?.label || String(childId),
            nodeRef: nodeById.get(childId),
            children: [],
          };
          current.children.push(child);
          pending.push(child);
        }
      }
      return root;
    };

    const syntheticRoot = {
      id: "__root__",
      label: "__root__",
      children: componentRoots.map((nodeId) => buildHierarchyNode(nodeId)),
    };

    const hierarchy = d3.hierarchy(syntheticRoot);
    const separation = (left, right) => {
      const leftCount = Number(left.data.nodeRef?.member_count || 1);
      const rightCount = Number(right.data.nodeRef?.member_count || 1);
      const base = left.parent === right.parent ? 1 : 1.35;
      return base + Math.max(leftCount, rightCount) * 0.03;
    };

    const positions = new Map();
    if (layoutMode === "tree") {
      // Compact adaptive row pitch keeps medium trees readable near 1.0x
      // zoom instead of forcing fitView() down to microscopic text.
      const rowPitch = Math.max(24, Math.min(34, 720 / Math.max(nodes.length, 10)));
      d3.tree().nodeSize([rowPitch, 1]).separation(separation)(hierarchy);
      const descendants = hierarchy.descendants().filter((node) => node.data.id !== "__root__");
      const maxWeightedDepth = Math.max(
        ...descendants.map((node) => depth.get(node.data.id) || 0),
        1,
      );
      const rowYs = descendants.map((node) => node.x);
      const rowSpan = Math.max(...rowYs, 0) - Math.min(...rowYs, 0);
      const maxTreeWidth =
        Math.max(420, Math.min(920, Math.max(rowSpan * 0.92, 480))) * layoutScale;
      const unitPx = maxTreeWidth / maxWeightedDepth;
      // Guarantee even zero-weight duplicate leaves get a tiny readable stub
      // past their parent's circle radius.
      const treeX = new Map();
      const queueX = [...componentRoots];
      for (const rootItemId of componentRoots) {
        treeX.set(rootItemId, 0);
      }
      while (queueX.length > 0) {
        const currentId = queueX.shift();
        const curX = treeX.get(currentId) || 0;
        const parentR = nodeRadiusById.get(currentId) || 10;
        for (const childId of children.get(currentId) || []) {
          const w = linkWeightByChild.get(childId) || 0;
          const childR = nodeRadiusById.get(childId) || 8;
          const stepPx = w > 0
            ? Math.max(parentR + childR + 10, unitFor(w) * unitPx)
            : parentR + childR + 10;
          treeX.set(childId, curX + stepPx);
          queueX.push(childId);
        }
      }
      this._edgeUnitPx = unitPx;
      const minX = Math.min(...rowYs, 0);
      descendants.forEach((node) => {
        positions.set(node.data.id, [
          treeX.get(node.data.id) || 0,
          node.x - minX + 48,
        ]);
      });
      return {
        positions,
        rootId: effectiveRoot,
        parent,
        depth,
        children,
        componentByNode,
        componentCount: componentRoots.length,
      };
    }

    if (layoutMode === "grapetree") {
      // Strictly planar convex-cone GrapeTree layout (zero crossings
      // guaranteed for all spanning trees and forests, O(N) runtime).
      const gapScale = Math.max(0.2, Number(this.edgeLengthScale) / 50);
      const gapOf = (weight) => unitFor(weight) * gapScale;
      const graphPositions = computeGrapeTreePositions({
        componentRoots,
        children,
        linkWeightByChild,
        gapOf,
        nodeRadiusById,
      });

      this._edgeUnitFor = gapOf;
      this._edgeUnitPx = 1;
      return {
        positions: graphPositions,
        rootId: effectiveRoot,
        parent,
        depth,
        children,
        componentByNode,
        componentCount: componentRoots.length,
      };
    }

    // Radial layout derived from the tidy tree:
    // 1) Fix 2π wrap-around ray collision by adding a full leaf step to spanX.
    // 2) Enforce per-hop minimum radial clearance (parentR + childR + 16)
    //    so 1-allele outbreak bursts form a crisp outer ring around the hub.
    const radialRowPitch = 44;
    d3.tree().nodeSize([radialRowPitch, 1]).separation(separation)(hierarchy);
    const radialDescendants = hierarchy
      .descendants()
      .filter((node) => node.data.id !== "__root__");
    const radialMaxDepth = Math.max(
      ...radialDescendants.map((node) => depth.get(node.data.id) || 0),
      1,
    );
    const radialComponentCount = componentRoots.length;
    const radialUnitPx =
      (LAYOUT_MAX_RADIUS * layoutScale) / radialMaxDepth;
    this._edgeUnitPx = radialUnitPx;

    const radialNodeRadius = new Map();
    const radQueue = [...componentRoots];
    for (const rootItemId of componentRoots) {
      radialNodeRadius.set(rootItemId, 0);
    }
    while (radQueue.length > 0) {
      const currentId = radQueue.shift();
      const curRad = radialNodeRadius.get(currentId) || 0;
      const parentR = nodeRadiusById.get(currentId) || 10;
      const kidsOfCurrent = children.get(currentId) || [];
      const hubSpreadFloor =
        curRad === 0 && kidsOfCurrent.length >= 6
          ? Math.min(115, 22 + kidsOfCurrent.length * 6.5)
          : 0;
      for (const childId of kidsOfCurrent) {
        const w = linkWeightByChild.get(childId) || 0;
        const childR = nodeRadiusById.get(childId) || 8;
        const proportionalStep = unitFor(w) * radialUnitPx;
        const minClearStep = Math.max(parentR + childR + 18, hubSpreadFloor);
        radialNodeRadius.set(childId, curRad + Math.max(proportionalStep, minClearStep));
        radQueue.push(childId);
      }
    }
    const maxComputedRadial = Math.max(
      LAYOUT_MAX_RADIUS * layoutScale,
      ...radialNodeRadius.values(),
    );
    const radialComponentSpacing = maxComputedRadial * 2.3 + 120;
    const radialOffset = (compIndex) =>
      radialComponentCount > 1
        ? (compIndex - (radialComponentCount - 1) / 2) *
          radialComponentSpacing
        : 0;
    const radialXs = radialDescendants.map((node) => node.x);
    const radialMinX = Math.min(...radialXs);
    const radialMaxX = Math.max(...radialXs);
    const radialLeaves = radialDescendants.filter((node) => !node.children?.length);
    const leafStep =
      radialLeaves.length > 1
        ? Math.max(radialRowPitch * 0.75, (radialMaxX - radialMinX) / (radialLeaves.length - 1))
        : radialRowPitch;
    // Add a full leaf step so the last subtree stays cleanly separated from
    // the first subtree across the 12-o'clock wrap-around angle.
    const radialSpanX = Math.max(1, radialMaxX - radialMinX + leafStep * 1.15);
    const radialPositions = new Map();
    radialDescendants.forEach((node) => {
      const id = node.data.id;
      const angle =
        ((node.x - radialMinX) / radialSpanX) * 2 * Math.PI - Math.PI / 2;
      const radius = radialNodeRadius.get(id) || 0;
      const component = componentByNode.get(id) || 0;
      radialPositions.set(id, [
        LAYOUT_CENTER_X + radialOffset(component) + radius * Math.cos(angle),
        LAYOUT_CENTER_Y + radius * Math.sin(angle),
      ]);
    });
    const componentByNodeRadial = componentByNode;
    const componentCountRadial = componentRoots.length;
    return {
      positions: this.overlapRelief
        ? this.applyOverlapRelief(nodes, edges, radialPositions)
        : radialPositions,
      rootId: effectiveRoot,
      parent,
      depth,
      children,
      radialComponentSpacing,
      componentByNode: componentByNodeRadial,
      componentCount: componentCountRadial,
    };
  },
  filterRenderedGraph(nodes, edges, layoutData) {
    if (!this.inspectedItem?.nodeId || this.viewFilterMode === "all") {
      return { nodes, edges };
    }
    if (this.viewFilterMode === "component") {
      const componentId = layoutData.componentByNode.get(this.inspectedItem.nodeId);
      const visibleNodeIds = new Set(
        nodes
          .filter((node) => layoutData.componentByNode.get(node.id) === componentId)
          .map((node) => node.id),
      );
      return {
        nodes: nodes.filter((node) => visibleNodeIds.has(node.id)),
        edges: edges.filter(
          (edge) => visibleNodeIds.has(edge.source) && visibleNodeIds.has(edge.target),
        ),
      };
    }
    if (this.viewFilterMode === "path") {
      const visibleNodeIds = highlightedPathNodes(this.inspectedItem.nodeId, layoutData.parent);
      const visibleEdgeKeys = highlightedPathEdges(
        this.inspectedItem.nodeId,
        layoutData.parent,
        edgeKey,
      );
      return {
        nodes: nodes.filter((node) => visibleNodeIds.has(node.id)),
        edges: edges.filter((edge) => visibleEdgeKeys.has(edge.edgeKey)),
      };
    }
    return { nodes, edges };
  },
  refreshInspectionSummary(layoutData) {
    const lines = [];
    lines.push(this.t("inspector.lineRootId", { value: layoutData.rootId ?? "-" }));
    lines.push(this.t("inspector.lineComponents", { value: layoutData.componentCount }));
    lines.push(this.t("inspector.lineViewFilter", { value: this.viewFilterMode }));
    lines.push(this.t("inspector.lineLayoutMode", { value: this.layoutMode }));
    if (this.manualRootId !== null) {
      lines.push(this.t("inspector.lineManualRoot", { value: this.manualRootId }));
    }
    if (Object.keys(this.nodePositionOverrides).length > 0) {
      lines.push(
        this.t("inspector.lineDraggedNodes", {
          value: Object.keys(this.nodePositionOverrides).length,
        }),
      );
    }
    this.inspectedItem = {
      kind: "layout",
      title: this.t("inspector.layoutDiagnosticsTitle"),
      lines,
    };
  },
};
