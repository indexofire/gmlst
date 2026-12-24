import test from "node:test";
import assert from "node:assert/strict";

import {
  appendSvgLegendElement,
  computeSvgLegendLayout,
  estimateLegendTextWidth,
  truncateLegendLabel,
} from "./svgLegend.js";

function makeFakeSvgNode(tag) {
  const attrs = new Map();
  const children = [];
  return {
    tagName: tag,
    attributes: attrs,
    children,
    textContent: "",
    setAttribute(k, v) {
      attrs.set(k, String(v));
    },
    getAttribute(k) {
      return attrs.has(k) ? attrs.get(k) : null;
    },
    appendChild(child) {
      children.push(child);
      return child;
    },
    querySelectorAll(selector) {
      const results = [];
      const cls = selector.startsWith(".") ? selector.slice(1) : null;
      const walk = (node) => {
        for (const c of node.children) {
          if (cls) {
            const cAttr = c.getAttribute("class") || "";
            if (cAttr.split(/\s+/).includes(cls)) results.push(c);
          } else if (c.tagName === selector) {
            results.push(c);
          }
          walk(c);
        }
      };
      walk(this);
      return results;
    },
  };
}

function makeFakeSvgRoot() {
  const doc = {
    createElementNS(_ns, tag) {
      return makeFakeSvgNode(tag);
    },
  };
  const root = makeFakeSvgNode("svg");
  root.ownerDocument = doc;
  return root;
}

test("estimateLegendTextWidth accounts for wider CJK characters", () => {
  const latinW = estimateLegendTextWidth("ABCD", 11);
  const cjkW = estimateLegendTextWidth("北京上海", 11);
  assert.ok(cjkW > latinW);
});

test("truncateLegendLabel preserves short strings and adds ellipsis to long ones", () => {
  assert.equal(truncateLegendLabel("China", 10), "China");
  const truncated = truncateLegendLabel("A very long epidemiological metadata label", 12);
  assert.equal(truncated.length, 12);
  assert.ok(truncated.endsWith("…"));
});

test("computeSvgLegendLayout returns null when no color or shape items exist", () => {
  assert.equal(computeSvgLegendLayout({}), null);
  assert.equal(
    computeSvgLegendLayout({ colorBy: "region", legendItems: [] }),
    null,
  );
  assert.equal(
    computeSvgLegendLayout({ colorBy: "", legendItems: [{ value: "A", color: "#f00", count: "2" }] }),
    null,
  );
});

test("computeSvgLegendLayout computes default top-right placement, dimmed rows, and overflow summary", () => {
  const items = Array.from({ length: 24 }, (_, idx) => ({
    value: `Cat-${idx + 1}`,
    color: "#2563eb",
    count: `${idx + 1}/${idx + 1}`,
  }));
  const layout = computeSvgLegendLayout({
    colorBy: "Country",
    colorTitle: "Country",
    legendItems: items,
    hiddenLegendValues: { "Cat-2": true },
    svgWidth: 1400,
    svgHeight: 900,
    maxColorItems: 20,
    moreLabelFn: (count) => `+${count} more`,
  });

  assert.ok(layout);
  assert.equal(layout.sections.length, 1);
  assert.equal(layout.sections[0].title, "Country");
  assert.equal(layout.sections[0].rows.length, 20);
  assert.equal(layout.sections[0].rows[0].dimmed, false);
  assert.equal(layout.sections[0].rows[0].count, "1");
  assert.equal(layout.sections[0].rows[1].dimmed, true);
  assert.equal(layout.sections[0].rows[1].count, "0/2");
  assert.equal(layout.sections[0].moreText, "+4 more");
  // Anchored top-right within the 1400x900 SVG viewport
  assert.equal(layout.y, 20);
  assert.equal(layout.x, 1400 - layout.width - 20);
});

test("computeSvgLegendLayout includes optional shape section and clamps custom dragged positions", () => {
  const layout = computeSvgLegendLayout({
    colorBy: "ST",
    colorTitle: "ST",
    legendItems: [
      { value: "ST11", color: "#1b9e77", count: "5" },
      { value: "ST19", color: "#d95f02", count: "3" },
    ],
    shapeBy: "Source",
    shapeItems: [
      { value: "Human", count: 6, shapeIndex: 0 },
      { value: "Food", count: 2, shapeIndex: 1 },
    ],
    svgWidth: 1400,
    svgHeight: 900,
    position: { x: 99999, y: -50 },
  });

  assert.ok(layout);
  assert.equal(layout.sections.length, 2);
  assert.equal(layout.sections[0].kind, "color");
  assert.equal(layout.sections[0].dividerY, null);
  assert.equal(layout.sections[1].kind, "shape");
  assert.ok(layout.sections[1].dividerY > 0);
  // Clamped inside [8, svgW - width - 8] and [8, svgH - height - 8]
  assert.equal(layout.x, 1400 - layout.width - 8);
  assert.equal(layout.y, 8);
});

test("appendSvgLegendElement renders standalone SVG elements with resolved colors and no CSS var()", () => {
  const svg = makeFakeSvgRoot();
  const layout = computeSvgLegendLayout({
    colorBy: "Host",
    colorTitle: "Host",
    legendItems: [
      { value: "Human", color: "#e11d48", count: "4/4" },
      { value: "Poultry", color: "#2563eb", count: "2/2" },
    ],
    hiddenLegendValues: { Poultry: true },
    shapeBy: "Year",
    shapeItems: [{ value: "2025", count: 6, shapeIndex: 2 }],
    svgWidth: 1400,
    svgHeight: 900,
  });

  const g = appendSvgLegendElement(svg, layout, {
    theme: {
      scaleBg: "rgba(255, 255, 255, 0.92)",
      scaleStroke: "rgba(203, 213, 225, 0.8)",
      labelTextStrong: "#0f172a",
      labelText: "#1f2937",
      edgeLabel: "#475569",
      nodeStroke: "#ffffff",
    },
    dragHint: "Drag to reposition",
  });

  assert.equal(svg.children.length, 1);
  assert.equal(g.getAttribute("class"), "svg-legend");
  assert.equal(g.getAttribute("transform"), `translate(${layout.x}, ${layout.y})`);

  const titles = g.querySelectorAll("title");
  assert.equal(titles.length, 1);
  assert.equal(titles[0].textContent, "Drag to reposition");

  const circles = g.querySelectorAll("circle");
  assert.equal(circles.length, 2);
  assert.equal(circles[0].getAttribute("fill"), "#e11d48");
  assert.equal(circles[1].getAttribute("fill"), "#2563eb");

  const paths = g.querySelectorAll("path");
  assert.equal(paths.length, 1);
  assert.ok(paths[0].getAttribute("d").length > 0);

  const rows = g.querySelectorAll(".svg-legend-row");
  assert.equal(rows.length, 3);
  assert.equal(rows[0].getAttribute("opacity"), null);
  assert.equal(rows[1].getAttribute("opacity"), "0.38");

  // Ensure no CSS var(...) leaks into any rendered attribute so static SVG/PNG export is self-contained.
  const checkNoCssVar = (node) => {
    for (const [k, v] of node.attributes.entries()) {
      assert.equal(
        v.includes("var("),
        false,
        `Attribute ${k}=${v} on <${node.tagName}> must not contain CSS var()`,
      );
    }
    for (const c of node.children) checkNoCssVar(c);
  };
  checkNoCssVar(g);
});
