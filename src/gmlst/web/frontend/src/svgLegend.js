/**
 * Pure layout & SVG rendering for the in-graph MST legend.
 *
 * Renders a crisp, publication-ready `<g class="svg-legend">` directly inside
 * the MST `<svg>` using resolved colors (no CSS `var(...)` dependencies) so
 * both interactive viewing and static SVG/PNG exports include the metadata
 * color (and optional shape) legend.
 */

import { nodeShapePath } from "./visualLayout.js";

const SVG_NS = "http://www.w3.org/2000/svg";
const DEFAULT_MAX_COLOR_ITEMS = 20;
const DEFAULT_MAX_SHAPE_ITEMS = 10;
const MAX_LABEL_CHARS = 26;
const PAD_X = 12;
const PAD_Y = 10;
const TITLE_H = 18;
const ROW_H = 19;
const SECTION_GAP = 10;
const SWATCH_W = 18;
const COUNT_GAP = 10;
const MARGIN = 20;

/**
 * Estimate pixel width of *text* at *fontSize*, accounting for wider CJK glyphs.
 *
 * @param {string} text
 * @param {number} fontSize
 * @returns {number}
 */
export function estimateLegendTextWidth(text, fontSize = 11) {
  const str = String(text || "");
  let cjk = 0;
  for (let i = 0; i < str.length; i += 1) {
    const code = str.charCodeAt(i);
    if (code >= 0x2e80 && code <= 0x9fff) {
      cjk += 1;
    }
  }
  const latin = str.length - cjk;
  return cjk * fontSize * 1.02 + latin * fontSize * 0.62;
}

/**
 * Truncate overly long category labels cleanly for compact legend display.
 *
 * @param {string} text
 * @param {number} maxChars
 * @returns {string}
 */
export function truncateLegendLabel(text, maxChars = MAX_LABEL_CHARS) {
  const str = String(text || "");
  if (str.length <= maxChars) return str;
  return `${str.slice(0, Math.max(1, maxChars - 1))}…`;
}

/**
 * Format count string for a legend row (extract total from "visible/total" or raw count).
 *
 * @param {string|number} rawCount
 * @param {boolean} isHidden
 * @returns {string}
 */
function formatRowCount(rawCount, isHidden) {
  const s = String(rawCount ?? "").trim();
  if (!s) return "";
  if (s.includes("/")) {
    const [vis, tot] = s.split("/");
    return isHidden ? `0/${tot}` : tot;
  }
  return s;
}

/**
 * Compute pure geometric layout for the in-graph SVG legend card.
 *
 * Returns `null` when neither color nor shape sections have any items.
 *
 * @param {object} params
 * @returns {object | null}
 */
export function computeSvgLegendLayout({
  colorBy = "",
  colorTitle = "",
  legendItems = [],
  hiddenLegendValues = {},
  shapeBy = "",
  shapeItems = [],
  svgWidth = 1400,
  svgHeight = 900,
  position = null,
  maxColorItems = DEFAULT_MAX_COLOR_ITEMS,
  maxShapeItems = DEFAULT_MAX_SHAPE_ITEMS,
  moreLabelFn = (count) => `+${count} more`,
}) {
  const hasColor = Boolean(colorBy) && Array.isArray(legendItems) && legendItems.length > 0;
  const hasShape = Boolean(shapeBy) && Array.isArray(shapeItems) && shapeItems.length > 0;
  if (!hasColor && !hasShape) {
    return null;
  }

  const sections = [];
  let maxContentW = 120;

  if (hasColor) {
    const title = truncateLegendLabel(colorTitle || colorBy, MAX_LABEL_CHARS);
    maxContentW = Math.max(maxContentW, estimateLegendTextWidth(title, 12) + 8);
    const visibleSlice = legendItems.slice(0, maxColorItems);
    const overflow = Math.max(0, legendItems.length - visibleSlice.length);
    const rows = visibleSlice.map((item) => {
      const dimmed = Boolean(hiddenLegendValues?.[item.value]);
      const label = truncateLegendLabel(item.value);
      const count = formatRowCount(item.count, dimmed);
      const rowW =
        SWATCH_W +
        estimateLegendTextWidth(label, 11) +
        (count ? COUNT_GAP + estimateLegendTextWidth(count, 10) : 0);
      maxContentW = Math.max(maxContentW, rowW);
      return {
        kind: "color",
        value: item.value,
        label,
        color: item.color || "#2563eb",
        count,
        dimmed,
      };
    });
    const moreText = overflow > 0 ? String(moreLabelFn(overflow)) : "";
    if (moreText) {
      maxContentW = Math.max(maxContentW, estimateLegendTextWidth(moreText, 10.5) + 4);
    }
    sections.push({ kind: "color", title, rows, moreText });
  }

  if (hasShape) {
    const title = truncateLegendLabel(shapeBy, MAX_LABEL_CHARS);
    maxContentW = Math.max(maxContentW, estimateLegendTextWidth(title, 12) + 8);
    const visibleSlice = shapeItems.slice(0, maxShapeItems);
    const overflow = Math.max(0, shapeItems.length - visibleSlice.length);
    const rows = visibleSlice.map((item) => {
      const label = truncateLegendLabel(item.value);
      const count = item.count != null ? String(item.count) : "";
      const rowW =
        SWATCH_W +
        estimateLegendTextWidth(label, 11) +
        (count ? COUNT_GAP + estimateLegendTextWidth(count, 10) : 0);
      maxContentW = Math.max(maxContentW, rowW);
      return {
        kind: "shape",
        value: item.value,
        label,
        shapeIndex: Number(item.shapeIndex) || 0,
        count,
        dimmed: false,
      };
    });
    const moreText = overflow > 0 ? String(moreLabelFn(overflow)) : "";
    if (moreText) {
      maxContentW = Math.max(maxContentW, estimateLegendTextWidth(moreText, 10.5) + 4);
    }
    sections.push({ kind: "shape", title, rows, moreText });
  }

  const width = Math.min(300, Math.max(144, Math.ceil(maxContentW + PAD_X * 2)));
  let cursorY = PAD_Y;
  const laidOutSections = sections.map((sec, sIdx) => {
    const dividerY = sIdx > 0 ? cursorY - SECTION_GAP / 2 : null;
    const titleY = cursorY + 12;
    cursorY += TITLE_H + 4;
    const laidOutRows = sec.rows.map((row) => {
      const centerY = cursorY + ROW_H / 2;
      cursorY += ROW_H;
      return { ...row, centerY };
    });
    let moreY = null;
    if (sec.moreText) {
      moreY = cursorY + 11;
      cursorY += 16;
    }
    if (sIdx < sections.length - 1) {
      cursorY += SECTION_GAP;
    }
    return {
      ...sec,
      dividerY,
      titleY,
      rows: laidOutRows,
      moreY,
    };
  });
  const height = Math.ceil(cursorY + PAD_Y);

  const safeW = Number(svgWidth) || 1400;
  const safeH = Number(svgHeight) || 900;
  const defaultX = Math.max(8, safeW - width - MARGIN);
  const defaultY = MARGIN;
  const rawX = position && Number.isFinite(Number(position.x)) ? Number(position.x) : defaultX;
  const rawY = position && Number.isFinite(Number(position.y)) ? Number(position.y) : defaultY;
  const x = Math.max(8, Math.min(Math.max(8, safeW - width - 8), Math.round(rawX)));
  const y = Math.max(8, Math.min(Math.max(8, safeH - height - 8), Math.round(rawY)));

  return {
    x,
    y,
    width,
    height,
    padX: PAD_X,
    sections: laidOutSections,
  };
}

/**
 * Render the legend `<g class="svg-legend">` element into *svg*.
 *
 * Uses explicit fill/stroke/font attributes (never CSS variables) so exported
 * SVGs and PNGs render identically in external tools.
 *
 * @param {SVGSVGElement} svg
 * @param {object} layout - output from `computeSvgLegendLayout`
 * @param {object} options
 * @returns {SVGGElement}
 */
export function appendSvgLegendElement(svg, layout, { theme, dragHint = "" }) {
  const doc = svg.ownerDocument || document;
  const createEl = (tag) => doc.createElementNS(SVG_NS, tag);

  const g = createEl("g");
  g.setAttribute("class", "svg-legend");
  g.setAttribute("transform", `translate(${layout.x}, ${layout.y})`);

  if (dragHint) {
    const titleEl = createEl("title");
    titleEl.textContent = dragHint;
    g.appendChild(titleEl);
  }

  const bg = createEl("rect");
  bg.setAttribute("x", "0");
  bg.setAttribute("y", "0");
  bg.setAttribute("width", String(layout.width));
  bg.setAttribute("height", String(layout.height));
  bg.setAttribute("rx", "8");
  bg.setAttribute("fill", theme.scaleBg || "rgba(255, 255, 255, 0.92)");
  bg.setAttribute("stroke", theme.scaleStroke || "rgba(203, 213, 225, 0.8)");
  bg.setAttribute("stroke-width", "1");
  g.appendChild(bg);

  const fontFamily = '"IBM Plex Sans", -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif';
  const countX = layout.width - layout.padX;
  const swatchX = layout.padX + 5;
  const textX = layout.padX + SWATCH_W;

  for (const sec of layout.sections) {
    if (sec.dividerY !== null) {
      const divider = createEl("line");
      divider.setAttribute("x1", String(layout.padX));
      divider.setAttribute("x2", String(layout.width - layout.padX));
      divider.setAttribute("y1", String(sec.dividerY));
      divider.setAttribute("y2", String(sec.dividerY));
      divider.setAttribute("stroke", theme.scaleStroke || "rgba(203, 213, 225, 0.7)");
      divider.setAttribute("stroke-width", "0.8");
      g.appendChild(divider);
    }

    const heading = createEl("text");
    heading.setAttribute("x", String(layout.padX));
    heading.setAttribute("y", String(sec.titleY));
    heading.setAttribute("font-size", "12");
    heading.setAttribute("font-weight", "600");
    heading.setAttribute("font-family", fontFamily);
    heading.setAttribute("fill", theme.labelTextStrong || "#0f172a");
    heading.textContent = sec.title;
    g.appendChild(heading);

    for (const row of sec.rows) {
      const rowG = createEl("g");
      rowG.setAttribute("class", "svg-legend-row");
      if (row.dimmed) {
        rowG.setAttribute("opacity", "0.38");
      }

      if (row.kind === "color") {
        const swatch = createEl("circle");
        swatch.setAttribute("cx", String(swatchX));
        swatch.setAttribute("cy", String(row.centerY));
        swatch.setAttribute("r", "5");
        swatch.setAttribute("fill", row.color);
        swatch.setAttribute("stroke", theme.nodeStroke || "#ffffff");
        swatch.setAttribute("stroke-width", "1");
        rowG.appendChild(swatch);
      } else {
        const shapeG = createEl("g");
        shapeG.setAttribute("transform", `translate(${swatchX}, ${row.centerY})`);
        const shape = createEl("path");
        shape.setAttribute("d", nodeShapePath(row.shapeIndex, 5));
        shape.setAttribute("fill", theme.edgeLabel || "#475569");
        shape.setAttribute("stroke", theme.nodeStroke || "#ffffff");
        shape.setAttribute("stroke-width", "0.8");
        shapeG.appendChild(shape);
        rowG.appendChild(shapeG);
      }

      const labelEl = createEl("text");
      labelEl.setAttribute("x", String(textX));
      labelEl.setAttribute("y", String(row.centerY + 3.8));
      labelEl.setAttribute("font-size", "11");
      labelEl.setAttribute("font-family", fontFamily);
      labelEl.setAttribute("fill", theme.labelText || "#1f2937");
      labelEl.textContent = row.label;
      rowG.appendChild(labelEl);

      if (row.count) {
        const countEl = createEl("text");
        countEl.setAttribute("x", String(countX));
        countEl.setAttribute("y", String(row.centerY + 3.5));
        countEl.setAttribute("text-anchor", "end");
        countEl.setAttribute("font-size", "10");
        countEl.setAttribute("font-family", fontFamily);
        countEl.setAttribute("fill", theme.edgeLabel || "#475569");
        countEl.textContent = row.count;
        rowG.appendChild(countEl);
      }

      g.appendChild(rowG);
    }

    if (sec.moreText && sec.moreY !== null) {
      const moreEl = createEl("text");
      moreEl.setAttribute("x", String(layout.padX));
      moreEl.setAttribute("y", String(sec.moreY));
      moreEl.setAttribute("font-size", "10.5");
      moreEl.setAttribute("font-style", "italic");
      moreEl.setAttribute("font-family", fontFamily);
      moreEl.setAttribute("fill", theme.edgeLabel || "#475569");
      moreEl.textContent = sec.moreText;
      g.appendChild(moreEl);
    }
  }

  svg.appendChild(g);
  return g;
}
