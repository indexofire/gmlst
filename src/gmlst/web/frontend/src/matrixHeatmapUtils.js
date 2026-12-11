/**
 * Pure algorithms for Distance Matrix threshold filtering, UPGMA clustering,
 * perceptual distance/allele heatmap color palettes, metadata annotation tracks,
 * and nucleotide alignment block formatting.
 */

const PALETTE_STOPS = {
  outbreak: [
    [13, 148, 136],  // 0.00 teal (identical / clonal)
    [52, 211, 153],  // 0.20 emerald (closely linked)
    [251, 191, 36],  // 0.45 amber (intermediate)
    [249, 115, 22],  // 0.72 orange
    [185, 28, 28],   // 1.00 crimson (distant)
  ],
  blues: [
    [239, 246, 255],
    [191, 219, 254],
    [96, 165, 250],
    [37, 99, 235],
    [30, 58, 138],
  ],
  viridis: [
    [68, 1, 84],
    [59, 82, 139],
    [33, 145, 140],
    [94, 201, 98],
    [253, 231, 37],
  ],
  ylorrd: [
    [255, 255, 204],
    [254, 217, 118],
    [253, 141, 60],
    [227, 26, 28],
    [128, 0, 38],
  ],
  ylgnbu: [
    [247, 252, 240],
    [199, 233, 180],
    [127, 205, 187],
    [44, 127, 184],
    [37, 52, 148],
  ],
  rdylbu: [
    [49, 54, 149],
    [116, 173, 209],
    [255, 255, 191],
    [244, 109, 67],
    [165, 0, 38],
  ],
  plasma: [
    [13, 8, 135],
    [126, 3, 168],
    [204, 71, 120],
    [248, 149, 64],
    [240, 249, 33],
  ],
};

const CATEGORICAL_ALLELE_COLORS = [
  "#e2e8f0", // rank 0 (major/consensus allele — overridden per theme)
  "#2563eb", // rank 1
  "#f59e0b", // rank 2
  "#10b981", // rank 3
  "#ef4444", // rank 4
  "#8b5cf6", // rank 5
  "#06b6d4", // rank 6
  "#ec4899", // rank 7
  "#84cc16", // rank 8
  "#f97316", // rank 9
  "#14b8a6", // rank 10
  "#6366f1", // rank 11
  "#eab308", // rank 12
];

function clamp01(value) {
  if (!Number.isFinite(value)) return 0;
  return Math.max(0, Math.min(1, value));
}

function rgbToHex(r, g, b) {
  const h = (v) => Math.max(0, Math.min(255, Math.round(v))).toString(16).padStart(2, "0");
  return `#${h(r)}${h(g)}${h(b)}`;
}

function relativeLuminance(r, g, b) {
  const lin = (c) => {
    const s = c / 255;
    return s <= 0.03928 ? s / 12.92 : Math.pow((s + 0.055) / 1.055, 2.4);
  };
  return 0.2126 * lin(r) + 0.7152 * lin(g) + 0.0722 * lin(b);
}

export function samplePaletteRgb(paletteName, t) {
  const stops = PALETTE_STOPS[paletteName] || PALETTE_STOPS.blues;
  const x = clamp01(t) * (stops.length - 1);
  const idx = Math.min(stops.length - 2, Math.floor(x));
  const frac = x - idx;
  const a = stops[idx];
  const b = stops[idx + 1];
  return [
    a[0] + (b[0] - a[0]) * frac,
    a[1] + (b[1] - a[1]) * frac,
    a[2] + (b[2] - a[2]) * frac,
  ];
}

export function samplePaletteHex(paletteName, t) {
  const [r, g, b] = samplePaletteRgb(paletteName, t);
  return rgbToHex(r, g, b);
}

export function contrastTextForRgb(r, g, b) {
  return relativeLuminance(r, g, b) > 0.36 ? "#0f172a" : "#f8fafc";
}

export function parseThresholdInput(raw) {
  if (raw === null || raw === undefined) return null;
  const trimmed = String(raw).trim();
  if (!trimmed) return null;
  const num = Number(trimmed);
  if (!Number.isFinite(num) || num < 0) return null;
  return Math.floor(num);
}

export function filterMatrixByThreshold(labels, matrix, threshold) {
  const n = labels.length;
  const parsed = parseThresholdInput(threshold);
  const matchingPairs = [];

  if (parsed === null) {
    for (let i = 0; i < n; i += 1) {
      for (let j = i + 1; j < n; j += 1) {
        matchingPairs.push({
          leftIndex: i,
          rightIndex: j,
          leftLabel: labels[i],
          rightLabel: labels[j],
          distance: Number(matrix[i]?.[j]) || 0,
        });
      }
    }
    matchingPairs.sort(
      (a, b) =>
        a.distance - b.distance ||
        a.leftLabel.localeCompare(b.leftLabel) ||
        a.rightLabel.localeCompare(b.rightLabel),
    );
    return {
      indices: labels.map((_, i) => i),
      labels: [...labels],
      matrix: matrix.map((row) => [...row]),
      matchingPairs,
      retainedCount: n,
      totalCount: n,
      pairCount: matchingPairs.length,
    };
  }

  const qualifying = new Set();
  for (let i = 0; i < n; i += 1) {
    for (let j = i + 1; j < n; j += 1) {
      const dist = Number(matrix[i]?.[j]);
      if (Number.isFinite(dist) && dist <= parsed) {
        qualifying.add(i);
        qualifying.add(j);
        matchingPairs.push({
          leftIndex: i,
          rightIndex: j,
          leftLabel: labels[i],
          rightLabel: labels[j],
          distance: dist,
        });
      }
    }
  }

  matchingPairs.sort(
    (a, b) =>
      a.distance - b.distance ||
      a.leftLabel.localeCompare(b.leftLabel) ||
      a.rightLabel.localeCompare(b.rightLabel),
  );

  const indices = [...qualifying].sort((a, b) => a - b);
  return {
    indices,
    labels: indices.map((idx) => labels[idx]),
    matrix: indices.map((r) => indices.map((c) => matrix[r][c])),
    matchingPairs,
    retainedCount: indices.length,
    totalCount: n,
    pairCount: matchingPairs.length,
  };
}

/**
 * Deterministic average-linkage (UPGMA) leaf ordering with nearest-endpoint
 * orientation so closely related clades form contiguous diagonal blocks.
 */
function upgmaLeafOrder(distMatrix) {
  const n = distMatrix.length;
  if (n <= 2) return Array.from({ length: n }, (_, i) => i);

  const clusters = Array.from({ length: n }, (_, i) => ({
    leaves: [i],
    size: 1,
  }));
  const active = new Set(clusters.map((_, i) => i));
  const dist = Array.from({ length: n }, (_, i) =>
    Float64Array.from({ length: n }, (_, j) => Number(distMatrix[i]?.[j]) || 0),
  );

  while (active.size > 1) {
    const ids = [...active];
    let bestA = ids[0];
    let bestB = ids[1];
    let bestD = Infinity;

    for (let p = 0; p < ids.length; p += 1) {
      const a = ids[p];
      for (let q = p + 1; q < ids.length; q += 1) {
        const b = ids[q];
        const d = dist[a][b];
        if (d < bestD) {
          bestD = d;
          bestA = a;
          bestB = b;
        }
      }
    }

    const ca = clusters[bestA];
    const cb = clusters[bestB];
    const aStart = ca.leaves[0];
    const aEnd = ca.leaves[ca.leaves.length - 1];
    const bStart = cb.leaves[0];
    const bEnd = cb.leaves[cb.leaves.length - 1];

    const orientations = [
      { d: Number(distMatrix[aEnd]?.[bStart]) || 0, revA: false, revB: false },
      { d: Number(distMatrix[aEnd]?.[bEnd]) || 0, revA: false, revB: true },
      { d: Number(distMatrix[aStart]?.[bStart]) || 0, revA: true, revB: false },
      { d: Number(distMatrix[aStart]?.[bEnd]) || 0, revA: true, revB: true },
    ];
    orientations.sort((x, y) => x.d - y.d);
    const chosen = orientations[0];
    const leftLeaves = chosen.revA ? [...ca.leaves].reverse() : ca.leaves;
    const rightLeaves = chosen.revB ? [...cb.leaves].reverse() : cb.leaves;

    const totalSize = ca.size + cb.size;
    for (const k of active) {
      if (k === bestA || k === bestB) continue;
      const mergedDist = (dist[bestA][k] * ca.size + dist[bestB][k] * cb.size) / totalSize;
      dist[bestA][k] = mergedDist;
      dist[k][bestA] = mergedDist;
    }

    ca.leaves = [...leftLeaves, ...rightLeaves];
    ca.size = totalSize;
    active.delete(bestB);
  }

  const [rootId] = [...active];
  return clusters[rootId].leaves;
}

export function orderMatrixIndices(labels, matrix, orderMode = "cluster") {
  const n = labels.length;
  if (n <= 1 || orderMode === "original") {
    return Array.from({ length: n }, (_, i) => i);
  }
  if (orderMode === "alpha") {
    return Array.from({ length: n }, (_, i) => i).sort((a, b) =>
      String(labels[a]).localeCompare(String(labels[b])),
    );
  }
  if (orderMode === "centrality") {
    const means = matrix.map((row, idx) => {
      let sum = 0;
      for (let j = 0; j < n; j += 1) {
        if (j !== idx) sum += Number(row[j]) || 0;
      }
      return sum / Math.max(1, n - 1);
    });
    return Array.from({ length: n }, (_, i) => i).sort(
      (a, b) => means[a] - means[b] || String(labels[a]).localeCompare(String(labels[b])),
    );
  }
  // UPGMA clustering is O(n^2) per step; cap exact clustering at 260 nodes.
  if (n <= 260) {
    return upgmaLeafOrder(matrix);
  }
  return orderMatrixIndices(labels, matrix, "centrality");
}

export function matrixCellVisual(
  distance,
  maxDistance,
  {
    isDiagonal = false,
    threshold = null,
    aboveThresholdMode = "dim",
    palette = "outbreak",
    scaleMode = "sqrt",
    isDark = false,
  } = {},
) {
  if (isDiagonal) {
    return {
      bg: isDark ? "#1e293b" : "#f1f5f9",
      fg: isDark ? "#64748b" : "#94a3b8",
      dimmed: false,
      masked: false,
      withinThreshold: false,
    };
  }

  const parsedThreshold = parseThresholdInput(threshold);
  const val = Math.max(0, Number(distance) || 0);
  const above = parsedThreshold !== null && val > parsedThreshold;

  if (above && aboveThresholdMode === "mask") {
    return {
      bg: isDark ? "#0f172a" : "#f8fafc",
      fg: isDark ? "#475569" : "#cbd5e1",
      dimmed: true,
      masked: true,
      withinThreshold: false,
    };
  }

  const denom = Math.max(1, Number(maxDistance) || 1);
  let t = clamp01(val / denom);
  if (scaleMode === "sqrt") {
    t = Math.sqrt(t);
  }
  const [r, g, b] = samplePaletteRgb(palette, t);
  const bg = rgbToHex(r, g, b);
  const fg = contrastTextForRgb(r, g, b);
  return {
    bg,
    fg,
    dimmed: above,
    masked: false,
    withinThreshold: parsedThreshold !== null && val <= parsedThreshold,
  };
}

export function buildMatrixLegendStops(palette = "outbreak", steps = 6) {
  return Array.from({ length: steps }, (_, i) => {
    const t = i / Math.max(1, steps - 1);
    return samplePaletteHex(palette, t);
  });
}

export function buildSampleAnnotationMap(labels, rows, colorBy, colorMap) {
  const rowByLabel = new Map();
  for (const row of rows || []) {
    if (row.label) rowByLabel.set(row.label, row);
    if (row.sample_id && !rowByLabel.has(row.sample_id)) {
      rowByLabel.set(row.sample_id, row);
    }
  }

  const out = new Map();
  for (const label of labels) {
    const row = rowByLabel.get(label);
    if (!row || !colorBy) {
      out.set(label, { value: "", color: "", segments: [], memberCount: row?.member_count || 1 });
      continue;
    }
    if (colorBy === "cluster_id") {
      const val = String(row.cluster_id ?? "");
      const color = (val && colorMap?.get(val)) || "#94a3b8";
      out.set(label, {
        value: val ? `C${val}` : "",
        color,
        segments: [{ value: val, color, weight: 1 }],
        memberCount: row.member_count || 1,
      });
      continue;
    }
    const rawVal = String(row.meta?.[colorBy] || "").trim();
    const parts = rawVal
      ? rawVal.split(/\s*\|\s*/).map((s) => s.trim()).filter(Boolean)
      : [];
    const segments = parts.map((val) => ({
      value: val,
      color: colorMap?.get(val) || "#94a3b8",
      weight: 1,
    }));
    out.set(label, {
      value: rawVal,
      color: segments[0]?.color || "#94a3b8",
      segments,
      memberCount: row.member_count || 1,
    });
  }
  return out;
}

export function analyzeHeatmapLoci(loci, cells) {
  const rowCount = cells.length;
  return loci.map((locus, colIdx) => {
    const counts = new Map();
    let missingCount = 0;
    let presentCount = 0;

    for (let r = 0; r < rowCount; r += 1) {
      const cell = cells[r]?.[colIdx];
      if (!cell || cell.state === "missing_token" || !cell.value || cell.value === "-") {
        missingCount += 1;
        continue;
      }
      presentCount += 1;
      const key = String(cell.value);
      counts.set(key, (counts.get(key) || 0) + 1);
    }

    const sorted = [...counts.entries()].sort(
      (a, b) => b[1] - a[1] || a[0].localeCompare(b[0]),
    );
    const majorAllele = sorted[0]?.[0] ?? "";
    const majorCount = sorted[0]?.[1] ?? 0;
    const majorFreq = presentCount > 0 ? majorCount / presentCount : 0;
    const alleleRanks = new Map();
    const alleleFreqs = new Map();
    sorted.forEach(([allele, cnt], rank) => {
      alleleRanks.set(allele, rank);
      alleleFreqs.set(allele, presentCount > 0 ? cnt / presentCount : 0);
    });

    let shannon = 0;
    if (presentCount > 0) {
      for (const [, cnt] of sorted) {
        const p = cnt / presentCount;
        shannon -= p * Math.log2(p);
      }
    }

    return {
      locus,
      index: colIdx,
      presentCount,
      missingCount,
      distinctCount: sorted.length,
      polymorphic: sorted.length > 1,
      majorAllele,
      majorFreq,
      shannon,
      alleleRanks,
      alleleFreqs,
    };
  });
}

function buildHammingMatrixFromCells(cells, colIndices) {
  const n = cells.length;
  const step = colIndices.length > 400 ? Math.ceil(colIndices.length / 400) : 1;
  const sampledCols = [];
  for (let i = 0; i < colIndices.length; i += step) sampledCols.push(colIndices[i]);

  const dist = Array.from({ length: n }, () => new Array(n).fill(0));
  for (let i = 0; i < n; i += 1) {
    const rowI = cells[i];
    for (let j = i + 1; j < n; j += 1) {
      const rowJ = cells[j];
      let diff = 0;
      for (let k = 0; k < sampledCols.length; k += 1) {
        const c = sampledCols[k];
        const a = rowI[c];
        const b = rowJ[c];
        if (!a || !b || a.state === "missing_token" || b.state === "missing_token") continue;
        if (a.value !== b.value) diff += 1;
      }
      dist[i][j] = diff;
      dist[j][i] = diff;
    }
  }
  return dist;
}

export function prepareHeatmapView({
  labels = [],
  loci = [],
  cells = [],
  rows = [],
  locusQuery = "",
  hideMonomorphic = false,
  maxLoci = 300,
  rowOrder = "cluster",
  colOrder = "original",
  colorBy = "",
  colorMap = null,
} = {}) {
  const allStats = analyzeHeatmapLoci(loci, cells);
  const polymorphicLociCount = allStats.filter((s) => s.polymorphic).length;
  const q = String(locusQuery || "").trim().toLowerCase();

  let selectedStats = allStats.filter((stat) => {
    if (hideMonomorphic && !stat.polymorphic) return false;
    if (q && !String(stat.locus).toLowerCase().includes(q)) return false;
    return true;
  });

  if (colOrder === "polymorphism_desc") {
    selectedStats = [...selectedStats].sort(
      (a, b) =>
        b.distinctCount - a.distinctCount ||
        b.shannon - a.shannon ||
        a.index - b.index,
    );
  } else if (colOrder === "missing_desc") {
    selectedStats = [...selectedStats].sort(
      (a, b) => b.missingCount - a.missingCount || a.index - b.index,
    );
  }

  const effectiveLimit = maxLoci > 0 ? maxLoci : selectedStats.length;
  const lociTruncated = selectedStats.length > effectiveLimit;
  const totalMatchingLoci = selectedStats.length;
  const visibleStats = lociTruncated
    ? selectedStats.slice(0, effectiveLimit)
    : selectedStats;
  const colIndices = visibleStats.map((s) => s.index);

  let rowIndices = labels.map((_, i) => i);
  if (rowOrder === "cluster" && labels.length > 2 && labels.length <= 260 && colIndices.length > 0) {
    const hDist = buildHammingMatrixFromCells(cells, colIndices);
    rowIndices = upgmaLeafOrder(hDist);
  } else if (rowOrder === "metadata" && colorBy) {
    const ann = buildSampleAnnotationMap(labels, rows, colorBy, colorMap);
    rowIndices = [...rowIndices].sort((a, b) => {
      const va = ann.get(labels[a])?.value || "~";
      const vb = ann.get(labels[b])?.value || "~";
      return va.localeCompare(vb) || String(labels[a]).localeCompare(String(labels[b]));
    });
  } else if (rowOrder === "variants_desc") {
    const variantCounts = labels.map((_, r) => {
      let diff = 0;
      for (const s of visibleStats) {
        const c = cells[r]?.[s.index];
        if (c && c.state !== "missing_token" && c.value !== s.majorAllele) diff += 1;
      }
      return diff;
    });
    rowIndices = [...rowIndices].sort((a, b) => variantCounts[b] - variantCounts[a] || a - b);
  }

  return {
    labels: rowIndices.map((r) => labels[r]),
    loci: visibleStats.map((s) => s.locus),
    locusStats: visibleStats,
    cells: rowIndices.map((r) => colIndices.map((c) => cells[r][c])),
    totalLoci: loci.length,
    polymorphicLociCount,
    hiddenMonomorphicCount: hideMonomorphic ? loci.length - polymorphicLociCount : 0,
    totalMatchingLoci,
    lociTruncated,
  };
}

export function computeHeatmapCellColor(
  cell,
  locusStat,
  {
    mode = "consensus",
    palette = "viridis",
    refCell = null,
    isDark = false,
  } = {},
) {
  const missingBg = isDark ? "#334155" : "#e2e8f0";
  const missingFg = isDark ? "#94a3b8" : "#64748b";
  if (!cell || cell.state === "missing_token" || !cell.value || cell.value === "-") {
    return { bg: missingBg, fg: missingFg, isMissing: true, role: "missing" };
  }

  const val = String(cell.value);
  if (mode === "reference") {
    const refMissing =
      !refCell || refCell.state === "missing_token" || !refCell.value || refCell.value === "-";
    if (refMissing) {
      return {
        bg: isDark ? "#1e3a5f" : "#dbeafe",
        fg: isDark ? "#e2e8f0" : "#1e3a8a",
        isMissing: false,
        role: "ref_missing",
      };
    }
    if (String(refCell.value) === val) {
      return {
        bg: isDark ? "#1e293b" : "#f1f5f9",
        fg: isDark ? "#94a3b8" : "#64748b",
        isMissing: false,
        role: "match_ref",
      };
    }
    const freq = locusStat?.alleleFreqs?.get(val) ?? 0.5;
    const t = clamp01(0.35 + (1 - freq) * 0.65);
    const [r, g, b] = samplePaletteRgb(palette, t);
    return { bg: rgbToHex(r, g, b), fg: contrastTextForRgb(r, g, b), isMissing: false, role: "diff_ref" };
  }

  if (mode === "frequency") {
    const freq = locusStat?.alleleFreqs?.get(val) ?? 1;
    const t = clamp01(1 - freq);
    const [r, g, b] = samplePaletteRgb(palette, t);
    return { bg: rgbToHex(r, g, b), fg: contrastTextForRgb(r, g, b), isMissing: false, role: "freq" };
  }

  if (mode === "categorical") {
    const rank = locusStat?.alleleRanks?.get(val) ?? 0;
    if (rank === 0) {
      return {
        bg: isDark ? "#1e293b" : "#f1f5f9",
        fg: isDark ? "#cbd5e1" : "#475569",
        isMissing: false,
        role: "major",
      };
    }
    const hex = CATEGORICAL_ALLELE_COLORS[((rank - 1) % (CATEGORICAL_ALLELE_COLORS.length - 1)) + 1];
    const r = parseInt(hex.slice(1, 3), 16);
    const g = parseInt(hex.slice(3, 5), 16);
    const b = parseInt(hex.slice(5, 7), 16);
    return { bg: hex, fg: contrastTextForRgb(r, g, b), isMissing: false, role: "variant" };
  }

  // Default: "consensus" — calm base for major allele, high-contrast palette for variants
  const rank = locusStat?.alleleRanks?.get(val) ?? 0;
  if (rank === 0) {
    return {
      bg: isDark ? "#1e293b" : "#eef2f6",
      fg: isDark ? "#94a3b8" : "#64748b",
      isMissing: false,
      role: "consensus",
    };
  }
  const denom = Math.max(1, (locusStat?.distinctCount || 2) - 1);
  const t = clamp01(0.28 + (rank / denom) * 0.72);
  const [r, g, b] = samplePaletteRgb(palette, t);
  return { bg: rgbToHex(r, g, b), fg: contrastTextForRgb(r, g, b), isMissing: false, role: "variant" };
}

export function buildHeatmapLegend(mode = "consensus", palette = "viridis", isDark = false, locale = "zh") {
  const isZh = locale === "zh";
  const baseBg = isDark ? "#1e293b" : "#eef2f6";
  const missBg = isDark ? "#334155" : "#e2e8f0";
  if (mode === "frequency") {
    return {
      type: "gradient",
      stops: buildMatrixLegendStops(palette, 6),
      startLabel: isZh ? "100%（核心常见）" : "100% (Core)",
      endLabel: isZh ? "稀有变异" : "Rare variant",
      missingColor: missBg,
    };
  }
  if (mode === "reference") {
    return {
      type: "swatches",
      items: [
        { label: isZh ? "与参考样本一致" : "Matches ref", color: baseBg },
        { label: isZh ? "变异等位基因" : "Variant allele", color: samplePaletteHex(palette, 0.78) },
        { label: isZh ? "缺失" : "Missing", color: missBg, hatched: true },
      ],
    };
  }
  if (mode === "categorical") {
    return {
      type: "swatches",
      items: [
        { label: isZh ? "主等位基因" : "Major allele", color: baseBg },
        { label: isZh ? "变异型 #2" : "Variant #2", color: CATEGORICAL_ALLELE_COLORS[1] },
        { label: isZh ? "变异型 #3" : "Variant #3", color: CATEGORICAL_ALLELE_COLORS[2] },
        { label: isZh ? "变异型 #4+" : "Variant #4+", color: CATEGORICAL_ALLELE_COLORS[3] },
        { label: isZh ? "缺失" : "Missing", color: missBg, hatched: true },
      ],
    };
  }
  return {
    type: "swatches",
    items: [
      { label: isZh ? "主等位基因" : "Consensus", color: baseBg },
      { label: isZh ? "次常见变异" : "Minor variant", color: samplePaletteHex(palette, 0.42) },
      { label: isZh ? "稀有变异" : "Rare variant", color: samplePaletteHex(palette, 0.92) },
      { label: isZh ? "缺失" : "Missing", color: missBg, hatched: true },
    ],
  };
}

export function formatAlignmentBlocks(
  alignedLeft = "",
  midline = "",
  alignedRight = "",
  { lineWidth = 60, windowsOnly = false, contextBp = 30 } = {},
) {
  const len = Math.min(alignedLeft.length, alignedRight.length);
  if (!len) return [];

  const diffCols = [];
  for (let i = 0; i < len; i += 1) {
    if (alignedLeft[i] !== alignedRight[i]) diffCols.push(i);
  }

  let ranges = [[0, len]];
  if (windowsOnly && diffCols.length > 0) {
    const rawRanges = diffCols.map((pos) => [
      Math.max(0, pos - contextBp),
      Math.min(len, pos + contextBp + 1),
    ]);
    ranges = [];
    for (const [s, e] of rawRanges) {
      const prev = ranges[ranges.length - 1];
      if (prev && s <= prev[1] + 6) {
        prev[1] = Math.max(prev[1], e);
      } else {
        ranges.push([s, e]);
      }
    }
  }

  const leftCoords = new Int32Array(len + 1);
  const rightCoords = new Int32Array(len + 1);
  for (let i = 0; i < len; i += 1) {
    leftCoords[i + 1] = leftCoords[i] + (alignedLeft[i] === "-" ? 0 : 1);
    rightCoords[i + 1] = rightCoords[i] + (alignedRight[i] === "-" ? 0 : 1);
  }

  const blocks = [];
  for (const [rStart, rEnd] of ranges) {
    for (let pos = rStart; pos < rEnd; pos += lineWidth) {
      const end = Math.min(rEnd, pos + lineWidth);
      const cols = [];
      for (let i = pos; i < end; i += 1) {
        const l = alignedLeft[i];
        const r = alignedRight[i];
        const m = midline[i] || (l === r ? "|" : " ");
        let kind = "match";
        if (l === "-" || r === "-") kind = "indel";
        else if (l !== r) kind = m === "." ? "transition" : "transversion";
        cols.push({ l, m, r, kind });
      }
      blocks.push({
        alignStart: pos + 1,
        alignEnd: end,
        leftStart: leftCoords[pos] + 1,
        leftEnd: leftCoords[end],
        rightStart: rightCoords[pos] + 1,
        rightEnd: rightCoords[end],
        cols,
      });
    }
  }
  return blocks;
}
