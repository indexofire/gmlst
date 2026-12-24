import test from "node:test";
import assert from "node:assert/strict";

import {
  buildSampleAlleleEntries,
  extractLocusNamesFromTsv,
  filterSampleAlleleEntries,
  orderDisplayTableColumns,
  sampleProfileToTsv,
  summarizeProfileKey,
} from "./sampleProfile.js";

test("extractLocusNamesFromTsv extracts ordered locus headers while excluding sample, typing, and metadata fields", () => {
  const tsv = [
    "FILE\tSCHEME\tST\tCountry\tSTMMW_0001\tSTMMW_0002\tSTMMW_0003",
    "S1\tsenterica\t11\tCN\t1\t2\t3",
  ].join("\n");
  assert.deepEqual(
    extractLocusNamesFromTsv(tsv, ["Country", "ST"]),
    ["STMMW_0001", "STMMW_0002", "STMMW_0003"],
  );
  assert.deepEqual(extractLocusNamesFromTsv(""), []);
});

test("summarizeProfileKey renders inline preview for 7-gene MLST and compact completeness badge for cgMLST", () => {
  const empty = summarizeProfileKey("");
  assert.equal(empty.total, 0);
  assert.equal(empty.compactLabel, "-");

  const mlst = summarizeProfileKey("1|2|3||5|6|7");
  assert.equal(mlst.total, 7);
  assert.equal(mlst.called, 6);
  assert.equal(mlst.missing, 1);
  assert.equal(mlst.isCompact, true);
  assert.equal(mlst.compactLabel, "1 | 2 | 3 | - | 5 | 6 | 7");

  const cgAlleles = Array.from({ length: 3000 }, (_, i) => (i % 50 === 0 ? "" : String(i + 1)));
  const cgKey = cgAlleles.join("|");
  const cg = summarizeProfileKey(cgKey);
  assert.equal(cg.total, 3000);
  assert.equal(cg.missing, 60);
  assert.equal(cg.called, 2940);
  assert.equal(cg.completenessPct, 98);
  assert.equal(cg.isCompact, false);
  assert.equal(cg.compactLabel, "2940/3000 (98%)");
  assert.ok(cg.compactLabel.length < 24);
  // Memoized identity + immutable frozen result
  assert.equal(summarizeProfileKey(cgKey), cg);
  assert.equal(Object.isFrozen(cg), true);

  // Edge whitespace / trailing empty segment parity in fast scan path
  const wsKey = `${"1| | \t|".repeat(15)}|`;
  const wsSummary = summarizeProfileKey(wsKey);
  const wsParts = wsKey.split("|");
  assert.equal(wsSummary.total, wsParts.length);
  assert.equal(wsSummary.called, wsParts.filter((p) => p.trim() !== "").length);
});

test("buildSampleAlleleEntries aligns locus names when lengths match and falls back cleanly otherwise", () => {
  const named = buildSampleAlleleEntries("12||45", ["aroC", "dnaN", "hemD"]);
  assert.deepEqual(named, [
    { index: 1, locus: "aroC", allele: "12", missing: false },
    { index: 2, locus: "dnaN", allele: "-", missing: true },
    { index: 3, locus: "hemD", allele: "45", missing: false },
  ]);

  const fallback = buildSampleAlleleEntries("12||45", ["only_one"]);
  assert.equal(fallback[0].locus, "Locus 1");
  assert.equal(fallback[2].locus, "Locus 3");
});

test("filterSampleAlleleEntries filters by status and locus/allele query", () => {
  const entries = buildSampleAlleleEntries("12||45|99", ["aroC", "dnaN", "hemD", "hisD"]);
  assert.equal(filterSampleAlleleEntries(entries, { status: "called" }).length, 3);
  assert.equal(filterSampleAlleleEntries(entries, { status: "missing" }).length, 1);
  assert.deepEqual(
    filterSampleAlleleEntries(entries, { query: "hem" }).map((e) => e.locus),
    ["hemD"],
  );
  assert.deepEqual(
    filterSampleAlleleEntries(entries, { query: "99" }).map((e) => e.locus),
    ["hisD"],
  );
});

test("sampleProfileToTsv formats clean 2-column locus-allele TSV", () => {
  const entries = buildSampleAlleleEntries("10||22", ["locA", "locB", "locC"]);
  assert.equal(
    sampleProfileToTsv("ISO_01", entries),
    "Locus\tISO_01\nlocA\t10\nlocB\t-\nlocC\t22\n",
  );
});

test("orderDisplayTableColumns puts metadata ahead of profile_key, respects hidden keys, and always keeps sample_id", () => {
  const cols = [
    { key: "sample_id", label: "Sample" },
    { key: "ST", label: "ST" },
    { key: "cluster_id", label: "Cluster" },
    { key: "member_count", label: "Members" },
    { key: "profile_key", label: "Profile" },
    { key: "Country", label: "Country" },
  ];
  const ordered = orderDisplayTableColumns(cols, {
    sample_id: true, // must stay visible
    member_count: true,
    profile_key: false,
  });
  assert.deepEqual(
    ordered.map((c) => c.key),
    ["sample_id", "ST", "cluster_id", "Country", "profile_key"],
  );
});
