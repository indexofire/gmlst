/**
 * Deterministic multi-clade cgMLST outbreak + endemic surveillance dataset
 * used for 1-click live demo exploration in `gmlst visual web`.
 *
 * Includes:
 *  - A central outbreak ST hub with 10 identical isolates across 3 regions
 *    (exercises multi-slice pie charts and member count badges)
 *  - Radiating 1-2 allele transmission chains
 *  - Two secondary hospital / food clades (14 and 28 alleles away)
 *  - A distant outgroup (46 alleles away, exercises long-branch modes)
 *  - Region, Source, Year (timeline-ready), and Lineage metadata
 */

function buildDemoDataset() {
  const loci = Array.from({ length: 50 }, (_, i) => `LOC_${String(i + 1).padStart(2, "0")}`);
  const tsvLines = [["#Strain", ...loci].join("\t")];
  const metaLines = [["ID", "Region", "Source", "Year", "Lineage"].join("\t")];

  const baseA = Array.from({ length: 50 }, () => 1);
  const baseB = baseA.map((v, i) => (i < 14 ? 2 : v));
  const baseC = baseA.map((v, i) => (i >= 14 && i < 42 ? 3 : v));
  const baseOut = baseA.map((_, i) => (i < 46 ? 9 : 1));

  let idx = 1;
  const addSample = (prefix, profile, region, source, year, lineage) => {
    const id = `${prefix}_${String(idx).padStart(2, "0")}`;
    idx += 1;
    tsvLines.push([id, ...profile].join("\t"));
    metaLines.push([id, region, source, String(year), lineage].join("\t"));
  };

  // Outbreak cluster A central ST (10 isolates across 3 regions -> pie hub)
  for (let k = 0; k < 5; k += 1) addSample("OB", baseA, "East", "Clinical", 2024, "CC17");
  for (let k = 0; k < 3; k += 1) addSample("OB", baseA, "North", "Food", 2024, "CC17");
  for (let k = 0; k < 2; k += 1) addSample("OB", baseA, "South", "Clinical", 2025, "CC17");

  // Single- and double-locus variants radiating around Outbreak A
  const regionsA = ["East", "North", "South", "West"];
  for (let b = 0; b < 8; b += 1) {
    const p1 = [...baseA];
    p1[b] = 10 + b;
    const reg = regionsA[b % 4];
    addSample("OB", p1, reg, b % 2 ? "Clinical" : "Food", 2024 + (b % 2), "CC17");
    if (b < 4) {
      addSample("OB", p1, b % 2 ? "East" : "West", "Environment", 2025, "CC17");
    }
    const p2 = [...p1];
    p2[8 + b] = 20 + b;
    if (b % 2 === 0) p2[16 + b] = 30 + b;
    addSample("OB", p2, reg, "Clinical", 2025, "CC17");
  }

  // Clade B (hospital subcluster + chain, 14 alleles away)
  for (let k = 0; k < 4; k += 1) {
    addSample("CLB", baseB, k < 3 ? "West" : "North", "Clinical", 2023, "CC23");
  }
  const regionsB = ["West", "Central", "North"];
  for (let b = 0; b < 7; b += 1) {
    const p = [...baseB];
    for (let m = 0; m <= b % 3; m += 1) p[20 + b * 2 + m] = 40 + b;
    addSample(
      "CLB",
      p,
      regionsB[b % 3],
      b % 2 ? "Clinical" : "Water",
      2023 + (b % 3),
      "CC23",
    );
  }

  // Clade C (food/env diverse clade, 28 alleles away)
  for (let k = 0; k < 3; k += 1) {
    addSample("CLC", baseC, "South", "Food", 2022, "CC8");
  }
  const regionsC = ["South", "Central", "Import"];
  const sourcesC = ["Food", "Environment", "Livestock"];
  for (let b = 0; b < 6; b += 1) {
    const p = [...baseC];
    for (let m = 0; m <= b % 4; m += 1) p[2 + b * 3 + m] = 60 + b;
    addSample("CLC", p, regionsC[b % 3], sourcesC[b % 3], 2022 + (b % 3), "CC8");
  }

  // Distant outgroup (46 alleles away)
  addSample("OUT", baseOut, "Import", "Wildlife", 2021, "Outgroup");
  const out2 = [...baseOut];
  out2[48] = 88;
  out2[49] = 89;
  addSample("OUT", out2, "Import", "Wildlife", 2022, "Outgroup");

  return {
    profileTsv: tsvLines.join("\n"),
    metadataTsv: metaLines.join("\n"),
  };
}

const _demo = buildDemoDataset();

export const DEMO_PROFILE_TSV = _demo.profileTsv;
export const DEMO_METADATA_TSV = _demo.metadataTsv;
