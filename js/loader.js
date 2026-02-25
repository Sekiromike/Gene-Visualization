/* ============================================================
   loader.js — File parsers for all four visualization types
   Populates window.userDataStore; visualizations check it first.
   ============================================================ */

window.userDataStore = {
  cytobands:    null,   // parsed cytoband array
  genes:        null,   // parsed genes array
  expression:   null,   // { genes:[], tissues:[], matrix:[] }
  gwas:         null,   // { snps[], chrOffsets[], totalSize }
  interactions: null,   // { labels[], matrix[][] }
};

// ── Utility ──────────────────────────────────────────────────
function parseTSVorCSV(text) {
  const lines = text.trim().split(/\r?\n/).filter(l => l.trim() && !l.startsWith("##"));
  const delim = lines[0].includes("\t") ? "\t" : ",";
  return lines.map(l => l.split(delim).map(c => c.trim().replace(/^"|"$/g,"")));
}

function normChr(c) {
  if (!c) return null;
  c = String(c).trim();
  if (!c.toLowerCase().startsWith("chr")) c = "chr" + c;
  return c;
}

function findCol(header, ...aliases) {
  const lower = header.map(h => h.toLowerCase());
  for (const a of aliases) {
    const idx = lower.indexOf(a.toLowerCase());
    if (idx !== -1) return idx;
  }
  return -1;
}

// ── Status badge helpers ──────────────────────────────────────
function setStatus(dzId, state, msg) {
  const dz = document.getElementById(dzId);
  if (!dz) return;
  const st = dz.querySelector(".dz-status");
  st.textContent = msg;
  dz.className = "dropzone" + (dz.classList.contains("wide") ? " wide" : "") + ` dz-${state}`;
}

// ── 1. Cytoband parser ────────────────────────────────────────
// UCSC format: chr  start  end  band_name  stain  (tab-sep, no header)
// OR with header row (detected automatically)
function parseCytobands(text) {
  const rows = parseTSVorCSV(text);
  // Skip header if first col looks like "chr" literally or "#chr" header
  const start = (rows[0][0].toLowerCase().startsWith("#") ||
                 rows[0][0].toLowerCase() === "chrom" ||
                 rows[0][0].toLowerCase() === "chr") ? 1 : 0;

  const bands = {};
  for (let i = start; i < rows.length; i++) {
    const [chrRaw, s, e, bandName, stain] = rows[i];
    if (!chrRaw || isNaN(+s) || isNaN(+e)) continue;
    const chr = normChr(chrRaw);
    if (!bands[chr]) bands[chr] = [];
    bands[chr].push({ start: +s, end: +e, name: bandName || "", stain: (stain || "gneg").trim() });
  }
  return bands;  // { "chr1": [{start,end,name,stain}, ...], ... }
}

// ── 2. Gene / BED / GFF3 / GTF parser ────────────────────────
function parseGenes(text, filename) {
  const ext = (filename || "").split(".").pop().toLowerCase();
  const rows = parseTSVorCSV(text);
  const genes = [];

  if (ext === "gff3" || ext === "gff" || ext === "gtf") {
    // GFF3/GTF: col0=chr, col2=type, col3=start, col4=end, col6=strand, col8=attrs
    for (const row of rows) {
      if (row[0].startsWith("#")) continue;
      if (row.length < 5) continue;
      const type = (row[2] || "").toLowerCase();
      if (type !== "gene" && type !== "mrna") continue;
      const chr    = normChr(row[0]);
      const start  = +row[3] - 1;   // GFF is 1-based
      const end    = +row[4];
      const strand = row[6] || ".";
      const attrs  = row[8] || "";
      // Extract gene_name or Name from attributes
      let name = "";
      const m1 = attrs.match(/gene_name "([^"]+)"/);
      const m2 = attrs.match(/Name=([^;]+)/);
      const m3 = attrs.match(/gene_id "([^"]+)"/);
      name = (m1 && m1[1]) || (m2 && m2[1]) || (m3 && m3[1]) || "unknown";
      genes.push({ chr, start, end, strand, name, type: "protein_coding" });
    }
  } else {
    // BED format: chr start end [name [score [strand]]]
    // Also handle TSV with header
    let startRow = 0;
    if (rows[0] && (rows[0][0].toLowerCase().startsWith("#") || rows[0][0].toLowerCase() === "chrom")) {
      startRow = 1;
    }
    for (let i = startRow; i < rows.length; i++) {
      const row = rows[i];
      if (row.length < 2) continue;
      const chr  = normChr(row[0]);
      const s    = +row[1], e = +row[2] || (+row[1] + 1000);
      if (isNaN(s)) continue;
      const name   = row[3] || `gene_${i}`;
      const strand = row[5] || ".";
      genes.push({ chr, start: s, end: e, strand, name, type: "protein_coding" });
    }
  }
  return genes;
}

// ── 3. Expression matrix parser ──────────────────────────────
// First row = header (first cell can be "Gene" etc.)
// Remaining rows: first col = gene name, rest = numeric values
function parseExpression(text) {
  const rows = parseTSVorCSV(text);
  if (rows.length < 2) throw new Error("Expression file must have at least 2 rows (header + data).");

  const header = rows[0];
  const tissues = header.slice(1);   // skip gene column header

  const matrix = [];
  for (let i = 1; i < rows.length; i++) {
    const row = rows[i];
    if (!row[0]) continue;
    const gene = row[0];
    const values = {};
    tissues.forEach((t, j) => {
      const v = parseFloat(row[j + 1]);
      values[t] = isNaN(v) ? 0 : v;
    });
    matrix.push({ gene, values });
  }
  return { genes: matrix.map(r => r.gene), tissues, matrix };
}

// ── 4. GWAS summary statistics parser ────────────────────────
// Flexible header: CHR/CHROM, BP/POS, P/PVAL, optional SNP/ID
function parseGWAS(text, filename) {
  const ext = (filename || "").split(".").pop().toLowerCase();

  // VCF path
  if (ext === "vcf") return parseVCF(text);

  const rows = parseTSVorCSV(text);
  if (rows.length < 2) throw new Error("GWAS file needs a header and at least one data row.");

  const header = rows[0];
  const chrCol = findCol(header, "CHR","CHROM","#CHROM","chromosome","Chromosome","chr");
  const posCol = findCol(header, "BP","POS","position","Position","pos","bp");
  const pCol   = findCol(header, "P","PVAL","P_VALUE","p.value","pvalue","Pvalue","P-value","p");
  const snpCol = findCol(header, "SNP","ID","rsid","RSID","MarkerName","marker");

  if (chrCol === -1) throw new Error("Could not find chromosome column (expected CHR, CHROM, or chromosome).");
  if (posCol === -1) throw new Error("Could not find position column (expected BP, POS, or position).");
  if (pCol   === -1) throw new Error("Could not find p-value column (expected P, PVAL, or P_VALUE).");

  // Build chr offset map from our CHROMOSOMES array
  let cumOffset = 0;
  const chrOffsetMap = {};
  CHROMOSOMES.forEach((c, i) => { chrOffsetMap[c.id] = cumOffset; cumOffset += c.size; });
  const totalSize = cumOffset;

  // Map chromosome names to our CHROMOSOMES index
  const chrIdxMap = {};
  CHROMOSOMES.forEach((c, i) => {
    chrIdxMap[c.id] = i;
    chrIdxMap[c.name] = i;               // bare "1", "X", "Y"
    chrIdxMap["chromosome" + c.name] = i;
  });

  const snps = [];
  for (let i = 1; i < rows.length; i++) {
    const row = rows[i];
    const chrRaw = row[chrCol];
    const pos    = +row[posCol];
    const p      = parseFloat(row[pCol]);
    if (!chrRaw || isNaN(pos) || isNaN(p) || p <= 0) continue;

    const chrId  = normChr(chrRaw);
    const chrIdx = chrIdxMap[chrId] ?? chrIdxMap[String(chrRaw).replace(/^chr/i,"")];
    if (chrIdx === undefined) continue;

    const offset    = chrOffsetMap[CHROMOSOMES[chrIdx]?.id] ?? 0;
    const neg_log_p = -Math.log10(p);
    const snpId     = snpCol !== -1 ? row[snpCol] : null;

    snps.push({
      chr: chrId,
      pos,
      neg_log_p,
      abs_pos: offset + pos,
      chrIdx,
      snpId,
      significant: p < 5e-8,
      suggestive:  p < 1e-5 && p >= 5e-8,
    });
  }
  if (snps.length === 0) throw new Error("No valid SNPs parsed. Check column names and values.");
  return { snps, chrOffsets: CHROMOSOMES.map(c => chrOffsetMap[c.id] || 0), totalSize };
}

function parseVCF(text) {
  let cumOffset = 0;
  const chrOffsetMap = {};
  CHROMOSOMES.forEach(c => { chrOffsetMap[c.id] = cumOffset; cumOffset += c.size; });
  const totalSize = cumOffset;

  const chrIdxMap = {};
  CHROMOSOMES.forEach((c, i) => { chrIdxMap[c.id] = i; chrIdxMap[c.name] = i; });

  const snps = [];
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith("#") || !line.trim()) continue;
    const cols = line.split("\t");
    if (cols.length < 8) continue;
    const chrId  = normChr(cols[0]);
    const pos    = +cols[1];
    const snpId  = cols[2] !== "." ? cols[2] : null;
    const info   = cols[7] || "";
    // Extract p-value from INFO: PVAL=0.0001 or P=0.0001
    const mPval  = info.match(/(?:PVAL|P|p_value)=([\d.eE+-]+)/i);
    const p      = mPval ? parseFloat(mPval[1]) : null;
    if (!p || isNaN(p) || p <= 0) continue;

    const chrIdx = chrIdxMap[chrId] ?? chrIdxMap[String(cols[0]).replace(/^chr/i,"")];
    if (chrIdx === undefined) continue;

    const offset    = chrOffsetMap[CHROMOSOMES[chrIdx]?.id] ?? 0;
    const neg_log_p = -Math.log10(p);
    snps.push({
      chr: chrId, pos, neg_log_p,
      abs_pos: offset + pos, chrIdx, snpId,
      significant: p < 5e-8, suggestive: p < 1e-5 && p >= 5e-8,
    });
  }
  if (snps.length === 0) throw new Error("No SNPs with valid PVAL= in VCF INFO field found.");
  return { snps, chrOffsets: CHROMOSOMES.map(c => chrOffsetMap[c.id] || 0), totalSize };
}

// ── 5. Interaction / SV pairs parser ─────────────────────────
// chr1, chr2, [count], [type] — flexible column names
function parseInteractions(text) {
  const rows = parseTSVorCSV(text);
  if (rows.length < 2) throw new Error("Interactions file needs a header and data rows.");

  const header = rows[0];
  const c1Col  = findCol(header, "chr1","chrom1","CHR1","from","source","Chr1");
  const c2Col  = findCol(header, "chr2","chrom2","CHR2","to","target","Chr2");
  const cntCol = findCol(header, "count","events","n","weight","Count","Events");

  if (c1Col === -1 || c2Col === -1) throw new Error("Could not find chr1/chr2 columns.");

  // Build label set from our first 22 autosomes + X + Y
  const LABELS = CHROMOSOMES.slice(0, 24).map(c => c.name);
  const labelIdx = {};
  LABELS.forEach((l, i) => {
    labelIdx[l] = i;
    labelIdx["chr" + l] = i;
    labelIdx["CHR" + l] = i;
  });

  const n = LABELS.length;
  const matrix = Array.from({length: n}, () => new Array(n).fill(0));

  for (let i = 1; i < rows.length; i++) {
    const row = rows[i];
    const l1  = String(row[c1Col] || "").trim().replace(/^chr/i,"");
    const l2  = String(row[c2Col] || "").trim().replace(/^chr/i,"");
    const cnt = cntCol !== -1 ? (+row[cntCol] || 1) : 1;
    const i1  = labelIdx[l1] ?? labelIdx["chr"+l1];
    const i2  = labelIdx[l2] ?? labelIdx["chr"+l2];
    if (i1 === undefined || i2 === undefined || i1 === i2) continue;
    matrix[i1][i2] += cnt;
    matrix[i2][i1] += cnt;
  }
  return { labels: LABELS, matrix };
}

// ── Example file generators ───────────────────────────────────
const EXAMPLE_FILES = {
  cytobands() {
    const rows = ["#chrom\tchromStart\tchromEnd\tname\tgieStain"];
    const stains = ["gneg","gpos25","gpos50","gpos75","gpos100","acen","gneg","gpos25"];
    ["chr1","chr2","chr3"].forEach(chr => {
      let pos = 0;
      stains.forEach((stain, i) => {
        const end = pos + 5000000 + i * 2000000;
        rows.push(`${chr}\t${pos}\t${end}\tp${String(i+1).padStart(2,"0")}\t${stain}`);
        pos = end;
      });
    });
    return { name: "example_cytobands.txt", content: rows.join("\n") };
  },
  genes() {
    const genes = [
      ["chr1",11868,14409,"DDX11L1",".","+"],["chr1",14361,29370,"WASH7P",".","-"],
      ["chr2",38814,46588,"FAM110C",".","+"],["chr3",12003,13855,"C3orf35",".","-"],
      ["chrX",60605250,61000000,"XIST",".","+"],["chrY",10316944,11316944,"SRY",".","+"],
    ];
    const rows = ["#chr\tstart\tend\tname\tscore\tstrand"];
    genes.forEach(g => rows.push(g.join("\t")));
    return { name: "example_genes.bed", content: rows.join("\n") };
  },
  expression() {
    const tissues = ["Brain","Heart","Liver","Kidney","Lung"];
    const genes   = ["BRCA1","TP53","EGFR","KRAS","MYC","BRAF","PTEN","INS","CFTR","APOE"];
    const rows = ["Gene\t" + tissues.join("\t")];
    genes.forEach((g, gi) => {
      const vals = tissues.map((_, ti) => (Math.abs(Math.sin(gi * 3.7 + ti * 1.9)) * 12).toFixed(3));
      rows.push(`${g}\t${vals.join("\t")}`);
    });
    return { name: "example_expression.tsv", content: rows.join("\n") };
  },
  gwas() {
    const rows = ["CHR\tBP\tSNP\tP\tA1\tA2"];
    const pvals = [0.48, 0.002, 0.0000001, 0.00000003, 0.35, 0.000008, 0.71, 0.0000000012, 0.004];
    [[1,752566,"rs3094315"],[1,768448,"rs3131972"],[2,45678901,"rs1234567"],
     [3,10000000,"rs2222222"],[5,98765432,"rs9999991"],[7,23456789,"rs7654321"],
     [9,87654321,"rs1111111"],[11,55000000,"rs3333333"],[15,22000000,"rs4444444"]
    ].forEach(([chr,bp,snp], i) => {
      const [a1,a2] = ["A","G","C","T"].slice(i%4,(i%4)+2);
      rows.push(`${chr}\t${bp}\t${snp}\t${pvals[i]}\t${a1}\t${a2}`);
    });
    return { name: "example_gwas.tsv", content: rows.join("\n") };
  },
  vcf() {
    const rows = [
      "##fileformat=VCFv4.2",
      "##INFO=<ID=PVAL,Number=1,Type=Float,Description=\"p-value\">",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
      "1\t752566\trs3094315\tA\tG\t.\tPASS\tPVAL=0.4821",
      "2\t45678901\trs1234567\tC\tT\t.\tPASS\tPVAL=0.0000001",
      "3\t10000000\trs2222222\tG\tA\t.\tPASS\tPVAL=0.00000003",
      "7\t23456789\trs7654321\tT\tC\t.\tPASS\tPVAL=0.000008",
    ];
    return { name: "example_gwas.vcf", content: rows.join("\n") };
  },
  interactions() {
    const rows = ["chr1\tchr2\tcount\ttype",
      "1\t3\t12\tfusion","1\t7\t5\ttranslocation","2\tX\t8\tfusion",
      "4\t9\t15\tSV","5\t11\t3\ttranslocation","6\t14\t9\tfusion",
      "8\tY\t2\tSV","12\t22\t7\tfusion","3\t15\t11\ttranslocation"
    ];
    return { name: "example_interactions.tsv", content: rows.join("\n") };
  },
};

function downloadExample(type) {
  const file = EXAMPLE_FILES[type]();
  const blob = new Blob([file.content], { type: "text/plain" });
  const a    = document.createElement("a");
  a.href     = URL.createObjectURL(blob);
  a.download = file.name;
  a.click();
  URL.revokeObjectURL(a.href);
}

// ── Apply loaded data to visualizations ──────────────────────
function applyData(type, parsedData) {
  const store = window.userDataStore;

  if (type === "cytobands") {
    store.cytobands = parsedData;
    // Patch CHROM_DATA bands
    CHROM_DATA.forEach(chr => {
      if (parsedData[chr.id]) chr.bands = parsedData[chr.id];
      else if (parsedData["chr" + chr.name]) chr.bands = parsedData["chr" + chr.name];
    });
    reRender("karyotype");
  }

  if (type === "genes") {
    store.genes = parsedData;
    // Patch CHROM_DATA genes per chromosome
    CHROM_DATA.forEach(chr => { chr.genes = []; });
    parsedData.forEach(g => {
      const chrObj = CHROM_DATA.find(c => c.id === (g.chr.startsWith("chr") ? g.chr : "chr"+g.chr));
      if (chrObj) chrObj.genes.push(g);
    });
    reRender("karyotype");
  }

  if (type === "expression") {
    store.expression = parsedData;
    reRender("heatmap");
  }

  if (type === "gwas") {
    store.gwas = parsedData;
    // Inject as a "custom" trait
    GWAS_TRAITS["custom"] = parsedData;
    // Add option to select if not present
    const sel = document.getElementById("manhattan-trait");
    if (sel && !sel.querySelector("option[value='custom']")) {
      const opt = document.createElement("option");
      opt.value = "custom"; opt.textContent = "Uploaded dataset";
      sel.appendChild(opt);
    }
    if (sel) sel.value = "custom";
    reRender("manhattan");
  }

  if (type === "interactions") {
    store.interactions = parsedData;
    reRender("circular");
  }
}

function reRender(tab) {
  const panel = document.getElementById(`tab-${tab}`);
  if (!panel || !panel.classList.contains("active")) return;  // will re-init on tab switch
  // Force redraw
  switch(tab) {
    case "karyotype":
      d3.select("#karyotype-svg").selectAll("*").remove();
      d3.select("#detail-svg").selectAll("*").remove();
      document.getElementById("chromosome-detail").classList.add("hidden");
      KaryoViz.init(); break;
    case "heatmap":    HeatmapViz.init();   break;
    case "manhattan":  ManhattanViz.init(); break;
    case "circular":   CircularViz.init();  break;
  }
}

// ── Dropzone setup ───────────────────────────────────────────
function setupDropzones() {
  document.querySelectorAll(".dropzone").forEach(dz => {
    const type   = dz.dataset.type;
    const input  = dz.querySelector(".dz-input");

    // Click to open file browser
    dz.addEventListener("click", (e) => {
      if (e.target === input) return;
      input.click();
    });

    // Drag events
    dz.addEventListener("dragover",  e => { e.preventDefault(); dz.classList.add("dz-drag"); });
    dz.addEventListener("dragleave", () => dz.classList.remove("dz-drag"));
    dz.addEventListener("drop", e => {
      e.preventDefault();
      dz.classList.remove("dz-drag");
      const file = e.dataTransfer.files[0];
      if (file) handleFile(dz.id, type, file);
    });

    // File input change
    input.addEventListener("change", e => {
      const file = e.target.files[0];
      if (file) handleFile(dz.id, type, file);
      input.value = "";
    });
  });

  // Reset all
  document.getElementById("import-reset-all").addEventListener("click", () => {
    window.userDataStore = { cytobands:null, genes:null, expression:null, gwas:null, interactions:null };
    // Restore CHROM_DATA from original CHROMOSOMES
    CHROM_DATA.forEach(chr => {
      const rng = seededRng(chr.size % 9999);
      chr.bands = generateBands(chr);
      chr.genes = generateGenes(chr, rng);
    });
    // Remove custom trait
    delete GWAS_TRAITS["custom"];
    const sel = document.getElementById("manhattan-trait");
    const customOpt = sel && sel.querySelector("option[value='custom']");
    if (customOpt) customOpt.remove();
    if (sel) sel.value = "height";

    document.querySelectorAll(".dropzone").forEach(dz => {
      const isWide = dz.querySelector(".dz-input");
      dz.className = "dropzone" + (dz.classList.contains("wide") ? " wide" : "");
      dz.querySelector(".dz-status").textContent = "";
    });
    showNotification("All charts reset to demo data ✓");
  });

  // Example download buttons
  document.querySelectorAll(".btn-example").forEach(btn => {
    btn.addEventListener("click", () => downloadExample(btn.dataset.example));
  });
}

function handleFile(dzId, type, file) {
  setStatus(dzId, "loading", `⏳ Reading ${file.name}…`);
  const reader = new FileReader();
  reader.onload = e => {
    try {
      const text   = e.target.result;
      let parsed;
      switch (type) {
        case "cytobands":    parsed = parseCytobands(text); break;
        case "genes":        parsed = parseGenes(text, file.name); break;
        case "expression":   parsed = parseExpression(text); break;
        case "gwas":         parsed = parseGWAS(text, file.name); break;
        case "interactions": parsed = parseInteractions(text); break;
        default: throw new Error("Unknown type: " + type);
      }
      applyData(type, parsed);
      const rowCount = countRows(type, parsed);
      setStatus(dzId, "ok", `✅ ${file.name} · ${rowCount}`);
      showNotification(`Loaded ${file.name} — visualization updated`);
    } catch(err) {
      setStatus(dzId, "error", `❌ ${err.message}`);
      console.error("GenomeViz loader error:", err);
    }
  };
  reader.onerror = () => setStatus(dzId, "error", "❌ Could not read file.");
  reader.readAsText(file);
}

function countRows(type, parsed) {
  if (type === "cytobands")    return Object.values(parsed).reduce((s,b) => s+b.length, 0) + " bands";
  if (type === "genes")        return parsed.length + " genes";
  if (type === "expression")   return `${parsed.matrix.length} genes × ${parsed.tissues.length} samples`;
  if (type === "gwas")         return parsed.snps.length + " SNPs";
  if (type === "interactions") return parsed.matrix.flat().filter(v=>v>0).length/2 + " pairs";
  return "";
}

// ── Notification toast ────────────────────────────────────────
function showNotification(msg) {
  let toast = document.getElementById("gv-toast");
  if (!toast) {
    toast = document.createElement("div");
    toast.id = "gv-toast";
    document.body.appendChild(toast);
  }
  toast.textContent = msg;
  toast.className = "gv-toast visible";
  clearTimeout(toast._timer);
  toast._timer = setTimeout(() => toast.classList.remove("visible"), 3000);
}

// ── Override heatmap data source ──────────────────────────────
// Called from heatmap.js — returns user data if loaded, else demo data
window.getExpressionData = function() {
  const ud = window.userDataStore.expression;
  if (ud) return ud.matrix;
  return EXPRESSION_MATRIX;
};
window.getTissues = function() {
  const ud = window.userDataStore.expression;
  if (ud) return ud.tissues;
  return TISSUES;
};

// ── Init on DOM ready ─────────────────────────────────────────
document.addEventListener("DOMContentLoaded", setupDropzones);
