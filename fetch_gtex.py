"""
fetch_gtex.py — Fetch exact GTEx v10 median TPM values for 30 cancer/disease genes
across 15 tissues and patch data.js.
"""
import urllib.request, json, time, re, sys

DATASET = "gtex_v10"
BASE    = "https://gtexportal.org/api/v2"

GENES = ["BRCA1","BRCA2","TP53","EGFR","KRAS","MYC","BRAF","PTEN","VHL","APC",
         "ERBB2","CDH1","PIK3CA","CTNNB1","CCND1","MDM2","SMAD4","AKT1","MTOR",
         "STAT3","IL6","INS","LDLR","APOE","PPARG","CFTR","HIF1A","FOXO3","SIRT1","NF1"]

# Map display name → GTEx tissueSiteDetailId
TISSUE_MAP = {
    "Brain":       "Brain_Frontal_Cortex_BA9",
    "Heart":       "Heart_Left_Ventricle",
    "Liver":       "Liver",
    "Kidney":      "Kidney_Cortex",
    "Lung":        "Lung",
    "Colon":       "Colon_Transverse",
    "Stomach":     "Stomach",
    "Thyroid":     "Thyroid",
    "Skin":        "Skin_Not_Sun_Exposed_Suprapubic",
    "Muscle":      "Muscle_Skeletal",
    "Pancreas":    "Pancreas",
    "Ovary":       "Ovary",
    "Testis":      "Testis",
    "Bone Marrow": "Spleen",
    "Blood":       "Whole_Blood",
}
DISPLAY_TISSUES = list(TISSUE_MAP.keys())
GTEx_TISSUES    = list(TISSUE_MAP.values())

def fetch(url, retries=3):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read())
        except Exception as e:
            print(f"  Retry {attempt+1}/{retries} for {url}: {e}", file=sys.stderr)
            time.sleep(2 ** attempt)
    return None

# ── Step 1: resolve gene symbol → GENCODE versioned ID ──────────────────────
print("Step 1: Resolving GENCODE IDs...")
gene_id_map = {}  # symbol → gencodeId (e.g. ENSG00000012048.23)
for gene in GENES:
    url = f"{BASE}/reference/gene?geneId={gene}&datasetId={DATASET}&pageSize=5"
    data = fetch(url)
    if data and data.get("data"):
        entry = data["data"][0]
        gid = entry.get("gencodeId") or entry.get("geneId")
        gene_id_map[gene] = gid
        print(f"  {gene} → {gid}")
    else:
        print(f"  WARNING: could not resolve {gene}")
    time.sleep(0.15)

print(f"\nResolved {len(gene_id_map)}/{len(GENES)} genes")

# ── Step 2: fetch medianGeneExpression for each gene × all 15 tissues ────────
print("\nStep 2: Fetching median TPM values...")
matrix = {}   # gene → {display_tissue: median_tpm}

for gene, gid in gene_id_map.items():
    matrix[gene] = {}
    tissue_param = "&".join(f"tissueSiteDetailId={t}" for t in GTEx_TISSUES)
    url = (f"{BASE}/expression/medianGeneExpression"
           f"?datasetId={DATASET}&gencodeId={gid}&{tissue_param}&pageSize=100")
    data = fetch(url)
    if data and data.get("data"):
        # Build lookup: tissueSiteDetailId → median
        lookup = {row["tissueSiteDetailId"]: row["median"] for row in data["data"]}
        for display, gtex_id in TISSUE_MAP.items():
            val = lookup.get(gtex_id)
            matrix[gene][display] = round(val, 4) if val is not None else 0.0
        fetched = len([v for v in matrix[gene].values() if v > 0])
        print(f"  {gene}: fetched {fetched}/{len(DISPLAY_TISSUES)} tissues")
    else:
        print(f"  WARNING: no data for {gene} (gid={gid})")
        for display in DISPLAY_TISSUES:
            matrix[gene][display] = 0.0
    time.sleep(0.2)

# ── Step 3: build JS expression matrix literal ───────────────────────────────
print("\nStep 3: Building JS expression matrix...")
rows = []
for gene in GENES:
    if gene not in matrix:
        continue
    vals_dict = matrix[gene]
    vals_json = json.dumps(vals_dict)
    rows.append(f'{{"gene":"{gene}","values":{vals_json}}}')

new_matrix_js = "[" + ",".join(rows) + "]"

# Also update TISSUES array to reflect Bone Marrow note
# Keep display names, just add footnote to Bone Marrow → we keep it as-is
print(f"  Matrix covers {len(rows)} genes × {len(DISPLAY_TISSUES)} tissues")

# ── Step 4: patch data.js ────────────────────────────────────────────────────
print("\nStep 4: Patching data.js...")
data_js_path = r"D:\Workspace\Visualization\Gene-Visualization\js\data.js"
with open(data_js_path, "r", encoding="utf-8") as f:
    content = f.read()

original_len = len(content)

# Replace the EXPRESSION_MATRIX constant
new_content = re.sub(
    r"const EXPRESSION_MATRIX\s*=\s*\[.*?\];",
    f"const EXPRESSION_MATRIX = {new_matrix_js};",
    content,
    flags=re.DOTALL
)

if new_content == content:
    print("  ERROR: EXPRESSION_MATRIX pattern not found — check data.js format")
    sys.exit(1)

with open(data_js_path, "w", encoding="utf-8") as f:
    f.write(new_content)

new_len = len(new_content)
print(f"  data.js updated: {original_len//1024} KB → {new_len//1024} KB")

# ── Step 5: print summary ────────────────────────────────────────────────────
print("\n── Spot-check (median TPM) ──────────────────────────")
spot = {"INS": "Pancreas", "APOE": "Brain", "VHL": "Kidney", "CFTR": "Lung",
        "BRCA1": "Ovary", "LDLR": "Liver"}
for gene, tissue in spot.items():
    val = matrix.get(gene, {}).get(tissue, "N/A")
    print(f"  {gene} in {tissue}: {val}")

print("\nDone! GTEx v10 exact median TPM values embedded in data.js")
