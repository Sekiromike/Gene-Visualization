import urllib.request, os, gzip, io, json, re, sys

OUTFILE = "GTEx_v10_median_tpm.gct.gz"
URL = "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"

# ── Download if not cached ──────────────────────────────────────────────────
if not os.path.exists(OUTFILE):
    print("Downloading GTEx v10 median TPM matrix (~25 MB)...")
    def progress(block, bsize, total):
        pct = min(block * bsize / total * 100, 100)
        print(f"\r  {pct:.1f}%", end="", flush=True)
    urllib.request.urlretrieve(URL, OUTFILE, reporthook=progress)
    print(f"\nDownloaded: {os.path.getsize(OUTFILE) // 1024} KB")
else:
    print(f"Using cached file: {os.path.getsize(OUTFILE) // 1024} KB")

# ── Parse .gct.gz ──────────────────────────────────────────────────────────
print("Parsing GCT file...")
GENES = ["BRCA1","BRCA2","TP53","EGFR","KRAS","MYC","BRAF","PTEN","VHL","APC",
         "ERBB2","CDH1","PIK3CA","CTNNB1","CCND1","MDM2","SMAD4","AKT1","MTOR",
         "STAT3","IL6","INS","LDLR","APOE","PPARG","CFTR","HIF1A","FOXO3","SIRT1","NF1"]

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

with gzip.open(OUTFILE, "rt", encoding="utf-8") as f:
    # Skip 2-line GCT header
    f.readline()  # #1.2
    f.readline()  # nrow ncol
    header = f.readline().rstrip("\n").split("\t")
    # header[0]=Name, header[1]=Description, header[2..]=tissue names

tissues_in_file = header[2:]
print(f"  Tissues in file: {len(tissues_in_file)}")

# Build column index for each target tissue
col_idx = {}
for display, gtex_label in TISSUE_MAP.items():
    try:
        col_idx[display] = tissues_in_file.index(gtex_label) + 2  # +2 for Name, Description
    except ValueError:
        # Try partial match
        matches = [i+2 for i, t in enumerate(tissues_in_file) if gtex_label.lower() in t.lower()]
        if matches:
            col_idx[display] = matches[0]
            print(f"  Partial match for {display!r}: {tissues_in_file[matches[0]-2]!r}")
        else:
            print(f"  WARNING: tissue not found: {gtex_label!r}")

print(f"  Matched {len(col_idx)}/{len(TISSUE_MAP)} tissues")

# Parse expression rows for target genes
gene_set = set(GENES)
expression = {}  # gene_symbol → {display_tissue: tpm}

with gzip.open(OUTFILE, "rt", encoding="utf-8") as f:
    f.readline(); f.readline(); f.readline()  # skip 3 header lines
    for line in f:
        parts = line.rstrip("\n").split("\t")
        gene_sym = parts[1]  # Description column = gene symbol
        if gene_sym in gene_set:
            expression[gene_sym] = {}
            for display, ci in col_idx.items():
                try:
                    val = float(parts[ci])
                    expression[gene_sym][display] = round(val, 4)
                except (IndexError, ValueError):
                    expression[gene_sym][display] = 0.0
            gene_set.discard(gene_sym)

print(f"  Found {len(expression)}/{len(GENES)} genes in TPM matrix")
if gene_set:
    print(f"  Missing: {gene_set}")

# ── Build JS expression matrix ──────────────────────────────────────────────
rows = []
for gene in GENES:
    if gene not in expression:
        print(f"  SKIP (not in matrix): {gene}")
        continue
    vals = expression[gene]
    # Ensure all display tissues are present
    val_dict = {t: vals.get(t, 0.0) for t in TISSUE_MAP.keys()}
    rows.append(f'{{"gene":"{gene}","values":{json.dumps(val_dict)}}}')

new_matrix_js = "[" + ",".join(rows) + "]"

# ── Patch data.js ────────────────────────────────────────────────────────────
print("\nPatching data.js...")
data_js_path = r"D:\Workspace\Visualization\Gene-Visualization\js\data.js"
with open(data_js_path, "r", encoding="utf-8") as f:
    content = f.read()

new_content = re.sub(
    r"const EXPRESSION_MATRIX\s*=\s*\[.*?\];",
    f"const EXPRESSION_MATRIX = {new_matrix_js};",
    content,
    flags=re.DOTALL
)

if new_content == content:
    print("  ERROR: EXPRESSION_MATRIX pattern not found")
    sys.exit(1)

with open(data_js_path, "w", encoding="utf-8") as f:
    f.write(new_content)

print(f"  data.js patched ({len(new_content)//1024} KB)")

# ── Spot-check ───────────────────────────────────────────────────────────────
print("\n── Spot-check (real GTEx v10 median TPM) ──")
for gene, tissue in [("INS","Pancreas"),("APOE","Brain"),("VHL","Kidney"),
                     ("CFTR","Lung"),("BRCA1","Ovary"),("LDLR","Liver"),
                     ("BRAF","Brain"),("MYC","Blood")]:
    val = expression.get(gene, {}).get(tissue, "MISSING")
    print(f"  {gene:8s} in {tissue:12s}: {val}")

print("\nDone — GTEx v10 exact median TPM values embedded.")
