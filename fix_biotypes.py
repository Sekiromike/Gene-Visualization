"""
fix_biotypes.py — Query Ensembl REST API for real gene biotypes for all 2901 genes
and patch data.js. Maps to 4 categories: protein_coding, miRNA, lncRNA, pseudogene.
"""
import urllib.request, json, re, time, sys

DATA_JS = r"D:\Workspace\Visualization\Gene-Visualization\js\data.js"
BATCH   = 200   # Ensembl allows up to 1000 per POST
SLEEP   = 0.15  # rate-limit pause between batches

BIOTYPE_MAP = {
    # lncRNA family
    "lncRNA": "lncRNA", "antisense": "lncRNA", "antisense_RNA": "lncRNA",
    "sense_intronic": "lncRNA", "sense_overlapping": "lncRNA",
    "bidirectional_promoter_lncRNA": "lncRNA", "macro_lncRNA": "lncRNA",
    "non_coding": "lncRNA",
    # miRNA / small RNA
    "miRNA": "miRNA", "snoRNA": "snoRNA", "snRNA": "snRNA", "rRNA": "rRNA",
    "scRNA": "ncRNA", "scaRNA": "ncRNA", "ribozyme": "ncRNA",
    "vaultRNA": "ncRNA", "sRNA": "ncRNA", "misc_RNA": "ncRNA",
    "Mt_rRNA": "rRNA", "Mt_tRNA": "ncRNA",
    # pseudogene family
    "pseudogene": "pseudogene", "processed_pseudogene": "pseudogene",
    "unprocessed_pseudogene": "pseudogene", "transcribed_processed_pseudogene": "pseudogene",
    "transcribed_unprocessed_pseudogene": "pseudogene",
    "transcribed_unitary_pseudogene": "pseudogene",
    "translated_processed_pseudogene": "pseudogene",
    "polymorphic_pseudogene": "pseudogene", "unitary_pseudogene": "pseudogene",
    "IG_pseudogene": "pseudogene", "TR_pseudogene": "pseudogene",
    # protein-coding family
    "protein_coding": "protein_coding", "IG_C_gene": "protein_coding",
    "IG_D_gene": "protein_coding", "IG_J_gene": "protein_coding",
    "IG_V_gene": "protein_coding", "TR_C_gene": "protein_coding",
    "TR_D_gene": "protein_coding", "TR_J_gene": "protein_coding",
    "TR_V_gene": "protein_coding", "IG_LV_gene": "protein_coding",
    "TEC": "protein_coding",
}

def canonical(biotype):
    return BIOTYPE_MAP.get(biotype, "protein_coding")

# ── Load data.js ─────────────────────────────────────────────────────────────
print("Loading data.js...")
with open(DATA_JS, "r", encoding="utf-8") as f:
    content = f.read()

# ── Extract all unique gene names ─────────────────────────────────────────────
all_names = list(dict.fromkeys(re.findall(r'"name":"([^"]+)"', content)))
# Filter to only gene entries (exclude chromosome IDs, tissue names, etc.)
gene_names = [n for n in all_names if not n.startswith("chr") and len(n) > 1]
gene_names = list(dict.fromkeys(gene_names))  # deduplicate, preserve order
print(f"Unique gene symbols to look up: {len(gene_names)}")

# ── Batch query Ensembl ───────────────────────────────────────────────────────
biotype_cache = {}  # symbol → canonical biotype
errors = 0

for i in range(0, len(gene_names), BATCH):
    batch = gene_names[i:i+BATCH]
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"
    payload = json.dumps({"symbols": batch}).encode()
    req = urllib.request.Request(url, data=payload,
          headers={"Content-Type": "application/json", "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            result = json.loads(r.read())
        for sym, info in result.items():
            if info:
                biotype_cache[sym] = canonical(info.get("biotype", "protein_coding"))
        pct = min((i + len(batch)) / len(gene_names) * 100, 100)
        hits = len([v for v in biotype_cache.values()])
        print(f"  Batch {i//BATCH+1}: {pct:.0f}% done, {hits} resolved")
    except Exception as e:
        print(f"  ERROR batch {i//BATCH+1}: {e}", file=sys.stderr)
        errors += 1
    time.sleep(SLEEP)

print(f"\nResolved {len(biotype_cache)} symbols ({errors} batch errors)")

# ── Count biotype distribution ────────────────────────────────────────────────
from collections import Counter
dist = Counter(biotype_cache.values())
print(f"Biotype distribution: {dict(dist)}")

# ── Patch data.js — replace "type":"protein_coding" where we have a real type ──
print("\nPatching data.js gene type fields...")

changes = 0
GENE_PAT = re.compile(
    r'"name":"([^"]+)","chr":"([^"]+)","start":(\d+),"end":(\d+),"strand":"([+-])","type":"([^"]+)"'
)

def replacer(m):
    global changes
    sym, chrom, start, end, strand, current = m.groups()
    correct = biotype_cache.get(sym, current)
    if correct != current:
        changes += 1
    return f'"name":"{sym}","chr":"{chrom}","start":{start},"end":{end},"strand":"{strand}","type":"{correct}"'

new_content = GENE_PAT.sub(replacer, content)

print(f"  Type field changes applied: {changes}")

with open(DATA_JS, "w", encoding="utf-8") as f:
    f.write(new_content)
print(f"  data.js saved ({len(new_content)//1024} KB)")

# ── Spot-check ────────────────────────────────────────────────────────────────
print("\n── Spot-check biotypes ──")
for sym in ["MIR155","LINC00102","BRCA1","TSPY1","LOC101928201","USP9Y","RNA28SN5"]:
    bt = biotype_cache.get(sym, "NOT FOUND")
    m = re.search(
        rf'"name":"{re.escape(sym)}","chr":"[^"]+","start":\d+,"end":\d+,"strand":"[+-]","type":"([^"]+)"',
        new_content)
    in_file = m.group(1) if m else "not in file"
    print(f"  {sym:25s} → API:{bt:18s}  in file:{in_file}")
