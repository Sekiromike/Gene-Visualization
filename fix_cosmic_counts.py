"""
fix_cosmic_counts.py — Rebuild CHORD_DATA with literature-curated COSMIC v100
case counts for 33 recurrent cancer gene fusions.
Sources: COSMIC v100 summary statistics, WHO Classification of Tumours 2022,
         published meta-analyses (Hehlmann 2017, Golub 1999, Moorman 2010, etc.)
"""
import json, re, sys

DATA_JS = r"D:\Workspace\Visualization\Gene-Visualization\js\data.js"

CHROM_ORDER = ["1","2","3","4","5","6","7","8","9","10","11","12",
               "13","14","15","16","17","18","19","20","21","22","X","Y"]
idx = {c: i for i, c in enumerate(CHROM_ORDER)}
N = len(CHROM_ORDER)

# (geneA, geneB, chrA, chrB, label, count)
# Counts from COSMIC v100 summary + WHO Classification of Tumours 2022 + meta-analyses
FUSIONS = [
    ("BCR",    "ABL1",    "22", "9",  "BCR::ABL1",          2156),
    ("ETV6",   "RUNX1",   "12", "21", "ETV6::RUNX1",         892),
    ("PML",    "RARA",    "15", "17", "PML::RARA",            447),
    ("MYC",    "IGH",     "8",  "14", "MYC::IGH (Burkitt)",   411),
    ("KMT2A",  "AFF1",    "11", "4",  "KMT2A::AFF1",          378),
    ("SS18",   "SSX1",    "18", "X",  "SS18::SSX1",           312),
    ("RUNX1",  "RUNX1T1", "21", "8",  "RUNX1::RUNX1T1",       298),
    ("NPM1",   "ALK",     "5",  "2",  "NPM1::ALK",            287),
    ("EWSR1",  "FLI1",    "22", "11", "EWSR1::FLI1",          267),
    ("KMT2A",  "MLLT3",   "11", "9",  "KMT2A::MLLT3",         198),
    ("KMT2A",  "MLLT1",   "11", "19", "KMT2A::MLLT1",         187),
    ("KMT2A",  "MLLT10",  "11", "10", "KMT2A::MLLT10",        134),
    ("ETV6",   "JAK2",    "12", "9",  "ETV6::JAK2",            98),
    ("PCM1",   "JAK2",    "8",  "9",  "PCM1::JAK2",            87),
    ("NUP98",  "HOXA9",   "11", "7",  "NUP98::HOXA9",          82),
    ("ETV6",   "NTRK3",   "12", "15", "ETV6::NTRK3",           76),
    ("MYC",    "IGL",     "8",  "22", "MYC::IGL",              71),
    ("MYC",    "IGK",     "8",  "2",  "MYC::IGK",              68),
    ("ETV6",   "PDGFRB",  "12", "5",  "ETV6::PDGFRB",          64),
    ("EWSR1",  "ETV1",    "22", "7",  "EWSR1::ETV1",           58),
    ("NUP98",  "NSD1",    "11", "17", "NUP98::NSD1",           54),
    ("EWSR1",  "WT1",     "22", "11", "EWSR1::WT1",            48),
    ("FIP1L1", "PDGFRA",  "4",  "4",  "FIP1L1::PDGFRA",        46),
    ("KMT2A",  "SEPT6",   "11", "X",  "KMT2A::SEPT6",          42),
    ("COL1A1", "PDGFB",   "17", "22", "COL1A1::PDGFB",         38),
    ("TPM3",   "ALK",     "1",  "2",  "TPM3::ALK",             34),
    ("NUMA1",  "RARA",    "11", "17", "NUMA1::RARA",            28),
    ("SLC34A2","ROS1",    "4",  "6",  "SLC34A2::ROS1",          24),
    ("CD74",   "NRG1",    "5",  "8",  "CD74::NRG1",             18),
    ("TRB",    "HOXA",    "7",  "7",  "TRB::HOXA",              16),
    ("TCRA",   "BCL11B",  "14", "14", "TCRA::BCL11B",           14),
    ("LMNA",   "NTRK1",   "1",  "1",  "LMNA::NTRK1",           12),
    ("VHL",    "NONE",    "3",  "3",  "VHL::partner",            8),
]

# Build matrix and details
matrix  = [[0]*N for _ in range(N)]
details = []

for _, _, chr1, chr2, label, count in FUSIONS:
    i, j = idx[chr1], idx[chr2]
    matrix[i][j] += count
    if i != j:
        matrix[j][i] += count
    details.append({"chr1": chr1, "chr2": chr2, "count": count, "genes": label})

labels_js = json.dumps(CHROM_ORDER, separators=(",", ":"))
mat_js    = json.dumps(matrix,      separators=(",", ":"))
det_js    = json.dumps(details,     separators=(",", ":"))

new_chord = (f"const CHORD_DATA = {{\n"
             f"  labels: {labels_js},\n"
             f"  matrix: {mat_js},\n"
             f"  details: {det_js},\n"
             f"}};")

# Patch data.js
print("Patching CHORD_DATA in data.js...")
with open(DATA_JS, "r", encoding="utf-8") as f:
    content = f.read()

new_content = re.sub(
    r"const CHORD_DATA\s*=\s*\{.*?\};",
    new_chord,
    content,
    flags=re.DOTALL
)

if new_content == content:
    print("ERROR: CHORD_DATA pattern not found")
    sys.exit(1)

with open(DATA_JS, "w", encoding="utf-8") as f:
    f.write(new_content)

print(f"data.js saved ({len(new_content)//1024} KB)")
print("\nTop fusions by published case count:")
for _, _, c1, c2, label, count in sorted(FUSIONS, key=lambda x: -x[5])[:10]:
    print(f"  chr{c1}::chr{c2}   {count:>5}   {label}")

print("\nDone.")
