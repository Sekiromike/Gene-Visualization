import re
from collections import Counter

with open('js/data.js', 'r', encoding='utf-8') as f:
    content = f.read()

print("=== DATA AUDIT ===\n")

# 1. Cytobands
bands = len(re.findall(r'"stain"', content))
print(f"Cytobands:  {bands}")

# 2. Gene count and types
genes = len(re.findall(r'"strand"', content))
types = Counter(re.findall(r'"type":"([^"]+)"', content))
print(f"Genes:      {genes}")
print(f"Gene types: {dict(types)}")

# 3. GWAS
snp_ids = re.findall(r'"snpId":"([^"]+)"', content)
print(f"\nGWAS SNPs:  {len(snp_ids)} (sample: {snp_ids[:3]})")

# 4. Chord/COSMIC details
details = re.findall(r'"genes":"([^"]+)"', content)
print(f"\nCOSMIC fusions: {len(details)}")
print(f"  Sample: {details[:5]}")

# Check if matrix values look estimated (round numbers) or real
chord_match = re.search(r'matrix:\s*\[(.{0,300})', content, re.DOTALL)
if chord_match:
    vals = re.findall(r'\b(\d+)\b', chord_match.group(1))
    rounded = [v for v in vals if int(v) % 5 == 0 and int(v) > 0]
    print(f"  Matrix values (sample): {vals[:20]}")
    print(f"  Values divisible by 5: {len(rounded)}/{len(vals)} (high = likely estimated)")

# 5. Expression matrix - check INS pancreas (should be ~2899 if real)
ins_match = re.search(r'"INS","values":\{([^}]+)\}', content)
if ins_match:
    print(f"\nINS expression: {ins_match.group(1)}")
apoe_match = re.search(r'"APOE","values":\{([^}]+)\}', content)
if apoe_match:
    print(f"\nAPOE expression: {apoe_match.group(1)}")

# 6. Check gene biotype - are MIR/LINC genes correctly typed?
mir_types = re.findall(r'"name":"MIR[^"]+","chr"[^}]+"type":"([^"]+)"', content)
linc_types = re.findall(r'"name":"LINC[^"]+","chr"[^}]+"type":"([^"]+)"', content)
print(f"\nMiRNA gene types: {Counter(mir_types)}")
print(f"LINC gene types:  {Counter(linc_types)}")
