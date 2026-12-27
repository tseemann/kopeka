#!/usr/bin/env bash
set -euo pipefail

BIN="${1:-./kopeka}"
TMPDIR="$(mktemp -d "${TMPDIR:-/tmp}/kopeka_test.XXXXXX")"
trap 'rm -rf "$TMPDIR"' EXIT

echo "[test] Binary: $BIN"
"$BIN" -V
"$BIN" --citation >/dev/null
HELP_SHORT="$("$BIN" -h 2>&1)"
HELP_LONG="$("$BIN" -H 2>&1)"
grep -q -- "--fast" <<< "$HELP_SHORT"
grep -q -- "--help-long" <<< "$HELP_SHORT"
grep -q -- "--no-plasmid-rescue" <<< "$HELP_LONG"
grep -q -- "--no-rotate" <<< "$HELP_LONG"

echo "[test] Generating simulated 120 kb circular chromosome + 4.5 kb circular plasmid (with minus-strand repA)..."
python3 - "$TMPDIR/reads.fastq.gz" << 'EOF'
import gzip, random, sys

out_fq = sys.argv[1]
rng = random.Random(12345)
bases = "ACGT"
comp = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(comp)[::-1]

CODON = {
    'A':'GCT','R':'CGT','N':'AAT','D':'GAT','C':'TGT','Q':'CAA','E':'GAA','G':'GGT',
    'H':'CAT','I':'ATT','L':'CTG','K':'AAA','M':'ATG','F':'TTT','P':'CCG','S':'TCT',
    'T':'ACT','W':'TGG','Y':'TAT','V':'GTT'
}
REPA_AA = (
    "MSELVVFKANELAISRYDLTEHETKLILCCVALLNPTIENPTRKERTVSFTYNQYAQMMNISRENAYGVLAKATRELMTR"
    "TVEIRNPLVKGFEIFQWTNYAKFSSEKLELVFSEEILPYLFQLKKFIKYNLEHVKSFENKYSMRIYEWLLKELTQKKTHK"
    "ANIEISLDEFKFMLMLENNYHEFKRLNQWVLKPISKDLNTYSNMKLVVDKRGRPTDTLIFQVELDRQMDLVTELENNQIK"
    "MNGDKIPTTITSDSYLHNGLRKTLHDALTAKIQLTSFEAKFLSDMQSKYDLNGSFSWLTQKQRTTLENILAKYGRI"
)

def rand_seq(n):
    return "".join(rng.choices(bases, k=n))

def mutate(s, sub_p=0.006, indel_p=0.004):
    out = []
    for c in s:
        r = rng.random()
        if r < sub_p:
            out.append(rng.choice([b for b in bases if b != c]))
        elif r < sub_p + indel_p * 0.5:
            continue
        elif r < sub_p + indel_p:
            out.append(c)
            out.append(rng.choice(bases))
        else:
            out.append(c)
    return "".join(out)

chr_seq = rand_seq(120_000)
# Embed repA on the minus strand of the 4.5 kb circular plasmid to test revcomp + rotation
repa_dna = "".join(CODON[a] for a in REPA_AA) + "TAA"
pls_seq = rand_seq(1800) + rc(repa_dna) + rand_seq(4500 - 1800 - len(repa_dna))
assert len(pls_seq) == 4500

chr_dbl = chr_seq + chr_seq
pls_dbl = pls_seq + pls_seq

with gzip.open(out_fq, "wt", compresslevel=1) as f:
    rid = 0
    # ~40x chromosome in 8-12 kb reads (Q20)
    for _ in range(480):
        L = rng.randint(8000, 12000)
        pos = rng.randint(0, len(chr_seq) - 1)
        s = chr_dbl[pos:pos + L]
        if rng.random() < 0.5: s = rc(s)
        s = mutate(s)
        f.write(f"@chr_{rid}\n{s}\n+\n" + ("5" * len(s)) + "\n")
        rid += 1
    # ~60x plasmid in 3.5-5 kb reads (Q20)
    for _ in range(70):
        L = rng.randint(3500, 5000)
        pos = rng.randint(0, len(pls_seq) - 1)
        s = pls_dbl[pos:pos + L]
        if rng.random() < 0.5: s = rc(s)
        s = mutate(s)
        f.write(f"@pls_{rid}\n{s}\n+\n" + ("5" * len(s)) + "\n")
        rid += 1
EOF

echo "[test] 1/3 Running default mode..."
"$BIN" -j 4 -g 0.12 -o "$TMPDIR/out_default" "$TMPDIR/reads.fastq.gz"

python3 - "$TMPDIR/out_default" << 'EOF'
import json, os, sys

d = sys.argv[1]
for fn in ("contigs.fna", "contigs.gfa", "contigs.json"):
    p = os.path.join(d, fn)
    assert os.path.exists(p) and os.path.getsize(p) > 0, f"Missing {p}"

with open(os.path.join(d, "contigs.json")) as f:
    j = json.load(f)

assert j["tool"]["name"] == "kopeka"
assert j["settings"]["fast_mode"] is False
assert j["assembly"]["contigs"] == 2, f"Expected 2 contigs, got {j['assembly']['contigs']}"
assert j["assembly"]["circular_contigs"] == 2, f"Expected 2 circular contigs: {j['assembly']}"
assert 119_500 <= j["assembly"]["max_bp"] <= 120_500, f"Unexpected chr len: {j['assembly']['max_bp']}"
assert 4_450 <= j["assembly"]["min_bp"] <= 4_550, f"Unexpected plasmid len: {j['assembly']['min_bp']}"
assert j["rotation"]["enabled"] is True
assert j["rotation"]["rotated_contigs"] >= 1, f"Expected repA plasmid rotation: {j['rotation']}"
assert any(c["gene"] == "repA" for c in j["rotation"]["contigs"]), f"Expected repA hit: {j['rotation']}"

# Verify rotated plasmid starts with ATG
with open(os.path.join(d, "contigs.fna")) as f:
    hdr, seq = None, []
    recs = {}
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if hdr: recs[hdr] = "".join(seq)
            hdr, seq = line, []
        else:
            seq.append(line)
    if hdr: recs[hdr] = "".join(seq)
rot_recs = [(h, s) for h, s in recs.items() if "rotated=repA" in h]
assert len(rot_recs) == 1 and rot_recs[0][1].startswith("ATG"), f"Rotated plasmid did not start with ATG: {rot_recs[0][0] if rot_recs else None}"

with open(os.path.join(d, "contigs.gfa")) as f:
    gfa_lines = [l.strip() for l in f if l.strip()]
assert gfa_lines[0].startswith("H\tVN:Z:1.0")
assert any(l.startswith("S\t") for l in gfa_lines)
print(f"[test] Default OK: {j['assembly']['contigs']} contigs (2 circular), rotated={j['rotation']['contigs'][0]['gene']} (ATG)")
EOF

echo "[test] 2/3 Running --fast mode..."
"$BIN" -j 4 -g 0.12 --fast -o "$TMPDIR/out_fast" "$TMPDIR/reads.fastq.gz"

python3 - "$TMPDIR/out_fast" << 'EOF'
import json, os, sys
with open(os.path.join(sys.argv[1], "contigs.json")) as f:
    j = json.load(f)
assert j["settings"]["fast_mode"] is True
assert j["polishing"]["rounds"] == 1
assert j["plasmid_rescue"]["enabled"] is False
assert j["rotation"]["enabled"] is True
assert 119_500 <= j["assembly"]["max_bp"] <= 120_500
print(f"[test] --fast OK: {j['assembly']['contigs']} contigs, rounds=1, rotate=enabled")
EOF

echo "[test] 3/3 Running --no-polish --no-rotate mode..."
"$BIN" -j 4 -g 0.12 --no-polish --no-rotate -o "$TMPDIR/out_nopol" "$TMPDIR/reads.fastq.gz"

python3 - "$TMPDIR/out_nopol" << 'EOF'
import json, os, sys
with open(os.path.join(sys.argv[1], "contigs.json")) as f:
    j = json.load(f)
assert j["polishing"]["rounds"] == 0
assert j["rotation"]["enabled"] is False
assert j["rotation"]["rotated_contigs"] == 0
print("[test] --no-polish --no-rotate OK")
EOF

echo "[test] All tests passed!"
