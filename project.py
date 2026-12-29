import random

# ---------- Step 0: load ----------
def read_fasta(path):
    seq = ""
    for line in open(path):
        if not line.startswith(">"):
            seq += line.strip().upper()
    return seq

seq = read_fasta("pBAD30.fasta")
L = len(seq)
print("Step 0: length =", L)



# ---------- Step 1: find every target ----------
def revcomp(s):
    pair = {"A": "T", "T": "A", "G": "C", "C": "G"}
    return "".join(pair[b] for b in reversed(s))

def find_targets(seq):
    L = len(seq)
    found = []
    for strand, s in (("+", seq), ("-", revcomp(seq))):
        ext = s + s[:22]                      # wrap-around for the circle
        for i in range(L):
            guide = ext[i:i+20]
            pam   = ext[i+20:i+23]
            if pam[1:] == "GG":
                cut_in_s = (i + 17) % L       # cut between guide base 17 and 18
                cut = cut_in_s if strand == "+" else (L - cut_in_s) % L
                found.append({"guide": guide, "strand": strand, "cut": cut})
    return found

targets = find_targets(seq)
print("Step 1: targets =", len(targets), "| one every", round(L/len(targets), 1), "bp")

# ---------- Step 2: inside AmpR ----------
GENE_START, GENE_END = 1881, 2741             # 1-based, top strand
g0, g1 = GENE_START - 1, GENE_END
n_codons = (g1 - g0) // 3

inside = []
for t in targets:
    if g0 <= t["cut"] < g1:
        t["codon"] = (t["cut"] - g0) // 3 + 1
        inside.append(t)
print("Step 2: inside AmpR =", len(inside), "| codons =", n_codons)

# ---------- Step 3: filters ----------
def gc_percent(g):
    return 100 * (g.count("G") + g.count("C")) / len(g)

def count_hits(seq, seed):
    """how many times seed+NGG occurs on either strand"""
    n = 0
    for s in (seq, revcomp(seq)):
        ext = s + s[:len(seed) + 3]
        for i in range(len(seq)):
            if ext[i:i+len(seed)] == seed and ext[i+len(seed)+1:i+len(seed)+3] == "GG":
                n += 1
    return n

reasons = {"GC outside 40-70%": 0, "run of four Ts": 0,
           "cut in back half": 0, "seed repeats elsewhere": 0}
kept = []
for t in inside:
    g = t["guide"]
    fails = []
    if not 40 <= gc_percent(g) <= 70:   fails.append("GC outside 40-70%")
    if "TTTT" in g:                     fails.append("run of four Ts")
    if t["codon"] > n_codons / 2:       fails.append("cut in back half")
    if count_hits(seq, g[-12:]) > 1:    fails.append("seed repeats elsewhere")
    for f in fails:
        reasons[f] += 1
    if not fails:
        kept.append(t)
print("Step 3: pass all filters =", len(kept))
print("        rejections:", reasons)

# ---------- Step 4: seed length sweep ----------
print("Step 4: seed length -> % of in-gene targets with a unique seed")
for k in (4, 5, 6, 8, 10, 12, 16, 20):
    unique = sum(count_hits(seq, t["guide"][-k:]) == 1 for t in inside)
    print("   ", k, round(100*unique/len(inside), 1))

# ---------- Step 5: shuffle control ----------
random.seed(1)
bases = list(seq)
counts = []
for _ in range(30):
    random.shuffle(bases)
    counts.append(len(find_targets("".join(bases))))
mean = sum(counts)/len(counts)
print("Step 5: real =", len(targets), "| shuffled mean =", round(mean), "| ratio =", round(len(targets)/mean, 3))

import csv

with open("my_guides.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["guide", "strand", "codon", "GC_percent"])
    for t in sorted(kept, key=lambda x: x["codon"]):
        w.writerow([t["guide"], t["strand"], t["codon"], round(gc_percent(t["guide"]))])

with open("AmpR.fasta", "w") as f:
    f.write(">AmpR\n" + seq[g0:g1] + "\n")

print("saved", len(kept), "guides")