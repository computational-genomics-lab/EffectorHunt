"""Synthetic families for SOFTWARE tests only. No biological claim rests on these."""
import random, sys
from pathlib import Path
AA = "ACDEFGHIKLMNPQRSTVWY"
rng = random.Random(7)
def rnd(n): return "".join(rng.choice(AA) for _ in range(n))
def mutate(s, rate, keep=()):
    s = list(s)
    for i in range(len(s)):
        if i not in keep and rng.random() < rate: s[i] = rng.choice(AA)
    return "".join(s)
def fam_anc():
    sp = "M" + "".join(rng.choice("LAVIF") for _ in range(20))
    return sp + rnd(22) + "RSLR" + rnd(8) + "DEER" + rnd(110)   # RXLR at 44
MOTIF = set(range(43, 47)) | {0}   # keep M1 so getorf -find 1 sees the start
out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
fams = [fam_anc() for _ in range(3)]
def w(name, recs):
    with open(out / name, "w") as fh:
        for k, v in recs: fh.write(f">{k}\n{v}\n")
seeds, pool, target, truth, motifless = [], [], [], [], []
for f, anc in enumerate(fams):
    for i in range(10): seeds.append((f"f{f}_seed{i}", mutate(anc, 0.03, MOTIF)))
    for i, r in enumerate([0.25]*15 + [0.40]*15 + [0.55]*10):  # gradient for iteration
        pool.append((f"f{f}_pool{i}_d{int(r*100)}", mutate(anc, r, MOTIF)))
    for i, r in enumerate([0.30]*6 + [0.45]*6 + [0.55]*6):
        s = mutate(anc, r, MOTIF); target.append((f"f{f}_tgt{i}_d{int(r*100)}", s)); truth.append(f"f{f}_tgt{i}_d{int(r*100)}")
    for i in range(3):   # motif-less members: called, never recruited
        s = mutate(anc, 0.30, MOTIF); s = s[:43] + "GSGS" + s[47:]
        target.append((f"f{f}_nomotif{i}", s)); truth.append(f"f{f}_nomotif{i}"); motifless.append(f"f{f}_nomotif{i}")
pool += [(f"bg_pool{i}", rnd(rng.randint(80, 400))) for i in range(2000)]
pool += seeds
target += [(f"bg_tgt{i}", rnd(rng.randint(80, 400))) for i in range(1500)]
w("seeds.faa", seeds); w("pool.faa", pool); w("target.faa", target)
(out / "truth.ids").write_text("\n".join(truth) + "\n")
(out / "motifless.ids").write_text("\n".join(motifless) + "\n")
# genome: embed 6 truth ORFs (back-translated) in random DNA, both strands
codon = {a: c for a, c in zip(AA, ["GCT","TGT","GAT","GAA","TTT","GGT","CAT","ATT","AAA","CTG","ATG","AAT","CCG","CAG","CGT","AGC","ACC","GTG","TGG","TAT"])}
def rc(s): return s[::-1].translate(str.maketrans("ACGT","TGCA"))
def rdna(n): return "".join(rng.choice("ACGT") for _ in range(n)).replace("ATG","ACG")
contig = rdna(3000)
emb = []
for k, v in target[:6]:
    orf = "".join(codon[a] for a in v) + "TAA"
    if len(emb) % 2: orf = rc(orf)
    contig += orf + rdna(1500); emb.append(k)
(out / "genome.fna").write_text(">contig1\n" + contig + "\n")
(out / "genome_truth.ids").write_text("\n".join(emb) + "\n")
print("seeds", len(seeds), "pool", len(pool), "target", len(target), "truth", len(truth))
