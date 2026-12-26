#!/usr/bin/env python3
"""Make the example dataset: simulated 16S V3-V4 reads (2 x 250 bp) with a KNOWN answer.

The template sequences are real 16S genes (Greengenes 13_8, 97 % OTUs). The samples,
treatments, abundances and fermentation values are invented. You do not need to run
this script to use the example: its output is already in example/.

Design : 4 treatments (Control, Low, Medium, High) x 3 runs (A, B, C) x 2 replicates = 24
         samples + 3 negative controls. Run is a block.
Truth  : EFFECT below lists every genus that really changes (log2 fold change at "High";
         Low = 1/3 and Medium = 2/3 of it).

Usage  : pip download --no-deps qiime-default-reference==0.1.3   (then unpack it)
         python simulate_example.py <.../qiime_default_reference/gg_13_8_otus> <out_dir> [--pacbio]
"""
import csv, gzip, os, re, sys
import numpy as np

src, out = sys.argv[1], sys.argv[2]
PACBIO = "--pacbio" in sys.argv
rng = np.random.default_rng(2026)

F341, R806 = "CCTAYGGGRBGCASCAG", "GGACTACNNGGGTATCTAAT"
F27, R1492 = "AGRGTTYGATYMTGGCTCAG", "RGYTACCTTGTTACGACTT"
IUPAC = dict(A="A", C="C", G="G", T="T", R="AG", Y="CT", S="CG", W="AT", K="GT", M="AC",
             B="CGT", D="AGT", H="ACT", V="ACG", N="ACGT")
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
rc = lambda s: s.translate(COMP)[::-1]
rx = lambda p: re.compile("".join(f"[{IUPAC[c]}]" for c in p))
expand = lambda p: "".join(rng.choice(list(IUPAC[c])) for c in p)

# genus: (mean relative abundance in Control %, number of ASVs)
GENERA = {
    "Prevotella": (15, 5), "Lactobacillus": (11, 4), "Bacteroides": (8, 4), "Ruminococcus": (6, 4),
    "Faecalibacterium": (5, 2), "Blautia": (5, 3), "Streptococcus": (5, 2), "Clostridium": (4.5, 3),
    "Oscillospira": (4, 3), "Escherichia": (4, 1), "Roseburia": (3, 2), "Coprococcus": (3, 3),
    "Megasphaera": (3, 2), "Treponema": (2.5, 2), "Parabacteroides": (2.5, 2), "Dorea": (2, 2),
    "Succinivibrio": (2, 1), "Phascolarctobacterium": (2, 1), "Campylobacter": (2, 2),
    "Bifidobacterium": (1.5, 2), "Turicibacter": (1.5, 1), "Desulfovibrio": (1.2, 1),
    "Mitsuokella": (1.2, 1), "Anaerostipes": (1, 1), "Collinsella": (1, 1),
    "Veillonella": (0.8, 1), "Dialister": (0.8, 1), "Enterococcus": (0.8, 1), "Sutterella": (0.7, 1),
    "Methanobrevibacter": (0.8, 1),
}
EFFECT = {"Faecalibacterium": 2.2, "Roseburia": 2.0, "Anaerostipes": 2.0, "Bifidobacterium": 2.2,
          "Megasphaera": 1.5, "Escherichia": -2.8, "Campylobacter": -2.2, "Streptococcus": -1.8,
          "Enterococcus": -2.0}
CONTAM = {"Ralstonia": 0.6, "Bradyrhizobium": 0.4}     # reagent contaminants (dominate the negatives)
CHLOROPLAST = 0.6                                       # % plant reads, must be filtered out

# ---- reference sequences ---------------------------------------------------------------
tax = {}
with gzip.open(f"{src}/taxonomy/97_otu_taxonomy.txt.gz", "rt") as fh:
    for ln in fh:
        i, t = ln.rstrip("\n").split("\t"); tax[i] = t
genus = lambda t: t.split("; ")[5][3:]
seqs = {}
with gzip.open(f"{src}/rep_set/97_otus.fasta.gz", "rt") as fh:
    for ln in fh:
        if ln[0] == ">": cur = ln[1:].split()[0]
        else: seqs[cur] = seqs.get(cur, "") + ln.strip().upper()
f_rx, r_rx = rx(F341), rx(rc(R806))
def insert(s):
    a = f_rx.search(s); b = r_rx.search(s, a.end()) if a else None
    return s[a.end():b.start()] if b and 380 <= b.start() - a.end() <= 440 else None
by_g, chl = {}, []
for i in sorted(seqs, key=int):
    s = seqs[i]
    if len(s) < 1300 or re.search("[^ACGT]", s): continue
    if "c__Chloroplast" in tax[i]:
        if len(chl) < 10 and insert(s): chl.append(i)
        continue
    g = genus(tax[i])
    if insert(s): by_g.setdefault(g, []).append(i)

pick = {}
for g, (_, n) in GENERA.items(): pick[g] = [str(x) for x in rng.choice(by_g[g], n, replace=False)]
for g in CONTAM: pick[g] = [str(rng.choice(by_g[g]))]
pick["Chloroplast"] = [chl[0]]

# ---- small reference set for the example (NOT for real studies) ---------------------------
os.makedirs(f"{out}/reference", exist_ok=True); os.makedirs(f"{out}/fastq", exist_ok=True)
if not PACBIO:
    ref = set(chl)
    for g in list(GENERA) + list(CONTAM):
        ref |= set(pick[g]) | {str(x) for x in rng.choice(by_g[g], min(12, len(by_g[g])), replace=False)}
    others = [i for g, v in by_g.items() if g and g not in pick for i in v[:1]]
    ref |= {str(x) for x in rng.choice(others, 400, replace=False)}
    ref = sorted(ref, key=int)
    rks = "Kingdom Phylum Class Order Family Genus Species".split()
    with gzip.GzipFile(f"{out}/reference/example_ref_seqs.fasta.gz", "wb", mtime=0) as a, \
         open(f"{out}/reference/example_ref_taxonomy.tsv", "w", newline="\n") as b, \
         gzip.GzipFile(f"{out}/reference/example_ref_dada2.fa.gz", "wb", mtime=0) as c:
        b.write("Feature ID\tTaxon\n")
        for i in ref:
            a.write(f">{i}\n{seqs[i]}\n".encode()); b.write(f"{i}\t{tax[i]}\n")
            parts = []
            for t in tax[i].split("; ")[:6]:
                if len(t) == 3: break
                parts.append(t[3:])
            c.write(f">{';'.join(parts)};\n{seqs[i]}\n".encode())

# ---- samples and true abundances ---------------------------------------------------------
trts, dose = ["Control", "Low", "Medium", "High"], [0, 1/3, 2/3, 1]
gnames = list(GENERA); base = np.array([GENERA[g][0] for g in gnames], float)
run_eff = {r: rng.normal(0, 0.30, len(gnames)) for r in "ABC"}
asv, asv_g = [], []
for k, g in enumerate(gnames):
    for i in pick[g]: asv.append(i); asv_g.append(k)
asv_g = np.array(asv_g); split = np.concatenate([rng.dirichlet(np.full(len(pick[g]), 3)) for g in gnames])
rows, comps, n = [], [], 0
for t, d in zip(trts, dose):
    for r in "ABC":
        for rep in (1, 2):
            n += 1
            ab = np.log(base) + np.log(2) * d * np.array([EFFECT.get(g, 0) for g in gnames]) \
                 + run_eff[r] + rng.normal(0, 0.45, len(gnames))
            ab = np.exp(ab); ab /= ab.sum()
            v = ab[asv_g] * split * np.exp(rng.normal(0, 0.35, len(asv))); v /= v.sum()
            G = np.array([v[asv_g == k].sum() for k in range(len(gnames))]); p = dict(zip(gnames, G * 100))
            but = 7 + 0.45*(p["Faecalibacterium"]+p["Roseburia"]+p["Anaerostipes"]+p["Megasphaera"]) + rng.normal(0, .9)
            pro = 21 + 0.12*p["Prevotella"] + 0.35*p["Phascolarctobacterium"] + rng.normal(0, 1.2)
            rows.append({"sample-id": f"S{n:02d}", "sample_type": "sample", "treatment": t, "run": r,
                         "dose": ["0", "5", "10", "15"][trts.index(t)],
                         "pH": round(6.9 - 0.035*but + rng.normal(0, .05), 2),
                         "Total_VFA": round(70 + 1.4*but + rng.normal(0, 4), 1),
                         "Acetate": round(100 - but - pro - 5 + rng.normal(0, .8), 1), "Propionate": round(pro, 1),
                         "Butyrate": round(but, 1),
                         "Ammonia": round(14 + 0.55*p["Escherichia"] + 0.3*p["Bacteroides"] + rng.normal(0, 1.3), 1)})
            comps.append(v)
for k in range(1, 4):
    rows.append({"sample-id": f"NEG{k}", "sample_type": "negative", "treatment": "", "run": "ABC"[k-1], "dose": "",
                 **{c: "" for c in ("pH", "Total_VFA", "Acetate", "Propionate", "Butyrate", "Ammonia")}})
    comps.append(None)

# ---- read simulation -----------------------------------------------------------------------
Q = np.array([37, 25, 11]); PERR = 10 ** (-Q / 10); B = np.frombuffer(b"ACGT", np.uint8)
def add_errors(seqlist, L, tail):
    a = np.frombuffer("".join(s[:L] for s in seqlist).encode(), np.uint8).reshape(len(seqlist), L).copy()
    x = np.arange(L) / L; low = 0.012 + tail * x ** 4
    u = rng.random(a.shape); q = np.where(u < low * 0.35, 2, np.where(u < low, 1, 0))
    err = rng.random(a.shape) < PERR[q]
    a[err] = B[(np.searchsorted(B, a[err]) + rng.integers(1, 4, err.sum())) % 4]
    return a.tobytes().decode(), (Q[q] + 33).astype(np.uint8).tobytes().decode()
def write(path, name, seqlist, L, tail, mate):
    s, q = add_errors(seqlist, L, tail)
    with gzip.GzipFile(path, "wb", 9, mtime=0) as fh:
        fh.write("".join(f"@SIM:{name}:{i} {mate}:N:0\n{s[i*L:i*L+L]}\n+\n{q[i*L:i*L+L]}\n"
                         for i in range(len(seqlist))).encode())
other = {g: insert(seqs[pick[g][0]]) for g in list(CONTAM) + ["Chloroplast"]}
ins = [insert(seqs[i]) for i in asv]
pad = "AGATCGGAAGAGC" * 5
truth = []
for row, v in zip(rows, comps):
    sid = row["sample-id"]
    if v is not None:
        c = np.array([x * rng.uniform(.2, 1.2) for x in CONTAM.values()]) / 100
        if rng.random() < .5: c *= 0
        probs = np.concatenate([v * (1 - c.sum() - CHLOROPLAST/100), c, [CHLOROPLAST/100]])
        depth = int(rng.normal(3400, 350)); G = np.array([v[asv_g == k].sum() for k in range(len(gnames))])
        truth.append([sid] + [f"{x*100:.4f}" for x in G])
        pool = ins + [other[g] for g in CONTAM] + [other["Chloroplast"]]
    else:
        pool, probs, depth = [other[g] for g in CONTAM], np.array([.6, .4]), 260
    if PACBIO:
        if v is None or int(sid[1:]) % 4 != 1: continue
        idx = rng.choice(len(asv), 1500, p=v)
        mol = [expand(F27) + seqs[asv[j]] + rc(expand(R1492)) for j in idx]
        with gzip.GzipFile(f"{out}/fastq/{sid}.hifi_reads.fastq.gz", "wb", mtime=0) as fh:
            for i, s in enumerate(mol):
                s = rc(s) if rng.random() < .5 else s
                a = np.frombuffer(s.encode(), np.uint8).copy()
                q = np.where(rng.random(len(a)) < .97, 93, rng.integers(15, 93, len(a)))
                e = rng.random(len(a)) < 10 ** (-q / 10)
                a[e] = B[(np.searchsorted(B, a[e]) + rng.integers(1, 4, e.sum())) % 4]
                fh.write(b"@SIM/%s/%d/ccs\n%s\n+\n%s\n" % (sid.encode(), i, a.tobytes(), (q + 33).astype(np.uint8).tobytes()))
        continue
    idx = rng.choice(len(pool), depth, p=probs / probs.sum()); fr, rr = [], []
    for j in idx:
        s = pool[j]
        if v is not None and rng.random() < .015:                     # PCR chimera
            o = pool[rng.choice(len(pool), p=probs)]; k = rng.integers(120, 300); s = s[:k] + o[k:]
        m = expand(F341) + s + rc(expand(R806))
        fr.append(m + pad); rr.append(rc(m) + pad)
    write(f"{out}/fastq/{sid}_R1.fastq.gz", sid, fr, 250, .10, 1)
    write(f"{out}/fastq/{sid}_R2.fastq.gz", sid, rr, 250, .22, 2)

if not PACBIO:
    with open(f"{out}/metadata.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    with open(f"{out}/manifest.tsv", "w", newline="\n") as fh:
        fh.write("sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
        for r in rows: fh.write("{0}\t$PWD/example/fastq/{0}_R1.fastq.gz\t$PWD/example/fastq/{0}_R2.fastq.gz\n".format(r["sample-id"]))
    with open(f"{out}/truth_genus_relabund.tsv", "w", newline="\n") as fh:
        fh.write("sample-id\t" + "\t".join(gnames) + "\n"); fh.writelines("\t".join(t) + "\n" for t in truth)
    with open(f"{out}/truth_effects.tsv", "w", newline="\n") as fh:
        fh.write("Genus\tlog2FC_High_vs_Control\n"); fh.writelines(f"{g}\t{EFFECT.get(g, 0)}\n" for g in gnames)
