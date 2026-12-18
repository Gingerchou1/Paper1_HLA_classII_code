#!/usr/bin/env python3
"""hla_tools.py - helpers for the HLA feasibility pipeline (stage 1, Huang2023 donors).

Subcommands
  build-panel  IPD-IMGT/HLA hla.dat -> allele mRNA panel (UTR + exons + UTR), per-locus FASTA,
               segment table, k-mer reference for read extraction
  region       GRCh38 chr6 FASTA + Ensembl GTF -> MHC-region FASTA and Cell Ranger 3.0-like GTF
  simulate     simulate 10x 3'-like reads from full-length alleles (in-silico capture test)
  panel-best   per read, best-scoring locus across per-locus bowtie2 SAM files
  summarize    per-donor tables (assignment audit, coverage, typing) and feasibility checks

Everything is plain Python 3 (pandas only for summarize).
"""
import argparse, gzip, json, os, random, re, sys
from collections import defaultdict, Counter

CLASS2_LOCI = ["DRA", "DRB1", "DRB3", "DRB4", "DRB5", "DRBps", "DQA1", "DQA2", "DQB1", "DQB2",
               "DPA1", "DPB1", "DPA2", "DPB2", "DMA", "DMB", "DOA", "DOB"]
DRB_PSEUDO = {"DRB2", "DRB6", "DRB7", "DRB8", "DRB9"}
SIM_LOCI = ["DRA", "DRB1", "DRB3", "DRB4", "DRB5", "DQA1", "DQA2", "DQB1", "DQB2", "DPA1", "DPB1"]
# Cell Ranger GRCh38-3.0.0 (Ensembl 93) mkgtf biotype filter
CR_BIOTYPES = {"protein_coding", "lincRNA", "antisense", "IG_LV_gene", "IG_V_gene", "IG_V_pseudogene",
               "IG_D_gene", "IG_J_gene", "IG_J_pseudogene", "IG_C_gene", "IG_C_pseudogene", "TR_V_gene",
               "TR_V_pseudogene", "TR_D_gene", "TR_J_gene", "TR_J_pseudogene", "TR_C_gene"}
MHC_GRCH38 = ("6", 28510120, 33480577)   # GRC MHC region definition, 1-based inclusive


def opener(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def locus_of(gene):
    return "DRBps" if gene in DRB_PSEUDO else gene


# ----------------------------------------------------------------------------- hla.dat
def parse_hla_dat(path):
    """Yield dict(name, gene, seq, utr=[(s,e)], exons={n:(s,e)}, mol) from an EMBL-style hla.dat."""
    rec = None
    pending_exon = None
    in_seq = False
    with opener(path) as fh:
        for line in fh:
            tag = line[:2]
            if tag == "ID":
                rec = {"name": None, "gene": None, "seq": [], "utr": [], "exons": {}, "mol": None}
                pending_exon = None
                in_seq = False
            elif rec is None:
                continue
            elif tag == "DE" and rec["name"] is None:
                m = re.match(r"DE\s+(?:HLA-)?([A-Za-z0-9]+)\*([0-9A-Z:]+)", line)
                if m:
                    rec["gene"] = m.group(1)
                    rec["name"] = f"{m.group(1)}*{m.group(2)}"
            elif tag == "FT":
                body = line[5:].rstrip("\n")
                key = body[:16].strip()
                val = body[16:].strip()
                if key == "UTR":
                    s, e = [int(x.strip("<>")) for x in val.split("..")]
                    rec["utr"].append((s, e))
                elif key == "exon":
                    s, e = [int(x.strip("<>")) for x in val.split("..")]
                    pending_exon = (s, e)
                elif key == "" and pending_exon is not None and val.startswith("/number="):
                    n = val.split("=", 1)[1].strip('"')
                    rec["exons"][n] = pending_exon
                    pending_exon = None
                elif key == "" and val.startswith("/mol_type=") and rec["mol"] is None:
                    rec["mol"] = val.split("=", 1)[1].strip('"')
            elif tag == "SQ":
                in_seq = True
            elif line.startswith("//"):
                if rec and rec["name"]:
                    rec["seq"] = "".join(rec["seq"]).upper()
                    yield rec
                rec = None
                in_seq = False
            elif in_seq and line.startswith("     "):
                rec["seq"].append("".join(ch for ch in line if ch.isalpha()))


def exon_key(n):
    m = re.match(r"(\d+)", n)
    return (int(m.group(1)) if m else 999, n)


def build_mrna(rec):
    """Return (mrna, segments) where segments = [(label, start0, end0)] in mRNA coordinates."""
    if not rec["exons"]:
        return None, None
    ex = sorted(rec["exons"].items(), key=lambda kv: exon_key(kv[0]))
    first_start = ex[0][1][0]
    last_end = ex[-1][1][1]
    utr5 = [u for u in rec["utr"] if u[1] < first_start]
    utr3 = [u for u in rec["utr"] if u[0] > last_end]
    parts, segs, pos = [], [], 0
    seq = rec["seq"]

    def add(label, s, e):
        nonlocal pos
        piece = seq[s - 1:e]
        if not piece:
            return
        parts.append(piece)
        segs.append((label, pos, pos + len(piece)))
        pos += len(piece)

    if utr5:
        add("UTR5", utr5[0][0], utr5[0][1])
    for n, (s, e) in ex:
        add("E" + n, s, e)
    if utr3:
        add("UTR3", utr3[0][0], utr3[0][1])
    return "".join(parts), segs


def write_fasta(fh, name, seq, width=80):
    fh.write(">" + name + "\n")
    for i in range(0, len(seq), width):
        fh.write(seq[i:i + width] + "\n")


def cmd_build_panel(a):
    os.makedirs(a.outdir, exist_ok=True)
    by_locus = defaultdict(dict)        # locus -> seq -> [alleles]
    seg_of = {}                          # representative id -> segments
    n_all = Counter(); n_full = Counter()
    kmer_out = open(os.path.join(a.outdir, "kmer_panel.fa"), "w")
    for rec in parse_hla_dat(a.hla_dat):
        mrna, segs = build_mrna(rec)
        if not mrna:
            continue
        gene = rec["gene"]
        n_all[gene] += 1
        has3 = any(lbl == "UTR3" for lbl, _, _ in segs)
        if has3:
            n_full[gene] += 1
        write_fasta(kmer_out, rec["name"].replace("*", "_").replace(":", "-"), mrna)
        loc = locus_of(gene)
        if loc in CLASS2_LOCI:
            d = by_locus[loc]
            if mrna not in d:
                d[mrna] = []
                seg_of[(loc, mrna)] = (segs, has3)
            d[mrna].append(rec["name"])
    kmer_out.close()
    seg_rows, info_rows = [], []
    os.makedirs(os.path.join(a.outdir, "loci"), exist_ok=True)
    for loc in CLASS2_LOCI:
        d = by_locus.get(loc, {})
        if not d:
            continue
        with open(os.path.join(a.outdir, "loci", loc + ".fa"), "w") as fh:
            for i, (seq, alleles) in enumerate(sorted(d.items(), key=lambda kv: kv[1][0])):
                rid = f"{loc}|{i}"
                segs, has3 = seg_of[(loc, seq)]
                write_fasta(fh, rid, seq)
                info_rows.append((rid, loc, alleles[0], len(alleles), "|".join(alleles[:50]), int(has3), len(seq)))
                for lbl, s, e in segs:
                    seg_rows.append((rid, lbl, s, e))
    with open(os.path.join(a.outdir, "panel_info.tsv"), "w") as fh:
        fh.write("ref_id\tlocus\tfirst_allele\tn_alleles\talleles\thas_utr3\tlength\n")
        for r in info_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(a.outdir, "panel_segments.tsv"), "w") as fh:
        fh.write("ref_id\tsegment\tstart0\tend0\n")
        for r in seg_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(a.outdir, "panel_counts.tsv"), "w") as fh:
        fh.write("gene\talleles\twith_utr3\n")
        for g in sorted(n_all):
            fh.write(f"{g}\t{n_all[g]}\t{n_full[g]}\n")
    print(f"[build-panel] {sum(n_all.values())} alleles; class II loci written: "
          + ", ".join(f"{l}={len(by_locus[l])}" for l in CLASS2_LOCI if l in by_locus))


# ----------------------------------------------------------------------------- GRCh38 region
def cmd_region(a):
    chrom, start, end = MHC_GRCH38
    # sequence
    seq = []
    take = False
    with opener(a.chr6_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                take = name in (chrom, "chr" + chrom)
                continue
            if take:
                seq.append(line.strip())
    s = "".join(seq)
    if len(s) < end:
        sys.exit(f"[region] chromosome {chrom} not found or too short in {a.chr6_fa} (len={len(s)})")
    region = s[start - 1:end].upper()
    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, "mhc.fa"), "w") as fh:
        write_fasta(fh, "MHC", region)
    # GTF: keep genes fully inside region with Cell Ranger biotypes; shift coordinates
    keep_genes = set()
    lines = []
    with opener(a.gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in (chrom, "chr" + chrom):
                continue
            gs, ge = int(f[3]), int(f[4])
            if gs < start or ge > end:
                continue
            attr = f[8]
            bt = re.search(r'gene_biotype "([^"]+)"', attr) or re.search(r'gene_type "([^"]+)"', attr)
            gid = re.search(r'gene_id "([^"]+)"', attr)
            if not bt or not gid or bt.group(1) not in CR_BIOTYPES:
                continue
            if f[2] == "gene":
                keep_genes.add(gid.group(1))
            f[0] = "MHC"
            f[3] = str(gs - start + 1)
            f[4] = str(ge - start + 1)
            lines.append((gid.group(1), "\t".join(f)))
    n = 0
    with open(os.path.join(a.outdir, "mhc.gtf"), "w") as fh:
        for gid, l in lines:
            if gid in keep_genes:
                fh.write(l + "\n"); n += 1
    print(f"[region] MHC {chrom}:{start}-{end} ({len(region):,} bp); GTF lines kept: {n:,}; genes: {len(keep_genes):,}")


# ----------------------------------------------------------------------------- simulation
def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def cmd_simulate(a):
    rnd = random.Random(a.seed)
    info = {}
    with open(os.path.join(a.panel, "panel_info.tsv")) as fh:
        next(fh)
        for line in fh:
            rid, loc, first, nall, alleles, has3, length = line.rstrip("\n").split("\t")
            info[rid] = (loc, first, int(has3))
    out = opener(a.out, "wt")
    n_alle = 0
    for loc in SIM_LOCI:
        fa = os.path.join(a.panel, "loci", loc + ".fa")
        if not os.path.exists(fa):
            continue
        name, buf = None, []
        recs = []
        with open(fa) as fh:
            for line in fh:
                if line.startswith(">"):
                    if name:
                        recs.append((name, "".join(buf)))
                    name, buf = line[1:].strip(), []
                else:
                    buf.append(line.strip())
            if name:
                recs.append((name, "".join(buf)))
        for rid, mrna in recs:
            l, first, has3 = info[rid]
            if not has3:
                continue          # 3' reads need the 3' UTR
            n_alle += 1
            L = len(mrna)
            for k in range(a.reads):
                ins = int(max(a.read_len * 0.5, rnd.gauss(a.insert_mean, a.insert_sd)))
                ins = min(ins, L)
                st = L - ins
                frag = mrna[st:] + "A" * 30
                r = list(frag[:a.read_len])
                for j in range(len(r)):
                    if rnd.random() < a.error:
                        r[j] = rnd.choice([b for b in "ACGT" if b != r[j]])
                r = "".join(r)
                out.write(f"@sim|{loc}|{first}|{k}\n{r}\n+\n{'I' * len(r)}\n")
    out.close()
    print(f"[simulate] {n_alle} full-length alleles x {a.reads} reads -> {a.out}")


# ----------------------------------------------------------------------------- panel best locus
def iter_sam(path):
    with opener(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.split("\t", 12)
            if len(f) < 11:
                continue
            flag = int(f[1])
            if flag & 4:
                continue
            m = re.search(r"\tAS:i:(-?\d+)", line)
            if not m:
                continue
            yield f[0], f[2], int(f[3]), f[5], int(m.group(1))


def cigar_ref_span(cig):
    return sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", cig))


def cmd_panel_best(a):
    """Per read: best AS per locus (one SAM per locus, bowtie2 --local); output best locus etc."""
    best = defaultdict(dict)    # read -> locus -> (AS, ref, pos, span)
    for path in a.sams:
        loc = os.path.basename(path).split(".")[0]
        for rn, ref, pos, cig, AS in iter_sam(path):
            cur = best[rn].get(loc)
            if cur is None or AS > cur[0]:
                best[rn][loc] = (AS, ref, pos, cigar_ref_span(cig))
    with opener(a.out, "wt") as out:
        out.write("read\tbest_locus\tbest_AS\tsecond_locus\tsecond_AS\tref_id\tref_pos\tref_span\n")
        for rn, d in best.items():
            items = sorted(d.items(), key=lambda kv: -kv[1][0])
            l1, (as1, ref1, pos1, span1) = items[0]
            if len(items) > 1:
                l2, as2 = items[1][0], items[1][1][0]
            else:
                l2, as2 = ".", -1
            if as1 < a.min_as:
                continue
            tie = (len(items) > 1 and as2 == as1)
            out.write(f"{rn}\t{'ambiguous' if tie else l1}\t{as1}\t{l2}\t{as2}\t{ref1}\t{pos1}\t{span1}\n")
    print(f"[panel-best] reads with a locus hit: {len(best):,} -> {a.out}")


# ----------------------------------------------------------------------------- summarize
def read_fc_core(path):
    """featureCounts -R CORE: read, status, n_targets, targets."""
    res = {}
    with opener(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            rn, status, targets = f[0], f[1], f[3]
            res[rn] = targets if status == "Assigned" else status.replace("Unassigned_", "u:")
    return res


def gene_name_map(gtfs):
    if isinstance(gtfs, str):
        gtfs = [gtfs]
    m = {}
    for g in gtfs:
        m.update(_gene_name_map1(g))
    return m


def _gene_name_map1(gtf):
    m = {}
    with opener(gtf) as fh:
        for line in fh:
            if "\tgene\t" not in line:
                continue
            gid = re.search(r'gene_id "([^"]+)"', line)
            gn = re.search(r'gene_name "([^"]+)"', line)
            if gid:
                m[gid.group(1)] = gn.group(1) if gn else gid.group(1)
    return m


def short_gene(g):
    return g.replace("HLA-", "")


def read_segments(path):
    seg = defaultdict(list)
    with open(path) as fh:
        next(fh)
        for line in fh:
            rid, lbl, s, e = line.rstrip("\n").split("\t")
            seg[rid].append((lbl, int(s), int(e)))
    return seg


def cmd_summarize(a):
    import pandas as pd
    gmap = gene_name_map(a.gtf)
    seg = read_segments(a.segments)
    rows = []
    for donor in a.donors:
        d = os.path.join(a.workdir, donor)
        stats = json.load(open(os.path.join(d, "stats.json"))) if os.path.exists(os.path.join(d, "stats.json")) else {}
        fc = read_fc_core(os.path.join(d, "fc", "cand.bam.featureCounts"))
        pb = pd.read_csv(os.path.join(d, "panel", "panel_best.tsv.gz"), sep="\t")
        pb["cr_gene"] = pb["read"].map(lambda r: fc.get(r, "u:Unmapped"))
        pb["cr_gene"] = pb["cr_gene"].map(lambda g: short_gene(gmap.get(g, g)))
        pb["donor"] = donor
        # coverage segment of the best panel hit (overlap >= 20 bp)
        def segs_hit(r):
            out = []
            for lbl, s, e in seg.get(r.ref_id, []):
                ov = min(e, r.ref_pos - 1 + r.ref_span) - max(s, r.ref_pos - 1)
                if ov >= 20:
                    out.append(lbl)
            return ",".join(out)
        pb["segments"] = pb.apply(segs_hit, axis=1)
        rows.append(pb)
        pb.to_csv(os.path.join(d, "audit_reads.tsv.gz"), sep="\t", index=False)
        print(f"[summarize] {donor}: {len(pb):,} class II reads; stats {stats}")
    allr = pd.concat(rows, ignore_index=True)
    os.makedirs(a.outdir, exist_ok=True)
    loci = ["DRA", "DRB1", "DRB3", "DRB4", "DRB5", "DRBps", "DQA1", "DQA2", "DQB1", "DQB2", "DPA1", "DPB1"]
    # 1. confusion: panel locus -> Cell Ranger-like gene
    conf = (allr[allr.best_locus.isin(loci)]
            .groupby(["donor", "best_locus", "cr_gene"]).size().rename("reads").reset_index())
    conf["frac"] = conf["reads"] / conf.groupby(["donor", "best_locus"])["reads"].transform("sum")
    conf.to_csv(os.path.join(a.outdir, "audit_confusion.tsv"), sep="\t", index=False)
    # 2. coverage by segment
    cov = []
    for (donor, loc), g in allr[allr.best_locus.isin(["DRB1", "DQA1", "DQB1", "DRA", "DPB1", "DPA1"])].groupby(["donor", "best_locus"]):
        n = len(g)
        def frac(lbl):
            return float(g["segments"].str.contains(lbl).mean()) if n else float("nan")
        cov.append(dict(donor=donor, locus=loc, reads=n, exon2=frac("E2"), exon3=frac("E3"),
                        exon4plus=float(g["segments"].str.contains("E4|E5|E6").mean()) if n else float("nan"),
                        utr3=frac("UTR3")))
    cov = pd.DataFrame(cov)
    cov.to_csv(os.path.join(a.outdir, "audit_coverage.tsv"), sep="\t", index=False)
    # 3. emulated DQA2 share and composition of reads counted as DQA2
    em = []
    for donor, g in allr.groupby("donor"):
        n_dqa1 = int((g.cr_gene == "DQA1").sum()); n_dqa2 = int((g.cr_gene == "DQA2").sum())
        n_drb1 = int((g.cr_gene == "DRB1").sum()); n_drb5 = int((g.cr_gene == "DRB5").sum())
        q2 = g[g.cr_gene == "DQA2"]
        em.append(dict(donor=donor, cr_DQA1=n_dqa1, cr_DQA2=n_dqa2,
                       emulated_DQA2_share=100 * n_dqa2 / max(1, n_dqa1 + n_dqa2),
                       DQA2_counted_reads_best_DQA1=float((q2.best_locus == "DQA1").mean()) if len(q2) else float("nan"),
                       DQA2_counted_reads_best_DQA2=float((q2.best_locus == "DQA2").mean()) if len(q2) else float("nan"),
                       cr_DRB1=n_drb1, cr_DRB5=n_drb5, emulated_DRB5_share=100 * n_drb5 / max(1, n_drb1 + n_drb5),
                       panel_DRB3=int((g.best_locus == "DRB3").sum()), panel_DRB4=int((g.best_locus == "DRB4").sum()),
                       panel_DRB5=int((g.best_locus == "DRB5").sum()), panel_DRB1=int((g.best_locus == "DRB1").sum())))
    em = pd.DataFrame(em)
    em.to_csv(os.path.join(a.outdir, "audit_paralogs.tsv"), sep="\t", index=False)
    # 4. capture of each locus by the Cell Ranger-like pipeline (reads with panel locus X counted as gene X)
    cap = (conf.assign(same=lambda x: x.best_locus == x.cr_gene)
           .groupby(["donor", "best_locus"]).apply(lambda x: pd.Series({"panel_reads": x.reads.sum(),
                                                                        "captured_same_gene": x.loc[x.same, "reads"].sum()}))
           .reset_index())
    cap["capture_rate"] = cap["captured_same_gene"] / cap["panel_reads"]
    cap.to_csv(os.path.join(a.outdir, "audit_capture.tsv"), sep="\t", index=False)
    print(f"[summarize] wrote audit_confusion/coverage/paralogs/capture.tsv to {a.outdir}")


# ----------------------------------------------------------------------------- in-silico capture summary
def cmd_sim_summary(a):
    import pandas as pd
    gmap = gene_name_map(a.gtf)
    rows = []
    for rn, g in read_fc_core(a.fc_core).items():
        parts = rn.split("|")
        if len(parts) < 4 or parts[0] != "sim":
            continue
        loc, allele = parts[1], parts[2]
        rows.append((loc, allele, short_gene(gmap.get(g, g))))
    df = pd.DataFrame(rows, columns=["locus", "allele", "cr_gene"])
    df["lineage"] = df["allele"].str.replace(r"^([A-Z0-9]+\*\d+).*$", r"\1", regex=True)
    df["outcome"] = df.apply(lambda r: "same_gene" if r.cr_gene == r.locus else r.cr_gene, axis=1)
    per_allele = (df.groupby(["locus", "lineage", "allele", "outcome"]).size().rename("reads").reset_index())
    per_allele["frac"] = per_allele["reads"] / per_allele.groupby(["locus", "allele"])["reads"].transform("sum")
    wide = per_allele.pivot_table(index=["locus", "lineage", "allele"], columns="outcome", values="frac", fill_value=0).reset_index()
    wide.to_csv(a.out_allele, sep="\t", index=False, float_format="%.3f")
    # Group means over all sequences, with sequences lacking reads in a category counted as zero.
    # (Earlier versions averaged only over sequences with at least one read in a category, which
    # inflated the means; Table S5 of the manuscript is built with make_s5.py from the per-sequence file.)
    num = [c for c in wide.columns if c not in ("locus", "lineage", "allele")]
    nall = df.groupby(["locus", "lineage"])["allele"].nunique().rename("alleles").reset_index()
    linw = wide.groupby(["locus", "lineage"])[num].mean().reset_index()
    linw = nall.merge(linw, on=["locus", "lineage"])
    linw.to_csv(a.out_lineage, sep="\t", index=False, float_format="%.3f")
    print(f"[sim-summary] {df.allele.nunique()} alleles; per-lineage table -> {a.out_lineage}")
    show = linw[linw.locus.isin(["DQA1", "DQB1", "DRB1", "DRA"])]
    cols = [c for c in ["locus", "lineage", "alleles", "same_gene", "DQA2", "DQB2", "DRB5", "DRB1",
                        "u:MultiMapping", "u:NoFeatures", "u:Unmapped", "u:Ambiguity"] if c in show.columns]
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(show[cols].to_string(index=False, float_format=lambda x: f"{x:.2f}"))


# ----------------------------------------------------------------------------- typing summary
DR_GROUP = {"15": "DRB5", "16": "DRB5", "03": "DRB3", "11": "DRB3", "12": "DRB3", "13": "DRB3", "14": "DRB3",
            "04": "DRB4", "07": "DRB4", "09": "DRB4", "01": None, "10": None, "08": None}


def fields(allele, n):
    if not allele or allele in (".", "NA"):
        return None
    a = allele.replace("HLA-", "")
    if "*" not in a:
        return None
    g, rest = a.split("*", 1)
    return g + "*" + ":".join(rest.split(":")[:n])


def read_t1k(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            gene = f[0].replace("HLA-", "")
            calls = []
            for al, ab, q in ((f[2], f[3], f[4]), (f[5], f[6], f[7])):
                try:
                    qv = float(q)
                except ValueError:
                    qv = -1
                calls.append((al if al != "." else None, float(ab) if ab not in (".", "") else 0.0, qv))
            out[gene] = calls
    return out


def read_arcas(path):
    if not os.path.exists(path):
        return {}
    d = json.load(open(path))
    return {g.replace("HLA-", ""): v for g, v in d.items()}


def cmd_typing_summary(a):
    import pandas as pd
    expected = json.loads(a.expected) if a.expected else {}
    par = pd.read_csv(os.path.join(a.outdir, "audit_paralogs.tsv"), sep="\t") if os.path.exists(os.path.join(a.outdir, "audit_paralogs.tsv")) else None
    rows, checks = [], []
    for donor in a.donors:
        d = os.path.join(a.workdir, donor)
        t1k = read_t1k(os.path.join(d, "t1k", f"{donor}_genotype.tsv"))
        arc = {}
        for fn in os.listdir(os.path.join(d, "arcas")) if os.path.isdir(os.path.join(d, "arcas")) else []:
            if fn.endswith(".genotype.json"):
                arc = read_arcas(os.path.join(d, "arcas", fn))
        for gene in ["A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5", "DQA1", "DQB1", "DPA1", "DPB1"]:
            tc = t1k.get(gene, [])
            t_alleles = [c[0] for c in tc if c[0] and c[2] > 0]
            if len(t_alleles) == 1:
                t_alleles = t_alleles * 2
            a_alleles = list(arc.get(gene, []))
            if len(a_alleles) == 1:
                a_alleles = a_alleles * 2

            def conc(n):
                if len(t_alleles) != 2 or len(a_alleles) != 2:
                    return None
                return sorted(fields(x, n) for x in t_alleles) == sorted(fields(x, n) for x in a_alleles)
            rows.append(dict(donor=donor, gene=gene,
                             t1k=" / ".join(f"{c[0]} (q{c[2]:.0f})" for c in tc if c[0]) or "—",
                             arcasHLA=" / ".join(a_alleles) or "—",
                             concordant_1field=conc(1), concordant_2field=conc(2)))
        # DR haplotype consistency from T1K / arcasHLA DRB1 groups vs DRB3/4/5 reads in the panel audit
        for tool, calls in (("T1K", [c[0] for c in t1k.get("DRB1", []) if c[0] and c[2] > 0]), ("arcasHLA", list(arc.get("DRB1", [])))):
            if not calls:
                continue
            groups = {fields(x, 1).split("*")[1] for x in calls if fields(x, 1)}
            exp = {DR_GROUP.get(g) for g in groups} - {None}
            obs = set()
            if par is not None and donor in set(par.donor):
                r = par[par.donor == donor].iloc[0]
                for gname in ("DRB3", "DRB4", "DRB5"):
                    if r[f"panel_{gname}"] >= max(20, 0.03 * r["panel_DRB1"]):
                        obs.add(gname)
            checks.append(dict(donor=donor, check=f"DR haplotype ({tool})", expected=",".join(sorted(exp)) or "none",
                               observed=",".join(sorted(obs)) or "none", pass_=exp == obs))
        if donor in expected and par is not None and donor in set(par.donor):
            r = par[par.donor == donor].iloc[0]
            e = expected[donor]
            checks.append(dict(donor=donor, check="DQA2 share (emulated vs Cell Ranger)", expected=f"{e['DQA2']:.1f}%",
                               observed=f"{r['emulated_DQA2_share']:.1f}%",
                               pass_=(e['DQA2'] > 18) == (r['emulated_DQA2_share'] > 18) and abs(e['DQA2'] - r['emulated_DQA2_share']) <= 10))
            checks.append(dict(donor=donor, check="DRB5 share (emulated vs Cell Ranger)", expected=f"{e['DRB5']:.1f}%",
                               observed=f"{r['emulated_DRB5_share']:.1f}%",
                               pass_=(e['DRB5'] > 10) == (r['emulated_DRB5_share'] > 10)))
    ty = pd.DataFrame(rows); ck = pd.DataFrame(checks)
    ty.to_csv(os.path.join(a.outdir, "typing_calls.tsv"), sep="\t", index=False)
    ck.to_csv(os.path.join(a.outdir, "consistency_checks.tsv"), sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 70, "display.max_rows", 500):
        print(ty.to_string(index=False)); print(); print(ck.to_string(index=False))


# ----------------------------------------------------------------------------- run selection
def cmd_pick_runs(a):
    """Choose the fewest runs of a donor whose read counts reach --target; print run<TAB>url<TAB>reads."""
    rows = []
    with opener(a.runs) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr) or f[ix["donor"]] != a.donor:
                continue
            try:
                n = int(float(f[ix["read_count"]]))
            except ValueError:
                n = 0
            urls = [u for u in f[ix["fastq_ftp"]].split(";") if u]
            if urls:
                rows.append((f[ix["run"]], n, urls))
    if not rows:
        sys.exit(f"[pick-runs] no runs with FASTQ for {a.donor}")
    rows.sort(key=lambda r: -r[1])
    tot, picked = 0, []
    for r in rows:
        if tot >= a.target and picked:
            break
        picked.append(r); tot += r[1]
    sys.stderr.write(f"[pick-runs] {a.donor}: {len(picked)} of {len(rows)} runs, {tot:,} reads "
                     f"({', '.join(r[0] for r in picked)})\n")
    for run, n, urls in picked:
        for u in urls:
            print(f"{run}\t{u if u.startswith('http') else 'https://' + u}\t{n}")


# ----------------------------------------------------------------------------- reference comparison
def cmd_cmp_gtf(a):
    """Compare class II gene annotation between two MHC GTFs (Cell Ranger reference versions)."""
    def load(path):
        g = {}
        with opener(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] not in ("gene", "exon"):
                    continue
                nm = re.search(r'gene_name "([^"]+)"', f[8])
                gid = re.search(r'gene_id "([^"]+)"', f[8])
                if not nm:
                    continue
                name = nm.group(1)
                d = g.setdefault(name, {"gene_id": gid.group(1) if gid else "", "span": None, "exons": set()})
                if f[2] == "gene":
                    d["span"] = (int(f[3]), int(f[4]), f[6])
                else:
                    d["exons"].add((int(f[3]), int(f[4])))
        return g
    A, B = load(a.gtf_a), load(a.gtf_b)
    names = sorted(set(A) | set(B))
    want = [n for n in names if n.startswith("HLA-D") or n in ("CD74", "CIITA", "HLA-A", "HLA-B", "HLA-C")]
    print(f"gene\tin_{a.label_a}\tin_{a.label_b}\tsame_gene_id\tsame_span\texons_{a.label_a}\texons_{a.label_b}\tshared_exons")
    ndiff = 0
    for n in want:
        x, y = A.get(n), B.get(n)
        if not x or not y:
            print(f"{n}\t{int(bool(x))}\t{int(bool(y))}\t-\t-\t{len(x['exons']) if x else 0}\t{len(y['exons']) if y else 0}\t-")
            ndiff += 1
            continue
        same_id = x["gene_id"] == y["gene_id"]
        same_span = x["span"] == y["span"]
        shared = len(x["exons"] & y["exons"])
        if not (same_id and same_span and shared == len(x["exons"]) == len(y["exons"])):
            ndiff += 1
        print(f"{n}\t1\t1\t{int(same_id)}\t{int(same_span)}\t{len(x['exons'])}\t{len(y['exons'])}\t{shared}")
    print(f"\n[cmp-gtf] {ndiff} of {len(want)} genes differ between {a.label_a} and {a.label_b}")


# ----------------------------------------------------------------------------- read sniffing
def cmd_sniff(a):
    """Read up to N FASTQ records from stdin; report mean length and fraction with a 10x poly(T) after the barcode."""
    n = lens = polyt = 0
    for i, line in enumerate(sys.stdin):
        if i % 4 == 1:
            s = line.strip()
            n += 1
            lens += len(s)
            if "T" * 15 in s[20:70]:
                polyt += 1
            if n >= a.n:
                break
    print(json.dumps({"reads": n, "mean_len": round(lens / max(1, n), 1), "polyT_frac": round(polyt / max(1, n), 3)}))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build-panel"); b.add_argument("--hla-dat", required=True); b.add_argument("--outdir", required=True)
    r = sp.add_parser("region"); r.add_argument("--chr6-fa", required=True); r.add_argument("--gtf", required=True); r.add_argument("--outdir", required=True)
    s = sp.add_parser("simulate"); s.add_argument("--panel", required=True); s.add_argument("--out", required=True)
    s.add_argument("--reads", type=int, default=60); s.add_argument("--read-len", type=int, default=150)
    s.add_argument("--insert-mean", type=float, default=350); s.add_argument("--insert-sd", type=float, default=120)
    s.add_argument("--error", type=float, default=0.002); s.add_argument("--seed", type=int, default=7)
    q = sp.add_parser("panel-best"); q.add_argument("--sams", nargs="+", required=True); q.add_argument("--out", required=True)
    q.add_argument("--min-as", type=int, default=120)
    z = sp.add_parser("summarize"); z.add_argument("--workdir", required=True); z.add_argument("--donors", nargs="+", required=True)
    z.add_argument("--gtf", nargs="+", required=True); z.add_argument("--segments", required=True); z.add_argument("--outdir", required=True)
    m = sp.add_parser("sim-summary"); m.add_argument("--fc-core", required=True); m.add_argument("--gtf", required=True)
    m.add_argument("--out-allele", required=True); m.add_argument("--out-lineage", required=True)
    t = sp.add_parser("typing-summary"); t.add_argument("--workdir", required=True); t.add_argument("--donors", nargs="+", required=True)
    t.add_argument("--outdir", required=True); t.add_argument("--expected", default="")
    n = sp.add_parser("sniff"); n.add_argument("--n", type=int, default=2000)
    k = sp.add_parser("pick-runs"); k.add_argument("--runs", required=True); k.add_argument("--donor", required=True)
    k.add_argument("--target", type=float, default=150e6)
    c = sp.add_parser("cmp-gtf"); c.add_argument("--gtf-a", required=True); c.add_argument("--gtf-b", required=True)
    c.add_argument("--label-a", default="A"); c.add_argument("--label-b", default="B")
    a = p.parse_args()
    {"build-panel": cmd_build_panel, "region": cmd_region, "simulate": cmd_simulate,
     "panel-best": cmd_panel_best, "summarize": cmd_summarize, "sim-summary": cmd_sim_summary,
     "typing-summary": cmd_typing_summary, "sniff": cmd_sniff, "pick-runs": cmd_pick_runs,
     "cmp-gtf": cmd_cmp_gtf}[a.cmd](a)


if __name__ == "__main__":
    main()
