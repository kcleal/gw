#!/usr/bin/env python3
"""Build GW's demo data: hg19 chr1:1-120,000 with simulated reads and annotation tracks.

Writes, in this folder:
  test.fa (+ .fai)              hg19 chr1:1-120,000 (the original test.fa is its first 11 kb)
  test.bam (+ .bai)             the original test.bam reads plus simulated 2x150 bp pairs over
                                chr1:11,000-110,000 (~30x) carrying SNPs, small indels and a few
                                structural variants (see VARIANTS below)
  demo_rmsk.bed.gz (+ .tbi)     UCSC RepeatMasker for the same span
  demo_genes.gff3.gz (+ .tbi)   NCBI RefSeq genes for the same span, as GFF3
The matching truth VCF, demo_variants.vcf, is written by make_demo_variants.py.

Sequence, RepeatMasker and RefSeq rows come from UCSC's public API (api.genome.ucsc.edu).
Simulated reads are named sim_*, so re-running replaces them rather than adding more.
Needs pysam. Usage: python3 test/make_demo_data.py
"""
import json
import os
import random
import urllib.request

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
CHROM, END = "chr1", 120000
SIM_START, SIM_END = 11000, 110000
COVERAGE, READ_LEN, INSERT_MEAN, INSERT_SD = 30, 150, 380, 60
API = "https://api.genome.ucsc.edu/getData"
random.seed(7)

# Structural variants, all heterozygous (haplotype 2 only)
VARIANTS = {
    "deletion": (22000, 23500),        # 1.5 kb deleted
    "inversion": (45000, 46500),       # 1.5 kb inverted
    "duplication": (58000, 58800),     # 800 bp tandem duplication
    "insertion": (88000, 300),         # 300 bp of novel sequence inserted
}


def fetch(query):
    request = urllib.request.Request(f"{API}/{query}", headers={"User-Agent": "gw-demo-builder"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.load(response)


def revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def write_reference(seq):
    path = os.path.join(HERE, "test.fa")
    with open(path, "w") as out:
        out.write(f">{CHROM}\n")
        for i in range(0, len(seq), 60):
            out.write(seq[i:i + 60] + "\n")
    pysam.faidx(path)


def write_rmsk():
    rows = fetch(f"track?genome=hg19;track=rmsk;chrom={CHROM};start=0;end={END}")["rmsk"]
    path = os.path.join(HERE, "demo_rmsk.bed")
    with open(path, "w") as out:
        for r in sorted(rows, key=lambda r: (r["genoStart"], r["genoEnd"])):
            out.write(f"{r['genoName']}\t{r['genoStart']}\t{r['genoEnd']}\t{r['repName']}\t"
                      f"{min(1000, r['swScore'])}\t{r['strand']}\n")
    pysam.tabix_index(path, preset="bed", force=True)


def write_genes():
    rows = fetch(f"track?genome=hg19;track=ncbiRefSeq;chrom={CHROM};start=0;end={END}")["ncbiRefSeq"]
    lines = []
    for t in rows:
        exons = [(int(s), int(e)) for s, e in zip(t["exonStarts"].rstrip(",").split(","),
                                                     t["exonEnds"].rstrip(",").split(","))]
        coding = t["cdsStart"] < t["cdsEnd"]
        tx_id = "rna-" + t["name"]
        biotype = "protein_coding" if coding else ("miRNA" if t["name2"].startswith("MIR") else "lncRNA")
        tx_type = "mRNA" if coding else ("miRNA" if biotype == "miRNA" else "lnc_RNA")
        common = f"{CHROM}\tRefSeq\t"
        # Transcripts are top level (no gene rows), so GW draws each as one model labelled by gene_name=
        lines.append((t["txStart"], 1, f"{common}{tx_type}\t{t['txStart'] + 1}\t{t['txEnd']}\t.\t{t['strand']}\t.\t"
                      f"ID={tx_id};Name={t['name']};gene_name={t['name2']};gene_biotype={biotype}"))
        for n, (s, e) in enumerate(exons, 1):
            lines.append((s, 2, f"{common}exon\t{s + 1}\t{e}\t.\t{t['strand']}\t.\t"
                          f"ID=exon-{t['name']}-{n};Parent={tx_id};gene_name={t['name2']}"))
        if coding:
            cds = [(max(s, t["cdsStart"]), min(e, t["cdsEnd"])) for s, e in exons
                   if min(e, t["cdsEnd"]) > max(s, t["cdsStart"])]
            done = 0  # bases of CDS before this block, in transcript order, for the phase
            for s, e in (cds if t["strand"] == "+" else cds[::-1]):
                phase = (3 - done % 3) % 3
                lines.append((s, 3, f"{common}CDS\t{s + 1}\t{e}\t.\t{t['strand']}\t{phase}\t"
                              f"ID=cds-{t['name']};Parent={tx_id};gene_name={t['name2']}"))
                done += e - s
    path = os.path.join(HERE, "demo_genes.gff3")
    with open(path, "w") as out:
        out.write("##gff-version 3\n")
        for _, _, line in sorted(lines, key=lambda x: (x[0], x[1])):
            out.write(line + "\n")
    pysam.tabix_index(path, preset="gff", force=True)


def small_variants(ref):
    """SNPs {pos: (alt, haplotypes)} and indels {pos: (kind, length or bases, haplotypes)}, 0-based.
    Draws from the seeded random stream, so it must run first (make_demo_variants.py replays it)."""
    sv_spans = [(s - 300, (s + l if k == "insertion" else l) + 300) for k, (s, l) in VARIANTS.items()]
    near_sv = lambda p: any(a <= p < b for a, b in sv_spans)
    snps, indels = {}, {}
    p = SIM_START + 200
    while p < SIM_END - 200:
        p += random.randint(300, 1100)
        if near_sv(p) or ref[p] == "N":
            continue
        which = random.choice([(1, 2), (1, 2), (2,), (1,)])  # hom twice as likely as either het
        if random.random() < 0.8:
            snps[p] = (random.choice([b for b in "ACGT" if b != ref[p].upper()]), which)
        elif random.random() < 0.5:
            indels[p] = ("del", random.randint(1, 12), which)
        else:
            indels[p] = ("ins", "".join(random.choice("ACGT") for _ in range(random.randint(1, 10))), which)
    return snps, indels


def haplotypes(ref):
    """Two haplotypes as lists of (base, origin): origin is (refPos, strand) or None for novel bases."""
    snps, indels = small_variants(ref)

    def build(hap):
        out, i = [], SIM_START - 1000
        while i < END - 1:
            if hap == 2:
                if i == VARIANTS["deletion"][0]:
                    i = VARIANTS["deletion"][1]
                    continue
                if i == VARIANTS["inversion"][0]:
                    s, e = VARIANTS["inversion"]
                    out += [(revcomp(ref[j]), (j, "-")) for j in range(e - 1, s - 1, -1)]
                    i = e
                    continue
                if i == VARIANTS["duplication"][1]:
                    s, e = VARIANTS["duplication"]
                    out += [(ref[j], (j, "+")) for j in range(s, e)]
                if i == VARIANTS["insertion"][0]:
                    out += [(random.choice("ACGT"), None) for _ in range(VARIANTS["insertion"][1])]
            if i in indels and hap in indels[i][2]:
                kind, what, _ = indels[i]
                if kind == "del":
                    out.append((ref[i], (i, "+")))
                    i += 1 + what
                    continue
                out.append((ref[i], (i, "+")))
                out += [(b, None) for b in what]
                i += 1
                continue
            base = snps[i][0] if i in snps and hap in snps[i][1] else ref[i]
            out.append((base, (i, "+")))
            i += 1
        return out

    return build(1), build(2)


def alignments(read, origins):
    """Split a read into alignment blocks: lists of (readIndex, refPos) on one strand."""
    blocks, cur, strand, last, gap = [], [], None, None, 0
    for k, o in enumerate(origins):
        if o is None:
            gap += 1
            if gap > 50 and cur:
                blocks.append((strand, cur))
                cur, strand, last = [], None, None
            continue
        pos, s = o
        step = 1 if last is None else (pos - last) if s == "+" else (last - pos)
        if cur and (s != strand or not (1 <= step <= 51)):
            blocks.append((strand, cur))
            cur = []
        if not cur:
            strand = s
        cur.append((k, pos))
        last, gap = pos, 0
    if cur:
        blocks.append((strand, cur))
    return [b for b in blocks if len(b[1]) >= 20]


def cigar_for(block, n, reverse):
    """CIGAR tuples, query start/end and reference start of a block, in SEQ orientation."""
    pairs = [((n - 1 - k) if reverse else k, pos) for k, pos in block]
    pairs.sort()
    qs, qe = pairs[0][0], pairs[-1][0] + 1
    ops = [(4, qs)] if qs else []

    def add(op, length):
        if ops and ops[-1][0] == op:
            ops[-1] = (op, ops[-1][1] + length)
        else:
            ops.append((op, length))
    prev_q, prev_r = pairs[0][0] - 1, pairs[0][1] - 1
    for q, r in pairs:
        if q - prev_q > 1:
            add(1, q - prev_q - 1)
        if r - prev_r > 1:
            add(2, r - prev_r - 1)
        add(0, 1)
        prev_q, prev_r = q, r
    if n - qe:
        ops.append((4, n - qe))
    return ops, qs, qe, pairs[0][1]


def simulate(ref, header, out):
    count = 0
    for hap in haplotypes(ref):
        seq = "".join(b for b, _ in hap)
        origin = [o for _, o in hap]
        pairs = int(COVERAGE / 2 * (SIM_END - SIM_START) / (2 * READ_LEN))
        first = next(i for i, o in enumerate(origin) if o and o[0] >= SIM_START)
        last = max(i for i, o in enumerate(origin) if o and o[0] < SIM_END)
        for _ in range(pairs):
            size = max(2 * READ_LEN // 2, int(random.gauss(INSERT_MEAN, INSERT_SD)))
            start = random.randint(first, last - size)
            frag = [(start, start + READ_LEN, False), (start + size - READ_LEN, start + size, True)]
            if random.random() < 0.5:  # fragment from the reverse strand: mates swap roles
                frag.reverse()
            count += 1
            name = f"sim_{count}"
            mates = []
            for a, b, rev_on_hap in frag:
                read = seq[a:b] if not rev_on_hap else revcomp(seq[a:b])
                orig = origin[a:b] if not rev_on_hap else origin[a:b][::-1]
                # a read's base aligns on the hap strand, flipped if the read is the reverse complement
                orig = [None if o is None else (o[0], o[1] if not rev_on_hap else ("-" if o[1] == "+" else "+"))
                        for o in orig]
                read = "".join(random.choice([c for c in "ACGT" if c != x]) if random.random() < 0.002 else x
                               for x in read)
                quals = [max(2, min(41, int(random.gauss(36 - 8 * (k / READ_LEN) ** 3, 3)))) for k in range(READ_LEN)]
                mates.append((read, quals, alignments(read, orig)))
            records = []
            for m, (read, quals, blocks) in enumerate(mates):
                flag_base = 1 | (64 if m == 0 else 128)
                recs = []
                blocks.sort(key=lambda b: -len(b[1]))
                for bi, (strand, block) in enumerate(blocks):
                    reverse = strand == "-"
                    ops, qs, qe, rpos = cigar_for(block, READ_LEN, reverse)
                    r = pysam.AlignedSegment(header)
                    r.query_name = name
                    r.reference_id = header.get_tid(CHROM)
                    r.reference_start = rpos
                    r.flag = flag_base | (16 if reverse else 0) | (2048 if bi else 0)
                    r.mapping_quality = 60 if random.random() > 0.03 else random.choice([0, 3, 12, 25])
                    r.cigartuples = ops
                    r.query_sequence = revcomp(read) if reverse else read
                    r.query_qualities = pysam.qualitystring_to_array("".join(chr(q + 33) for q in (quals[::-1] if reverse else quals)))
                    recs.append(r)
                if not recs:  # wholly inside novel sequence: unmapped, placed with its mate
                    r = pysam.AlignedSegment(header)
                    r.query_name, r.flag = name, flag_base | 4
                    r.query_sequence = read
                    r.query_qualities = pysam.qualitystring_to_array("".join(chr(q + 33) for q in quals))
                    recs.append(r)
                if len(recs) > 1:
                    sa = ";".join(f"{CHROM},{x.reference_start + 1},{'-' if x.is_reverse else '+'},{x.cigarstring},"
                                  f"{x.mapping_quality},0" for x in recs)
                    for x in recs:
                        x.set_tag("SA", ";".join(s for s in sa.split(";") if not s.startswith(
                            f"{CHROM},{x.reference_start + 1},{'-' if x.is_reverse else '+'},{x.cigarstring},")) + ";")
                records.append(recs)
            p1, p2 = records[0][0], records[1][0]
            for a, b in ((p1, p2), (p2, p1)):
                if a.is_unmapped and not b.is_unmapped:
                    a.reference_id, a.reference_start = b.reference_id, b.reference_start
            for a, b in ((p1, p2), (p2, p1)):
                for x in records[0] if a is p1 else records[1]:
                    x.next_reference_id = b.reference_id
                    x.next_reference_start = b.reference_start
                    if b.is_unmapped:
                        x.flag |= 8
                    if b.is_reverse:
                        x.flag |= 32
            if not p1.is_unmapped and not p2.is_unmapped:
                left, right = (p1, p2) if p1.reference_start <= p2.reference_start else (p2, p1)
                tlen = right.reference_end - left.reference_start
                proper = (not left.is_reverse and right.is_reverse and 0 < tlen < 1000)
                for x in records[0] + records[1]:
                    if proper and not x.is_supplementary:
                        x.flag |= 2
                left.template_length, right.template_length = tlen, -tlen
            for recs in records:
                for x in recs:
                    out.write(x)
    return count


def main():
    seq = fetch(f"sequence?genome=hg19;chrom={CHROM};start=0;end={END}")["dna"]
    ref = seq.upper()
    write_reference(seq)
    write_rmsk()
    write_genes()

    bam = os.path.join(HERE, "test.bam")
    unsorted = bam + ".unsorted.bam"
    with pysam.AlignmentFile(bam) as original:
        header = original.header
        with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
            kept = 0
            for r in original:
                if not r.query_name.startswith("sim_"):
                    out.write(r)
                    kept += 1
            simulated = simulate(ref, header, out)
    pysam.sort("-o", bam, unsorted)
    os.remove(unsorted)
    pysam.index(bam)
    print(f"test.bam: {kept} original reads and {simulated} simulated pairs")


if __name__ == "__main__":
    main()
