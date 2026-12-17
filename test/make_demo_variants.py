#!/usr/bin/env python3
"""Write test/demo_variants.vcf: the variants simulated into the demo reads by make_demo_data.py.

The four structural variants (VARIANTS there) plus every SNP and small indel, with the haplotypes
that carry them as phased genotypes. The small variants are replayed from make_demo_data.py's seeded
random stream, so this matches test.bam as long as that script is unchanged.
Needs pysam. Usage: python3 test/make_demo_variants.py
"""
import os
import random

import pysam

import make_demo_data as sim

HERE = os.path.dirname(os.path.abspath(__file__))


def genotype(haps):
    return "1|1" if len(haps) == 2 else ("1|0" if haps == (1,) else "0|1")


def main():
    with pysam.FastaFile(os.path.join(HERE, "test.fa")) as fa:
        ref = fa.fetch(sim.CHROM, 0, sim.END).upper()
    random.seed(7)  # as make_demo_data.py: small_variants() is its first use of the stream
    snps, indels = sim.small_variants(ref)

    recs = []  # (pos 1-based, ref, alt, info)
    for p, (alt, haps) in snps.items():
        recs.append((p + 1, ref[p], alt, "SVTYPE=SNV", haps))
    for p, (kind, what, haps) in indels.items():
        if kind == "del":
            recs.append((p + 1, ref[p:p + 1 + what], ref[p], f"SVTYPE=INDEL;SVLEN=-{what}", haps))
        else:
            recs.append((p + 1, ref[p], ref[p] + what, f"SVTYPE=INDEL;SVLEN={len(what)}", haps))
    # Structural variants, all on haplotype 2. POS is the base before the event (0-based start)
    s, e = sim.VARIANTS["deletion"]
    recs.append((s, ref[s - 1], "<DEL>", f"SVTYPE=DEL;END={e};SVLEN=-{e - s}", (2,)))
    s, e = sim.VARIANTS["inversion"]
    recs.append((s, ref[s - 1], "<INV>", f"SVTYPE=INV;END={e};SVLEN={e - s}", (2,)))
    s, e = sim.VARIANTS["duplication"]
    recs.append((s, ref[s - 1], "<DUP>", f"SVTYPE=DUP;END={e};SVLEN={e - s}", (2,)))
    s, n = sim.VARIANTS["insertion"]
    recs.append((s, ref[s - 1], "<INS>", f"SVTYPE=INS;END={s};SVLEN={n}", (2,)))
    recs.sort()

    with open(os.path.join(HERE, "demo_variants.vcf"), "w") as out:
        out.write("##fileformat=VCFv4.2\n"
                  f"##contig=<ID={sim.CHROM},length={sim.END}>\n"
                  "##source=test/make_demo_variants.py (truth set of the simulated demo reads)\n"
                  '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Variant type">\n'
                  '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
                  '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">\n'
                  '##ALT=<ID=DEL,Description="Deletion">\n'
                  '##ALT=<ID=DUP,Description="Tandem duplication">\n'
                  '##ALT=<ID=INV,Description="Inversion">\n'
                  '##ALT=<ID=INS,Description="Insertion of novel sequence">\n'
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdemo\n")
        for i, (pos, r, a, info, haps) in enumerate(recs, 1):
            out.write(f"{sim.CHROM}\t{pos}\tv{i}\t{r}\t{a}\t60\tPASS\t{info}\tGT\t{genotype(haps)}\n")
    print(f"demo_variants.vcf: {len(snps)} SNVs, {len(indels)} indels and 4 SVs")


if __name__ == "__main__":
    main()
