#!/usr/bin/env python3
"""Make the gene name tables that are built into GW (src/gene_names.cpp).

    make_genes.py --hg38 gencode.v47.basic.annotation.gff3.gz --hg38-fai hg38.fa.fai \\
                  --hs1 GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf.gz --hs1-fai chm13v2.0.fa.fai \\
                  --hg19 hg19.ncbiRefSeq.gtf --hg19-fai ucsc.hg19.fa.fai

Writes hg38.genes.gz, hs1.genes.gz and hg19.genes.gz beside this script. All three are needed in one
go: the hg19 file does not say what kind of gene each one is, so that is looked up in the others.
'gzip -dc hg38.genes.gz' shows a table: '#' lines with the source and the chromosome lengths, then
the columns one after another, as that packs much better than rows (see 'write' below).

Kept: protein-coding genes, and non-coding ones with an approved symbol (lncRNA, miRNA, snoRNA...,
immunoglobulin and T cell receptor segments). Left out: pseudogenes, tRNA, names made from a clone, an
accession or an id (AC012345.1, ENSG..., LOC...), and everything off the main chromosomes.
"""
import argparse
import collections
import gzip
import pathlib
import re

CHROMS = ['chr%d' % i for i in range(1, 23)] + ['chrX', 'chrY', 'chrM']
UNNAMED = re.compile(r'^(ENSG\d|LOC\d|RP\d+-|CT[ABCD]-|[A-Z]{1,4}\d{5,}\.\d|hsa-|TRNA|Metazoa_|Y_RNA|U\d+$|5(_8)?S_)')
CODING = {'protein_coding'}
NONCODING = {'lncRNA', 'antisense_RNA', 'miRNA', 'snoRNA', 'scaRNA', 'snRNA', 'rRNA', 'scRNA', 'ncRNA', 'misc_RNA', 'ribozyme',
             'vault_RNA', 'Y_RNA', 'telomerase_RNA', 'RNase_P_RNA', 'RNase_MRP_RNA', 'Mt_rRNA', 'Mt_tRNA', 'TEC',
             'IG_C_gene', 'IG_D_gene', 'IG_J_gene', 'IG_V_gene', 'TR_C_gene', 'TR_D_gene', 'TR_J_gene', 'TR_V_gene',
             'C_region', 'D_segment', 'J_segment', 'V_segment', 'other'}
SMALL_PSEUDO = re.compile(r'^(RNU|RNA5S|RN7S|RNY|RPPH1-|RMRP).*P\d*$')  # GENCODE has these as snRNA, misc_RNA...

# Where the genes of the mitochondrion (rCRS, as in hg38) are in the other two sequences in use, from
# aligning them. chrM of UCSC's hg19 is NC_001807 (16571 bp). chrM of CHM13 (CP068254.1) starts at rCRS 577
MT_HG19 = lambda pos: pos + (2 if pos < 3107 else 1)
MT_CHM13 = lambda pos: pos + 15993 - 16569 if pos < 3107 else pos + 15992 - 16569

Gene = collections.namedtuple('Gene', 'name chrom start end strand')


def lines(path):
    with (gzip.open if str(path).endswith('.gz') else open)(path, 'rt') as f:
        for line in f:
            if not line.startswith('#'):
                yield line.rstrip('\n').split('\t')


def lengths(fai):
    sizes = {f[0]: int(f[1]) for f in lines(fai)}
    return {c: sizes[c] for c in CHROMS if c in sizes}


def wanted(name, kind, approved):
    if not name or UNNAMED.match(name) or SMALL_PSEUDO.match(name):
        return False
    return kind in CODING or (kind in NONCODING and approved)


def gencode(path):
    genes, kinds = [], {}
    for f in lines(path):
        if f[2] != 'gene':
            continue
        a = dict(x.split('=', 1) for x in f[8].split(';') if x)
        kinds.setdefault(a['gene_name'], a['gene_type'])
        if f[0] in CHROMS and wanted(a['gene_name'], a['gene_type'], 'hgnc_id' in a):
            genes.append(Gene(a['gene_name'], f[0], int(f[3]), int(f[4]), f[6]))
    return genes, kinds


def refseq(path, sizes):
    """NCBI's GTF names chromosomes by accession: NC_060925.1 is chr1, and so on up to chrY"""
    genes, kinds, ends = [], {}, collections.Counter()
    get = lambda key, text: (re.findall(r'\b%s "([^"]*)"' % key, text) or [''])[0]
    for f in lines(path):
        if f[2] != 'gene':
            continue
        chrom = CHROMS[int(f[0].split('.')[0].replace('NC_', '')) - 60925]
        ends[chrom] = max(ends[chrom], int(f[4]))
        name, kind = get('gene', f[8]), get('gene_biotype', f[8])
        kinds.setdefault(name, kind)
        if wanted(name, kind, 'HGNC:' in f[8]):
            genes.append(Gene(name, chrom, int(f[3]), int(f[4]), f[6]))
    for chrom, end in ends.items():  # annotated almost to the end, and never past it
        assert 0.97 < end / sizes[chrom] <= 1, 'wrong accession for %s: %d of %d' % (chrom, end, sizes[chrom])
    return genes, kinds


def ucsc(path, kinds):
    """UCSC's GTF has only transcripts, which 'write' joins into genes"""
    found, coding = collections.defaultdict(list), set()
    for f in lines(path):
        if f[2] != 'transcript' or f[0] not in CHROMS:
            continue
        name = re.search(r'gene_name "([^"]*)"', f[8]).group(1)
        found[name, f[0], f[6]].append((int(f[3]), int(f[4])))
        if re.search(r'transcript_id "NM_', f[8]):
            coding.add(name)
    genes = []
    for (name, chrom, strand), spans in found.items():
        kind = 'protein_coding' if name in coding else kinds.get(name, 'miRNA' if name.startswith('MIR') else 'lncRNA' if re.match(r'LINC\d|.*-(AS|IT|DT)\d*$', name) else '')
        if not wanted(name, kind, True):
            continue
        genes += [Gene(name, chrom, s, e, strand) for s, e in spans]
    return genes


def joined(genes):
    """Records of the same name that overlap, on the same strand, are one gene"""
    out = []
    for g in sorted(set(genes), key=lambda g: (g.name, g.chrom, g.strand, g.start)):
        last = out[-1] if out else None
        if last and (last.name, last.chrom, last.strand) == (g.name, g.chrom, g.strand) and g.start <= last.end:
            out[-1] = last._replace(end=max(last.end, g.end))
        else:
            out.append(g)
    return out


def moved(genes, chrom, place):
    """The mitochondrial genes on another sequence"""
    return [Gene(g.name, chrom, place(g.start), place(g.end), g.strand) for g in genes]


def write(path, source, sizes, genes):
    """Sorted by name, ignoring case, then by place. The lines after the '#' ones: names, chromosome
    numbers (index in CHROMS; 25 is the other chrM, see MT_HG19 and MT_CHM13), starts (1-based), lengths
    and strands, each a tab-separated line"""
    order = CHROMS + ['chrM*']
    genes = sorted(joined(genes), key=lambda g: (g.name.lower(), g.name, order.index(g.chrom), g.start))
    head = ['# ' + source] + ['#%s\t%d' % kv for kv in sizes.items()]
    columns = [[g.name for g in genes], [str(order.index(g.chrom)) for g in genes], [str(g.start) for g in genes],
               [str(g.end - g.start + 1) for g in genes], [g.strand for g in genes]]
    text = '\n'.join(head + ['\t'.join(c) for c in columns]) + '\n'
    with open(path, 'wb') as raw, gzip.GzipFile('', 'wb', 9, raw, 0) as f:  # no name or date: same input, same file
        f.write(text.encode())
    print(path.name, len(genes), 'genes,', path.stat().st_size, 'bytes')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ('hg38', 'hs1', 'hg19'):
        p.add_argument('--' + a, required=True)
        p.add_argument('--%s-fai' % a, required=True)
    args = p.parse_args()
    here = pathlib.Path(__file__).resolve().parent
    hg38, kinds = gencode(args.hg38)
    hs1Sizes, hg19Sizes = lengths(args.hs1_fai), lengths(args.hg19_fai)
    hs1, hs1Kinds = refseq(args.hs1, hs1Sizes)
    kinds.update(hs1Kinds)
    mito = [g for g in hg38 if g.chrom == 'chrM']
    assert len(mito) == 37
    hs1 += mito + moved(mito, 'chrM*', MT_CHM13)
    hg19 = [g for g in ucsc(args.hg19, kinds) if g.chrom != 'chrM'] + mito + moved(mito, 'chrM*', MT_HG19)
    write(here / 'hg38.genes.gz', 'GENCODE v47 basic (GRCh38)', lengths(args.hg38_fai), hg38)
    write(here / 'hs1.genes.gz', 'NCBI RefSeq GCF_009914755.1-RS_2024_08 (T2T-CHM13v2.0); chrM from GENCODE v47', hs1Sizes, hs1)
    write(here / 'hg19.genes.gz', 'NCBI RefSeq, UCSC ncbiRefSeq 2021-05-17 (hg19); chrM from GENCODE v47', hg19Sizes, hg19)


if __name__ == '__main__':
    main()
