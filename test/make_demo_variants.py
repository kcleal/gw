# Writes test/demo_variants.vcf (python3 test/make_demo_variants.py <repo root>): variants in five hotspots of the demo reference (chr1:1-120000)
import random, subprocess, sys
root = sys.argv[1]
fa = root + '/test/test.fa'
seq = ''.join(subprocess.run(['samtools', 'faidx', fa, 'chr1'], capture_output=True, text=True).stdout.split('\n')[1:]).upper()
rng = random.Random(7)
kinds = [['DEL', 'INS', 'DUP'], ['DEL', 'INV', 'INS'], ['DUP', 'DEL', 'INS'], ['INV', 'DEL', 'INS'], ['DEL', 'DUP', 'INV']]
hotspots = [(10500, 14500), (20500, 26500), (44000, 47500), (68000, 70500), (91000, 96500)]
recs = []
n = 0
def add(pos, ref, alt, info, qual=None):
    global n
    n += 1
    q = qual if qual is not None else rng.choice([60, 60, 60, 45, 30, 20, 12])
    filt = 'PASS' if q >= 30 else 'LowQual'
    recs.append((pos, f'v{n}', ref, alt, q, filt, info))
for (a, b) in hotspots:
    for _ in range(rng.randint(6, 9)):   # SNVs
        p = rng.randint(a, b); r = seq[p - 1]
        add(p, r, rng.choice([c for c in 'ACGT' if c != r]), 'SVTYPE=SNV')
    for _ in range(rng.randint(3, 5)):   # small deletions and insertions
        p = rng.randint(a, b)
        if rng.random() < 0.5:
            L = rng.randint(2, 12); add(p, seq[p - 1:p + L], seq[p - 1], f'SVTYPE=INDEL;SVLEN=-{L}')
        else:
            L = rng.randint(2, 12); ins = ''.join(rng.choice('ACGT') for _ in range(L))
            add(p, seq[p - 1], seq[p - 1] + ins, f'SVTYPE=INDEL;SVLEN={L}')
    for kind in kinds[hotspots.index((a, b))]:   # structural variants
        p = rng.randint(a, b - 1500)
        L = rng.randint(300, 1400)
        if kind == 'INS':
            add(p, seq[p - 1], '<INS>', f'SVTYPE=INS;END={p};SVLEN={L}')
        else:
            add(p, seq[p - 1], f'<{kind}>', f'SVTYPE={kind};END={p + L};SVLEN={-L if kind == "DEL" else L}')
# Breakends joining hotspots, drawn as chords
for (i, j) in [(0, 2), (1, 4), (2, 3), (0, 4), (1, 3)]:
    p = rng.randint(*hotspots[i]); q = rng.randint(*hotspots[j])
    add(p, seq[p - 1], f'{seq[p - 1]}[chr1:{q}[', f'SVTYPE=BND;CHR2=chr1;END={q}', qual=60)
recs.sort()
with open(root + '/test/demo_variants.vcf', 'w') as out:
    out.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=120000>\n')
    out.write('##FILTER=<ID=LowQual,Description="Quality below 30">\n')
    out.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Variant type">\n')
    out.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n')
    out.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">\n')
    out.write('##INFO=<ID=CHR2,Number=1,Type=String,Description="Chromosome of END">\n')
    out.write('##ALT=<ID=DEL,Description="Deletion">\n##ALT=<ID=DUP,Description="Duplication">\n')
    out.write('##ALT=<ID=INV,Description="Inversion">\n##ALT=<ID=INS,Description="Insertion">\n')
    out.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    for (pos, vid, ref, alt, q, filt, info) in recs:
        out.write(f'chr1\t{pos}\t{vid}\t{ref}\t{alt}\t{q}\t{filt}\t{info}\n')
print(len(recs), 'records')
