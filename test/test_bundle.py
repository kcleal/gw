#!/usr/bin/env python3
"""Bundles (.gw.zip): what goes in, that they look the same when opened, and that a bad one can do no harm.

Requires a built ./gw and samtools on PATH. Everything is written to a temporary directory.
    python3 test/test_bundle.py
"""
import gzip
import os
import pathlib
import random
import re
import shutil
import subprocess
import tempfile
import unittest
import zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
GW = ROOT / 'gw'
LENGTHS = {'chr1': 400000, 'chr2': 300000, 'chr3': 50000}


def tool(*args):
    return subprocess.run([str(a) for a in args], check=True, capture_output=True, text=True).stdout


class Bundle(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not GW.is_file() or not shutil.which('samtools'):
            raise unittest.SkipTest('Build gw and install samtools first')
        cls.temp = tempfile.TemporaryDirectory(prefix='gw-bundle-test-')
        cls.root = root = pathlib.Path(cls.temp.name)
        cls.unpacked = root / 'unpacked'  # where GW puts the files of a bundle
        cls.unpacked.mkdir()
        rng = random.Random(1)
        cls.seq = {c: ''.join(rng.choices('ACGT', k=n)) for c, n in LENGTHS.items()}
        with open(root / 'ref.fa', 'w') as f:
            for c, s in cls.seq.items():
                f.write('>' + c + '\n' + '\n'.join(s[i:i + 60] for i in range(0, len(s), 60)) + '\n')
        tool('samtools', 'faidx', root / 'ref.fa')

        def read(name, flag, chrom, pos, mchrom='*', mpos=0, tags=''):
            return (chrom, pos, f'{name}\t{flag}\t{chrom}\t{pos}\t60\t100M\t{mchrom}\t{mpos}\t0\t'
                                f'{cls.seq[chrom][pos - 1:pos + 99]}\t{"I" * 100}{tags}\n')
        rows = [read(f'r{i}', 0, 'chr1', 90000 + i * 37) for i in range(1000)]
        rows += [read(f'x{i}', 0, 'chr2', 40000 + i * 50) for i in range(500)]
        rows += [read('pair', 97, 'chr1', 100100, 'chr2', 200000), read('pair', 145, 'chr2', 200000, 'chr1', 100100)]
        rows += [read('near', 97, 'chr1', 100150, 'chr1', 300000), read('near', 145, 'chr1', 300000, 'chr1', 100150)]
        rows += [read('split', 0, 'chr1', 100200, tags='\tSA:Z:chr3,1000,+,100M,60,0;'),
                 read('split', 2048, 'chr3', 1000, tags='\tSA:Z:chr1,100200,+,100M,60,0;')]
        rows += [read('nobody', 0, 'chr2', 200010), read('stranger', 0, 'chr3', 1010)]
        order = list(LENGTHS)
        rows.sort(key=lambda r: (order.index(r[0]), r[1]))
        (root / 'a.sam').write_text('@HD\tVN:1.6\tSO:coordinate\n' + ''.join(f'@SQ\tSN:{c}\tLN:{n}\tUR:/home/secret/ref.fa\n' for c, n in LENGTHS.items())
                                    + '@RG\tID:one\tSM:sampleA\n@PG\tID:bwa\tPN:bwa\tCL:bwa mem /home/secret/x.fq\n@CO\t/home/secret\n' + ''.join(r[2] for r in rows))
        tool('samtools', 'view', '--no-PG', '-b', '-o', root / 'a.bam', root / 'a.sam')
        tool('samtools', 'index', root / 'a.bam')
        tool('samtools', 'view', '--no-PG', '-C', '-T', root / 'ref.fa', '-o', root / 'a.cram', root / 'a.bam')
        tool('samtools', 'index', root / 'a.cram')

        head = '##fileformat=VCFv4.2\n' + ''.join(f'##contig=<ID={c},length={n}>\n' for c, n in LENGTHS.items()) + \
               '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n' \
               '##FILTER=<ID=low,Description="l">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        cls.sites = [('chr1', p, f'v{p}') for p in range(10000, 390000, 10000)] + [('chr2', p, f'w{p}') for p in range(10000, 290000, 10000)]
        body = ''.join(f'{c}\t{p}\t{i}\t{cls.seq[c][p - 1]}\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={p + 300}\n' for c, p, i in cls.sites)
        (root / 'v.vcf').write_text(head + body)
        with open(root / 'v.vcf.gz', 'wb') as f:
            subprocess.run(['bgzip', '-c', str(root / 'v.vcf')], stdout=f, check=True)
        tool('tabix', '-p', 'vcf', root / 'v.vcf.gz')
        if shutil.which('bcftools'):
            tool('bcftools', 'view', '-Ob', '-o', root / 'v.bcf', root / 'v.vcf')
            tool('bcftools', 'index', root / 'v.bcf')

        bed = ''.join(f'{c}\t{p}\t{p + 400}\tb{p}\t0\t+\n' for c in ('chr1', 'chr2') for p in range(1000, 250000, 1000))
        (root / 'plain.bed').write_text('track name="x"\n' + bed)
        (root / 'other.bed').write_text(bed.replace('chr', ''))  # 1, not chr1
        gff = ''
        for c in ('chr1', 'chr2'):
            for g in range(60000, 160000, 20000):
                gff += f'{c}\tt\tgene\t{g}\t{g + 15000}\t.\t+\t.\tID=g{c}{g};Name=G{g}\n{c}\tt\tmRNA\t{g}\t{g + 15000}\t.\t+\t.\tID=t{c}{g};Parent=g{c}{g}\n'
                gff += ''.join(f'{c}\tt\texon\t{e}\t{e + 200}\t.\t+\t.\tParent=t{c}{g}\n' for e in range(g, g + 15000, 2000))
        (root / 'genes.gff3').write_text('##gff-version 3\n' + gff)
        for name, kind, text in (('index.bed.gz', 'bed', bed), ('genes_idx.gff3.gz', 'gff', gff)):
            if kind == 'gff':
                text = ''.join(sorted(text.splitlines(True), key=lambda l: (l.split('\t')[0], int(l.split('\t')[3]))))
            (root / name[:-3]).write_text(text)
            tool('bgzip', '-f', root / name[:-3])
            tool('tabix', '-p', kind, root / name)
        (root / 'cov.bedgraph').write_text(''.join(f'chr1\t{p}\t{p + 100}\t{p % 700}\n' for p in range(50000, 150000, 100)))
        (root / 'pairs.bedpe').write_text('chr1\t100100\t100200\tchr2\t200000\t200100\tp1\n'
                                         'chr2\t10\t20\tchr1\t100300\t100400\tp2\nchr2\t10\t20\tchr2\t50\t60\tp3\n')

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def gw(self, *args, ok=True):
        env = dict(os.environ, TMPDIR=str(self.unpacked), TEMP=str(self.unpacked), TMP=str(self.unpacked))
        r = subprocess.run([str(GW), *map(str, args)], cwd=self.root, capture_output=True, text=True, timeout=60, env=env)
        self.assertEqual(r.returncode == 0, ok, r.stdout + r.stderr)
        left = [p.name for p in self.unpacked.iterdir()]
        for name in left:
            shutil.rmtree(self.unpacked / name)
        self.assertEqual(left, [], 'files were left behind')
        return r

    def export(self, name, *args, options='', commands=(), region='chr1:100000-100500'):
        """Draws a view and exports it, and checks that the bundle draws the same"""
        before, after, out = self.root / 'before.png', self.root / 'after.png', self.root / name
        regions = [x for r in region.split() for x in ('-r', r)]
        more = [x for c in commands for x in ('-c', c)]
        draw = ['-n', '-d', '900x700']
        self.gw(self.root / 'ref.fa', *args, *regions, *draw, '-f', before, *more, '-c', f'export-bundle {out} {options}')
        self.gw(out, *draw, '-f', after)
        self.assertEqual(before.read_bytes(), after.read_bytes(), 'it looks different when opened')
        folder = self.root / (name + '.d')
        shutil.rmtree(folder, ignore_errors=True)
        with zipfile.ZipFile(out) as z:
            self.assertIsNone(z.testzip())
            z.extractall(folder)
        return {p.relative_to(folder).as_posix(): p for p in folder.rglob('*') if p.is_file()}

    def names(self, bam):
        return sorted(l.split('\t')[0] for l in tool('samtools', 'view', bam).splitlines())

    def test_reads_and_reference(self):
        files = self.export('reads.gw.zip', '-b', self.root / 'a.bam')
        bam, ref = files['1/a.bam'], files['reference/ref.fa.gz']
        got = self.names(bam)
        self.assertEqual(got.count('pair'), 2)
        self.assertEqual(got.count('near'), 2)
        self.assertEqual(got.count('split'), 2)
        self.assertNotIn('nobody', got)
        self.assertNotIn('stranger', got)
        inside = tool('samtools', 'view', self.root / 'a.bam', 'chr1:99001-101500')
        self.assertEqual(inside, tool('samtools', 'view', bam, 'chr1:99001-101500'))
        self.assertEqual(len(got), len(inside.splitlines()) + 3)
        head = tool('samtools', 'view', '-H', '--no-PG', bam)
        self.assertNotIn('secret', head)
        self.assertIn('SM:sampleA', head)
        self.assertEqual(files['reference/ref.fa.gz.fai'].read_text().split()[:2], ['chr1', '400000'])

        def bases(where):
            return ''.join(tool('samtools', 'faidx', ref, where).split('\n')[1:])
        self.assertEqual(bases('chr1:100000-100500'), self.seq['chr1'][99999:100500])
        self.assertEqual(bases('chr2:200000-200099'), self.seq['chr2'][199999:200099])
        self.assertEqual(set(bases('chr1:1000-50000')), {'N'})
        self.assertEqual(len(gzip.decompress(ref.read_bytes()).replace(b'\n', b'')), sum(LENGTHS.values()) + len('>chr1>chr2>chr3'))
        self.assertNotIn('secret', ''.join(p.read_text(errors='ignore') for p in files.values() if p.suffix in ('.ini', '.txt')))

    def test_options(self):
        files = self.export('small.gw.zip', '-b', self.root / 'a.bam', options='pad=0 no-mates')
        got = self.names(files['1/a.bam'])
        self.assertEqual(got.count('pair'), 1)
        self.assertEqual(len(got), len(tool('samtools', 'view', self.root / 'a.bam', 'chr1:100000-100500').splitlines()))
        # Places that overlap do not give reads twice
        files = self.export('two.gw.zip', '-b', self.root / 'a.bam', region='chr1:100000-100500 chr1:100300-100900 chr2:45000-45500')
        lines = tool('samtools', 'view', files['1/a.bam']).splitlines()
        self.assertEqual(len(lines), len(set(lines)))
        self.assertTrue(any('\tchr2\t45' in l for l in lines))
        for bad in ('pad=x', 'pad=-1'):
            self.gw(self.root / 'ref.fa', '-r', 'chr1:1000-2000', '-n', '-f', self.root / 'x.png', '-c', f'export-bundle {self.root}/bad {bad}', ok=False)

    def test_cram(self):
        files = self.export('cram.gw.zip', '-b', self.root / 'a.cram')
        self.assertIn('1/a.bam', files)

    def test_tracks(self):
        tracks = ['plain.bed', 'other.bed', 'index.bed.gz', 'genes.gff3', 'genes_idx.gff3.gz', 'cov.bedgraph', 'pairs.bedpe']
        args = [x for t in tracks for x in ('--track', self.root / t)]
        files = self.export('tracks.gw.zip', '-b', self.root / 'a.bam', *args)

        def lines(n, name):
            data = files[f'{n}/{name}'].read_bytes()
            return [l for l in (gzip.decompress(data) if name.endswith('.gz') else data).decode().splitlines()]
        beds = ['b99000', 'b100000', 'b101000']
        self.assertEqual([l.split('\t')[3] for l in lines(2, 'plain.bed')[1:]], beds)
        self.assertEqual([l.split('\t')[0] for l in lines(3, 'other.bed')], ['1'] * 3)
        self.assertEqual([l.split('\t')[3] for l in lines(4, 'index.bed.gz')], beds)
        for n, name in ((5, 'genes.gff3'), (6, 'genes_idx.gff3.gz')):  # all 8 exons of the gene in view
            self.assertEqual(sum('\texon\t' in l for l in lines(n, name)), 8, name)
        self.assertEqual([l.split('\t')[6] for l in lines(8, 'pairs.bedpe')], ['p1', 'p2'])
        self.assertLess(len(lines(7, 'cov.bedgraph')), 40)

    def test_view_is_kept(self):
        files = self.export('view.gw.zip', '-b', self.root / 'a.bam', '-b', self.root / 'a.cram', '--theme', 'igv', '--track', self.root / 'plain.bed',
                            commands=['filter mapq >= 10', 'name bam1 Tumour one', 'marker chr1:100200', 'ylim 30'])
        self.assertIn('Tumour one', files['session.ini'].read_text())
        self.assertNotIn('name bam0', files['session.ini'].read_text())
        # File names shown or not: one of these is the other way round from this computer's settings
        self.export('labels_off.gw.zip', '-b', self.root / 'a.bam', '--track', self.root / 'plain.bed', commands=['labels'])

    def test_variants(self):
        for name in ('v.vcf', 'v.vcf.gz', 'v.bcf'):
            if not (self.root / name).exists():
                continue
            with self.subTest(name):
                out = self.root / 'var.gw.zip'
                run = [self.root / 'ref.fa', '-b', self.root / 'a.bam', '-r', 'chr1:100000-100500', '-n', '-f', self.root / 'x.png', '-c', f'load tiled {self.root / name}']
                self.gw(*run, '-c', f'export-bundle {out}')
                self.gw(*run, '-c', f'export-bundle {self.root}/all all')
                for bundle, n in ((out, 1), (self.root / 'all.gw.zip', len(self.sites))):
                    with zipfile.ZipFile(bundle) as z:
                        data = z.read(f'2/{name}')
                    (self.root / ('got_' + name)).write_bytes(data)
                    if name != 'v.vcf':
                        self.assertTrue(any(i.startswith(f'2/{name}.') for i in zipfile.ZipFile(bundle).namelist()))
                    rows = (tool('bcftools', 'view', '-H', self.root / ('got_' + name)) if name.endswith('.bcf')
                            else (gzip.decompress(data) if name.endswith('.gz') else data).decode())
                    self.assertEqual(len([r for r in rows.splitlines() if r[0] != '#']), n, bundle)
                    self.gw(bundle, '-n', '-f', self.root / 'y.png')

    def test_labels(self):
        labels = self.root / 'labels.tsv'
        labels.write_text('#chrom\tpos\tvariant_ID\tlabel\tvar_type\tlabelled_date\tvariant_filename\tcomment\n'
                          'chr1\t100000\tv100000\tFIXABLE\tDEL\t2026-01-01\tv.vcf\tlook again\n'
                          'chr1\t300000\tv300000\tFIXABLE\tDEL\t2026-01-01\tv.vcf\tfar away\n')
        run = [self.root / 'ref.fa', '-b', self.root / 'a.bam', '-r', 'chr1:100000-100500', '-n', '-f', self.root / 'x.png',
               '-c', f'load tiled {self.root}/v.vcf', '-c', f'load labels {labels}', '-c', 'goto chr1:100000-100500']
        self.gw(*run, '-c', f'export-bundle {self.root}/lab.gw.zip')
        kept = zipfile.ZipFile(self.root / 'lab.gw.zip').read('labels.tsv').decode()
        self.assertIn('look again', kept)
        self.assertNotIn('far away', kept)
        out = self.root / 'labels_out.tsv'
        self.gw(self.root / 'lab.gw.zip', '-n', '-f', self.root / 'x.png', '-c', f'save {out}')
        self.assertIn('look again', out.read_text())

    def test_bad_folder(self):
        r = self.gw(self.root / 'ref.fa', '-n', '-r', 'chr1:1-2000', '-f', self.root / 'x.png', '-c', 'export-bundle /no/such/folder/x.gw.zip', ok=False)
        self.assertIn('no folder', r.stdout + r.stderr)

    def test_saved_session(self):
        """A session of a bundle's files works later, when they have to be unpacked again"""
        self.export('sess.gw.zip', '-b', self.root / 'a.bam')
        first, second, third = (self.root / f'{n}.png' for n in ('s1', 's2', 's3'))
        ini = self.root / 'later.ini'
        self.gw(self.root / 'sess.gw.zip', '-n', '-f', first, '-c', f'save {ini}')
        self.assertIn('sess.gw.zip', ini.read_text())
        self.gw(self.root / 'ref.fa', '-n', '-r', 'chr3:1-100', '-f', second, '-c', f'load session {ini}', '-c', f'save {self.root}/again.ini')
        self.assertEqual(first.read_bytes(), second.read_bytes())
        self.gw(self.root / 'ref.fa', '-n', '-r', 'chr3:1-100', '-f', third, '-c', f'load {self.root}/again.ini')
        self.assertEqual(first.read_bytes(), third.read_bytes())
        # And a bundle of a bundle
        self.gw(self.root / 'sess.gw.zip', '-n', '-f', first, '-c', f'export-bundle {self.root}/copy.gw.zip')
        self.gw(self.root / 'copy.gw.zip', '-n', '-f', second)
        self.assertEqual(first.read_bytes(), second.read_bytes())

    def altered(self, change):
        """A copy of a good bundle with its files changed by change(dict of name: data)"""
        if not (self.root / 'base.gw.zip').exists():
            self.export('base.gw.zip', '-b', self.root / 'a.bam')
        with zipfile.ZipFile(self.root / 'base.gw.zip') as z:
            files = {n: z.read(n) for n in z.namelist()}
        change(files)
        out = self.root / 'altered.gw.zip'
        with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
            for n, data in files.items():
                z.writestr(n, data)
        return out

    def refused(self, path, why=''):
        r = self.gw(path, '-n', '-f', self.root / 'bad.png', ok=False)
        self.assertIn('could not open', r.stdout + r.stderr)
        self.assertIn(why, r.stdout + r.stderr)

    def test_bad_files(self):
        for name in ('../out.txt', f'{self.root}/out.txt', '/out.txt', 'a/../../out.txt', 'c:out.txt', 'a\\..\\out.txt', '.hidden', 'a/b/c.txt', 'nul\x01'):
            with self.subTest(name):
                self.refused(self.altered(lambda f: f.update({name: b'x'})), 'not allowed')
        self.assertFalse((self.root / 'out.txt').exists())
        good = self.altered(lambda f: None).read_bytes()
        for label, data in (('cut', good[:len(good) // 2]), ('empty', b''), ('text', b'hello' * 100), ('changed', good[:5000] + bytes([good[5000] ^ 255]) + good[5001:])):
            with self.subTest(label):
                (self.root / 'broken.gw.zip').write_bytes(data)
                self.refused(self.root / 'broken.gw.zip')
        rng = random.Random(2)
        for _ in range(40):  # damaged anywhere: refused or opened, but never a crash
            data = bytearray(good)
            for _ in range(3):
                data[rng.choice((rng.randrange(len(data)), len(data) - 1 - rng.randrange(700)))] = rng.randrange(256)
            (self.root / 'broken.gw.zip').write_bytes(data)
            r = subprocess.run([str(GW), str(self.root / 'broken.gw.zip'), '-n', '-f', str(self.root / 'bad.png')], capture_output=True, timeout=60)
            self.assertGreaterEqual(r.returncode, 0, r.stderr)
        self.refused(self.altered(lambda f: f.pop('session.ini')), 'not a GW bundle')

    def test_can_not_reach_out(self):
        """Files outside the bundle, addresses and other commands in its session are ignored"""
        out = self.root / 'written.txt'

        def change(f):
            s = f['session.ini'].decode()
            s = s.replace('[data]', f'[data]\ntrack0={self.root}/plain.bed\ntrack1=https://example.com/x.bed\nbam1=../a.bam')
            s = s.replace('[data]', f'[commands]\n0=save {out}\n1=load {self.root}/plain.bed\n2=write-bam {self.root}/w.bam\n3=name bam0 fine\n[data]', 1)
            f['session.ini'] = s.encode()
        path = self.altered(change)
        ini = self.root / 'reach.ini'
        self.gw(path, '-n', '-f', self.root / 'ok.png', '-c', f'save {ini}')
        saved = ini.read_text()
        self.assertNotIn('plain.bed', saved)
        self.assertNotIn('example.com', saved)
        self.assertIsNone(re.search(r'^bam1', saved, re.M))
        self.assertFalse(out.exists() or (self.root / 'w.bam').exists())

    def test_zipped_again(self):
        """Unpacked by someone, and the folder zipped by macOS"""
        def change(f):
            inside = {f'my view/{n}': d for n, d in f.items()}
            f.clear()
            f.update(inside)
            f['__MACOSX/my view/._session.ini'] = b'x'
            f['my view/.DS_Store'] = b'x'
        self.gw(self.altered(change), '-n', '-f', self.root / 'z.png')

    def test_names(self):
        self.altered(lambda f: None)
        for given in ('n1', 'n1.gw', 'n1.zip', 'n1.gw.zip'):
            self.gw(self.root / 'base.gw.zip', '-n', '-f', self.root / 'x.png', '-c', f'export-bundle {self.root}/{given}')
            self.assertEqual([p.name for p in self.root.glob('n1*')], ['n1.gw.zip'], given)
            (self.root / 'n1.gw.zip').unlink()
        again = self.root / 'base.gw (1).zip'  # as a browser names a second download
        shutil.copyfile(self.root / 'base.gw.zip', again)
        self.gw(again, '-n', '-f', self.root / 'x.png')
        self.gw(again, '-n', '-f', self.root / 'x.png', '-c', f'load {again}')

    def test_command_line(self):
        self.altered(lambda f: None)
        for extra in (['-b', 'a.bam'], ['-r', 'chr1:1-100'], ['-v', 'v.vcf'], ['--track', 'plain.bed']):
            r = self.gw(self.root / 'base.gw.zip', *extra, '-n', '-f', self.root / 'x.png', ok=False)
            self.assertIn('bundle has its own files', r.stderr)
        self.gw(self.root / 'missing.gw.zip', '-n', '-f', self.root / 'x.png', ok=False)


if __name__ == '__main__':
    unittest.main()
