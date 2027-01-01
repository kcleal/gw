#!/usr/bin/env python3
"""Headless startup regressions; requires a built ./gw and samtools on PATH.

All fixtures and renders live in a temporary directory. Run from any directory:
    python3 test/test_startup_validation.py
"""
import gzip
import json
import os
import pathlib
import pty
import shutil
import signal
import socket
import ssl
import subprocess
import tempfile
import unittest
import urllib.error
import urllib.request

GW = pathlib.Path(__file__).resolve().parents[1] / 'gw'


class StartupValidation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not GW.is_file() or not shutil.which('samtools'):
            raise unittest.SkipTest('Build gw and install samtools first')
        cls.temp = tempfile.TemporaryDirectory(prefix='gw-startup-')
        cls.root = pathlib.Path(cls.temp.name)
        for chrom in ('1', 'chr1', 'other'):
            ref = cls.root / (chrom + '.fa')
            ref.write_text('>' + chrom + '\n' + 'A' * 500 + '\n')
            subprocess.run(['samtools', 'faidx', str(ref)], check=True)
        for chrom in ('1', 'chr1'):
            sam = cls.root / (chrom + '.sam')
            sam.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:' + chrom + '\tLN:500\n'
                           'read1\t0\t' + chrom + '\t451\t60\t50M\t*\t0\t0\t'
                           + 'A' * 50 + '\t' + 'I' * 50 + '\n')
            bam = cls.root / (chrom + '.bam')
            subprocess.run(['samtools', 'view', '-b', '-o', str(bam), str(sam)], check=True)
            subprocess.run(['samtools', 'index', str(bam)], check=True)
        shutil.copyfile(cls.root / '1.bam', cls.root / 'unindexed.bam')
        (cls.root / 'invalid.bam').write_text('invalid alignment header\n')

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def render(self, ref, bam, region, *extra):
        out = self.root / 'render.png'
        out.unlink(missing_ok=True)
        result = subprocess.run([str(GW), str(self.root / (ref + '.fa')),
                                 '-b', str(self.root / (bam + '.bam')),
                                 '-r', region, '-n', '-d', '600x350', '-f', str(out), *extra],
                                cwd=self.root, capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(out.read_bytes()[:8], b'\x89PNG\r\n\x1a\n')
        return result

    def test_contig_aliases_buffered_and_streamed(self):
        for ref, bam, region in [('1', 'chr1', 'chr1:440-500'),
                                  ('chr1', '1', 'chr1:440-500'),
                                  ('1', 'chr1', '1:440-500'),
                                  ('chr1', '1', '1:440-500')]:
            for extra in [('-c', 'sort strand'), ('-t', '1'), ('-t', '2')]:
                with self.subTest(ref=ref, bam=bam, region=region, extra=extra):
                    # Large regions exercise streamed drawing with one or multiple threads.
                    view = region if extra[0] == '-c' else region.split(':')[0] + ':1-2000000'
                    result = self.render(ref, bam, view, *extra)
                    self.assertNotIn('unknown sequence', result.stderr)
                    self.assertNotIn('reference has no bases', result.stderr)

    def test_unknown_contig(self):
        result = self.render('1', '1', 'absent:10-50')
        self.assertIn('reference has no bases', result.stderr)
        self.assertIn('unknown sequence', result.stderr)

    def test_missing_reference_contig(self):
        self.render('other', '1', '1:440-500')

    def test_out_of_bounds_reference(self):
        self.render('1', '1', '1:490-550')
        self.render('1', '1', '1:600-650')

    def test_invalid_alignment_inputs(self):
        for bam in ('unindexed', 'invalid', 'missing'):
            with self.subTest(bam=bam):
                result = subprocess.run([str(GW), str(self.root / '1.fa'), '-b',
                                         str(self.root / (bam + '.bam')), '-r', '1:10-50', '-n'],
                                        cwd=self.root, capture_output=True, text=True, timeout=30)
                self.assertGreater(result.returncode, 0, result.stderr)  # no fatal signal
                self.assertIn('Error:', result.stderr)

    def assert_clean_error(self, *args):
        result = subprocess.run([str(GW), *map(str, args)], cwd=self.root,
                                capture_output=True, text=True, timeout=30)
        self.assertGreater(result.returncode, 0, result.stderr)
        self.assertIn('Error:', result.stderr)
        self.assertNotIn('uncaught exception', result.stderr)
        self.assertNotIn('libc++abi', result.stderr)
        return result

    def test_missing_variants_before_window_creation(self):
        for suffix in ('vcf', 'vcf.gz', 'bcf', 'bed'):
            path = self.root / ('missing.' + suffix)
            for extra in ((), ('-n', '-o', self.root)):
                with self.subTest(suffix=suffix, extra=extra):
                    result = self.assert_clean_error(self.root / '1.fa', '-v', path, *extra)
                    self.assertIn(str(path), result.stderr)
                    self.assertNotIn('GLFW', result.stderr)
        # Validation also precedes the interactive genome picker.
        self.assert_clean_error('-v', self.root / 'missing.vcf')

    def test_build_index(self):
        data = self.root / 'to index'
        data.mkdir()
        bam, vcf, bcf, gff = (data / name for name in ('a.bam', 'a.vcf.gz', 'a.bcf', 'a.gff3.gz'))
        shutil.copyfile(self.root / '1.bam', bam)
        text = ('##fileformat=VCFv4.2\n##contig=<ID=1,length=500>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                '1\t455\tv1\tA\tT\t.\t.\t.\n')

        def view(*args):
            return [self.root / '1.fa', '-r', '1:440-500', '-n', '-d', '600x350', '-f', data / 'out.png', *args]

        # Without the option GW says how, and makes nothing
        for args in (view('-b', bam), [self.root / '1.fa', '-b', bam, '--serve-local']):
            self.assertIn('--build-index', self.assert_clean_error(*args).stderr)
        self.assertEqual([f.name for f in data.iterdir()], ['a.bam'])
        for path, ending in ((bam, '.bai'), (vcf, '.tbi'), (bcf, '.csi'), (gff, '.tbi')):
            if path != bam:
                if not shutil.which('bcftools') or not shutil.which('bgzip'):
                    continue
                if path == bcf:
                    subprocess.run(['bcftools', 'view', '-Ob', '-o', str(bcf)], input=text, text=True, check=True)
                else:
                    lines = text if path == vcf else '1\t.\tgene\t450\t460\t.\t+\t.\tID=g\n'
                    path.write_bytes(subprocess.run(['bgzip', '-c'], input=lines.encode(), capture_output=True, check=True).stdout)
            with self.subTest(path=path.name):
                args = view('--build-index', '-b' if path == bam else '--track', path)
                index = pathlib.Path(str(path) + ending)
                for again in (False, True):  # the second time there is nothing to do
                    result = subprocess.run([str(GW), *map(str, args)], capture_output=True, text=True, timeout=30)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual('Building' in result.stderr, not again)
                    made = made if again else index.stat().st_mtime_ns
                    self.assertEqual(index.stat().st_mtime_ns, made)
        # Files it can not be made for: the reason, and what to do
        reads = subprocess.run(['samtools', 'view', '-h', str(bam)], capture_output=True, text=True, check=True).stdout
        early = 'read2\t0\t1\t11\t60\t50M\t*\t0\t0\t' + 'A' * 50 + '\t' + 'I' * 50 + '\n'
        subprocess.run(['samtools', 'view', '-b', '-o', str(data / 'unsorted.bam')], input=reads + early, text=True, check=True)
        with gzip.open(data / 'plain.vcf.gz', 'wt') as out:
            out.write(text)
        for option, name, advice in (('-b', 'unsorted.bam', 'samtools sort'), ('--track', 'plain.vcf.gz', 'bgzip')):
            with self.subTest(name=name):
                self.assertIn(advice, self.assert_clean_error(*view('--build-index', option, data / name)).stderr)
        self.assertFalse([f for f in data.iterdir() if f.name.startswith(('unsorted.bam.', 'plain.vcf.gz.')) or f.suffix == '.part'])

    def test_variant_open_errors(self):
        invalid = self.root / 'invalid.vcf'
        invalid.write_text('invalid variant header\n')
        unindexed = self.root / 'unindexed.vcf.gz'
        with gzip.open(unindexed, 'wt') as out:
            out.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=500>\n'
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for path in (invalid, unindexed):
            with self.subTest(path=path):
                result = self.assert_clean_error(self.root / '1.fa', '-v', path, '-n', '-o', self.root)
                self.assertIn(str(path), result.stderr)

    def test_other_input_exceptions(self):
        for extra in (('-r', '1:50-10'), ('-d', 'invalid')):
            with self.subTest(extra=extra):
                self.assert_clean_error(self.root / '1.fa', '-n', *extra)
        invalid = self.root / 'invalid.bed'
        invalid.write_text('1\tinvalid\t100\n')
        self.assert_clean_error(self.root / '1.fa', '-n', '--track', invalid, '-r', '1:10-50')

    def headless(self, *args, text=True):
        return subprocess.run([str(GW), str(self.root / '1.fa'), '-b', str(self.root / '1.bam'), '-r', '1:440-500',
                               '-n', '-d', '600x350', *map(str, args)], cwd=self.root, capture_output=True, text=text, timeout=30)

    def test_failures_set_the_exit_code(self):
        out = self.root / 'fail.png'
        for args in (('-f', out, '-c', 'nonsense command'), ('-f', self.root / 'no_folder' / 'x.png'),
                     ('-f', out, '-c', 'snapshot no_folder/x.png')):
            with self.subTest(args=args):
                self.assertGreater(self.headless(*args).returncode, 0)
        self.assertTrue(out.is_file())  # the image is still written
        self.assertEqual(self.headless('-f', out, '-c', 'sort strand', '-c', 'count').returncode, 0)

    def test_image_format_follows_the_name(self):
        for name, start in (('a.PNG', b'\x89PNG'), ('a.pdf', b'%PDF'), ('a.svg', b'<?xml')):
            with self.subTest(name=name):
                result = self.headless('-f', self.root / name)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertTrue((self.root / name).read_bytes().startswith(start))
        for name in ('a.jpg', 'plain'):
            with self.subTest(name=name):
                self.assert_clean_error(self.root / '1.fa', '-n', '-r', '1:440-500', '-f', self.root / name)
                self.assertFalse((self.root / name).exists())
        self.assertEqual(self.headless('-f', self.root / 'plain', '--fmt', 'pdf').returncode, 0)
        self.assertTrue((self.root / 'plain').read_bytes().startswith(b'%PDF'))
        self.assertGreater(self.headless('--fmt', 'jpeg').returncode, 0)

    def test_only_the_image_on_stdout(self):
        for command in ('count', 'nonsense command'):
            with self.subTest(command=command):
                result = self.headless('-c', command, text=False)
                self.assertTrue(result.stdout.startswith(b'\x89PNG'))
                self.assertTrue(result.stdout.endswith(b'IEND\xaeB`\x82'))

    def test_labels_to_vcf_without_window_or_reference(self):
        vcf = self.root / 'calls.vcf'
        vcf.write_text('##fileformat=VCFv4.2\n##contig=<ID=1,length=500>\n'
                       '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                       '1\t100\ta\tA\tG\t60\t.\t.\n1\t200\t.\tA\tG\t60\t.\t.\n')
        rows = {'old': '1\t99\ta\tGOOD\tSNP\t\tcalls.vcf\t\tA>G\n1\t199\t.\tBAD\tSNP\t\tcalls.vcf\t\tA>G\n',
                'new': '1\t100\ta\tGOOD\tSNP\t\tcalls.vcf\t\tA>G\t1-based\n1\t200\t.\tBAD\tSNP\t\tcalls.vcf\t\tA>G\t1-based\n'}
        for name, text in rows.items():
            for extra in ((), ('-n',)):
                with self.subTest(labels=name, extra=extra):
                    labels, out = self.root / (name + '.tsv'), self.root / (name + '.out.vcf')
                    labels.write_text('#chrom\tpos\n' + text)
                    out.unlink(missing_ok=True)
                    result = subprocess.run([str(GW), '-v', str(vcf), '--in-labels', str(labels), '--out-vcf', str(out), *extra],
                                            cwd=self.root, capture_output=True, text=True, timeout=30)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    records = [r.split('\t') for r in out.read_text().splitlines() if r[0] != '#']
                    self.assertEqual([(r[1], r[6]) for r in records], [('100', 'GOOD'), ('200', 'BAD')])
        self.assert_clean_error('-v', vcf, '--out-vcf', self.root / 'none.vcf')

    def test_long_split_reads_are_linked(self):
        sam = self.root / 'split.sam'
        part = 'long\t{}\t1\t{}\t60\t{}\t*\t0\t0\t' + 'A' * 100 + '\t' + 'I' * 100 + '\tSA:Z:1,{},+,{},60,0;\n'
        sam.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:500\n'
                       + part.format(0, 101, '50M50S', 301, '50S50M') + part.format(2048, 301, '50S50M', 101, '50M50S'))
        bam = self.root / 'split.bam'
        subprocess.run(['samtools', 'view', '-b', '-o', str(bam), str(sam)], check=True)
        subprocess.run(['samtools', 'index', str(bam)], check=True)
        images = {}
        for link in ('none', 'sv', 'all'):
            self.render('1', 'split', '1:50-400', '--link', link, '-c', 'soft-clips off')
            images[link] = (self.root / 'render.png').read_bytes()
        self.assertNotEqual(images['none'], images['sv'])
        self.assertEqual(images['sv'], images['all'])

    def test_routes_from_ssh(self):
        """The link has the address SSH was used with, and there is a way round a firewall"""
        def lines(ssh, *args, **env):
            clean = {k: v for k, v in os.environ.items() if k not in ('SSH_CONNECTION', 'SLURM_SUBMIT_HOST', 'PBS_O_HOST', 'SGE_O_HOST', 'LSB_SUB_HOST')}
            gw = subprocess.Popen([str(GW), str(self.root / '1.fa'), *args], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                                  env=dict(clean, USER='me', **({'SSH_CONNECTION': ssh} if ssh else {}), **env))
            out = []
            for line in gw.stdout:
                out.append(line.strip())
                if line.startswith('Press'):
                    gw.send_signal(signal.SIGINT)
            errors = gw.communicate(timeout=10)[1]
            if 'without the web version' in errors:
                self.skipTest("this gw has no web version: run 'make viewer' and 'make'")
            links = [l for l in out if l.startswith('http')]
            return links, next((l for l in out if l.startswith('ssh ')), None)
        links, tunnel = lines('', '--serve-network')
        self.assertEqual((len(links), tunnel), (1, None))
        own, port = links[0].split('/')[2].split(':')
        if own.startswith('127.'):
            self.skipTest('this computer has no network')
        for reached in (own, '::ffff:' + own, '127.0.0.1', 'fe80::1%eth0'):
            with self.subTest(reached=reached):
                links, tunnel = lines(f'192.0.2.9 5000 {reached} 22', '--serve-network')
                scheme, host, path = links[0].split(':')[0], links[0].split('/')[2], links[0].split('/s/')[1]
                self.assertEqual(host.split(':')[0], own)
                p = host.split(':')[1]
                self.assertEqual(tunnel, f'ssh -N -L {p}:localhost:{p} me@{own}')
                self.assertEqual(links[1:], [f'{scheme}://localhost:{p}/s/{path}'])
        # A job started from a login node, which SSH was used to reach
        for ssh, env, login in (('192.0.2.9 5000 192.0.2.77 22', {}, '192.0.2.77'), ('', {'SLURM_SUBMIT_HOST': 'login1'}, 'login1'),
                                ('192.0.2.9 5000 192.0.2.77 22', {'SLURM_SUBMIT_HOST': 'login1'}, '192.0.2.77')):
            with self.subTest(login=login, ssh=ssh):
                links, tunnel = lines(ssh, '--serve-network', **env)
                host, p = links[0].split('/')[2].split(':')
                self.assertEqual((host, tunnel), (own, f'ssh -N -L {p}:{own}:{p} me@{login}'))
                links, tunnel = lines(ssh, '--serve-local', **env)
                p = links[0].split('/')[2].split(':')[1]
                self.assertEqual(tunnel, f'ssh -N -L {p}:localhost:{p} -J me@{login} me@{own}')
        self.assertIsNone(lines('', '--serve-network', SLURM_SUBMIT_HOST=socket.gethostname())[1])

    def test_no_image_to_a_terminal(self):
        def run(*args):
            master, slave = pty.openpty()
            r = subprocess.run([str(GW), str(self.root / '1.fa'), '-r', '1:440-500', '-n', *args], stdout=slave, stderr=subprocess.PIPE, text=True, timeout=30)
            os.close(slave)
            os.set_blocking(master, False)
            try:
                written = os.read(master, 100)
            except OSError:
                written = b''
            os.close(master)
            return r.returncode, r.stderr, written
        code, errors, written = run()
        self.assertEqual((code != 0, written), (True, b''))
        self.assertIn('--serve-network', errors)
        code, errors, written = run('-c', 'ylim 30')  # the commands were still of use
        self.assertEqual((code, written), (0, b''))
        self.assertIn('-f view.png', errors)
        self.assertEqual(run('-f', str(self.root / 'tty.png'))[:2], (0, ''))
        piped = subprocess.run([str(GW), str(self.root / '1.fa'), '-r', '1:440-500', '-n'], capture_output=True, timeout=30)
        self.assertEqual(piped.stdout[:4], b'\x89PNG')

    def check_password(self, data):
        """Nothing is given to someone who has not entered the password"""
        gw = subprocess.Popen([str(GW), '1.fa', '--serve-local'], cwd=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                              env=dict(os.environ, GW_SHARE_PASSWORD='corr\u00e9ct horse'))
        try:
            lines = []
            link = next(line.strip() for line in gw.stdout if lines.append(line) or line.startswith('http'))
            self.assertIn('GW_SHARE_PASSWORD', lines[0])
            self.assertNotIn('horse', ''.join(lines))

            def ask(name, body=None, cookie=''):
                request = urllib.request.Request(link + name, data=body, headers={'Cookie': cookie, 'Content-Type': 'text/plain'})
                try:
                    with urllib.request.urlopen(request, timeout=10) as reply:
                        return reply.status, reply.read(), reply.headers
                except urllib.error.HTTPError as error:
                    return error.code, error.read(), error.headers
            for name in ('', 'gw.html', 'follow.html', 'gw.js', 'view', 'here?id=a', 'picture?id=a', 'f/0/1.fa', 'f/0/1.fa.fai', 'nothing'):
                for cookie in ('', 'gw_pass=', 'gw_pass=wrong', 'other=1; gw_pass=' + 'A' * 24):
                    with self.subTest(name=name, cookie=cookie):
                        status, body, headers = ask(name, cookie=cookie)
                        self.assertEqual((status, headers['Cache-Control']), (401, 'no-store'))
                        self.assertNotIn(b'1.fa', body)
                        self.assertEqual(b'type="password"' in body, name == '' or name.endswith('.html'))
            self.assertEqual(ask('password', b'')[0], 403)
            status, _, headers = ask('password', 'corr\u00e9ct horse'.encode())
            self.assertEqual(status, 204)
            self.assertRegex(headers['Set-Cookie'], '^gw_pass=[A-Za-z0-9]{24}; Path=/s/[A-Za-z0-9]{24}; HttpOnly; SameSite=Lax$')
            cookie = 'first=1; ' + headers['Set-Cookie'].split(';')[0]
            self.assertEqual((ask('view', cookie=cookie)[0], ask('f/0/1.fa', cookie=cookie)[1]), (200, (data / '1.fa').read_bytes()))
            self.assertEqual([ask('password', b'correct horse')[0] for _ in range(11)], [403] * 10 + [429])
            self.assertEqual(ask('password', 'corr\u00e9ct horse'.encode())[0], 429)  # guessing right is no use now
            self.assertEqual(ask('view', cookie=cookie)[0], 200)  # those who are in stay in
        finally:
            gw.send_signal(signal.SIGINT)
            gw.communicate(timeout=10)

    def test_serve(self):
        data = self.root / 'served'
        data.mkdir()
        for name in ('1.fa', '1.fa.fai', '1.bam.bai'):
            shutil.copyfile(self.root / name, data / name.replace('1.bam', 'my +1.bam'))
        shutil.copyfile(self.root / '1.bam', data / 'my +1.bam')
        (data / 'secret.txt').write_text('secret')
        gw = subprocess.Popen([str(GW), '1.fa', '-b', 'my +1.bam', '-b', str(self.root / '1.bam'), '-r', '1:440-500', '--serve-local'],
                              cwd=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        try:
            link = next((line.strip() for line in gw.stdout if line.startswith('http')), None)
            if link is None and 'without the web version' in gw.stderr.read():
                self.skipTest("this gw has no web version: run 'make viewer' and 'make'")
            self.assertRegex(link, r'^http://localhost:[0-9]+/s/[A-Za-z0-9]{24}/$')

            def get(url, **headers):
                try:
                    with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=10) as reply:
                        return reply.status, reply.read(), reply.headers
                except urllib.error.HTTPError as error:
                    return error.code, error.read(), error.headers

            status, page, headers = get(link)
            self.assertEqual((status, headers['Content-Encoding']), (200, 'gzip'))
            self.assertIn(b'GW_SHARED=true', gzip.decompress(page))
            commands = json.loads(get(link + 'view')[1])['commands']
            self.assertEqual([c for c in commands if 'load' in c],
                             ['load genome @/f/0/1.fa', 'load @/f/1/my%20%2B1.bam', 'load @/f/2/1.bam'])
            self.assertEqual(commands[-1], 'goto 1:440-500')
            bam = (self.root / '1.bam').read_bytes()
            status, part, headers = get(link + 'f/1/my%20%2B1.bam', Range='bytes=10-29')
            self.assertEqual((status, part, headers['Content-Range']), (206, bam[10:30], f'bytes 10-29/{len(bam)}'))
            self.assertEqual(get(link + 'f/1/my%20%2B1.bam.bai')[0], 200)
            # The index in parts: one chromosome, or none, in a file that is otherwise the same
            index = (self.root / '1.bam.bai').read_bytes()
            chromosomes = int.from_bytes(index[4:8], 'little')
            status, part, headers = get(link + 'f/2/1.bam.bai?chrom=none')
            self.assertEqual((status, headers['X-GW-Index'], gzip.decompress(part)), (200, 'part', index[:8] + bytes(8 * chromosomes)))
            part = gzip.decompress(get(link + 'f/2/1.bam.bai?chrom=0')[1])
            self.assertTrue(len(part) > 8 + 8 * chromosomes and part[:12] == index[:12])
            for url in (f'f/2/1.bam.bai?chrom={chromosomes}', 'f/2/1.bam?chrom=0'):
                self.assertEqual(get(link + url)[0], 404)
            # The page to follow a view is there, though without a window there is none to follow
            self.assertEqual((get(link + 'follow.html')[0], get(link)[2]['Cache-Control']), (200, 'no-store'))
            status, _, headers = get(link + 'picture?id=a&after=0')
            self.assertEqual((status, headers['X-GW-Follow']), (204, 'off'))
            host = link[:link.index('/s/')]
            for url in (host + '/', host + '/s/wrong/view', link + 'f/1/secret.txt', link + 'f/1/..%2Fsecret.txt',
                        link + 'f/1/%2e%2e/secret.txt', link + 'secret.txt', link + 'f/0/1.bam'):
                with self.subTest(url=url):
                    self.assertEqual(get(url)[0], 404)
            # Another share takes the next port, also when something else has the usual one
            untrusting = ssl.create_default_context()
            untrusting.check_hostname = False
            untrusting.verify_mode = ssl.CERT_NONE
            encrypts = 'OpenSSL 3' not in subprocess.run(['make', '-n'], cwd=GW.parent, capture_output=True, text=True).stdout
            for where, off, scheme in ((['--serve-local'], '', 'http'), (['--serve-network'], '0', 'https' if encrypts else 'http'),
                                       (['-n', '--serve-network'], '1', 'http')):
                with self.subTest(where=where, off=off):
                    other = subprocess.Popen([str(GW), '1.fa', *where], cwd=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                                             env=dict(os.environ, GW_NO_ENCRYPTION=off))
                    try:
                        second = next((line.strip() for line in other.stdout if line.startswith('http')), '')
                        self.assertRegex(second, '^' + scheme + r'://[a-z0-9.]+:[0-9]+/s/')
                        self.assertNotEqual(second.split('/')[2].split(':')[1], host.split(':')[2])
                        with urllib.request.urlopen(second + 'view', timeout=10, context=untrusting) as reply:
                            self.assertIn('load genome', reply.read().decode())
                    finally:
                        other.send_signal(signal.SIGINT)
                        other.communicate(timeout=10)
            self.check_password(data)
            get(link + 'here?id=a')
            self.assertEqual(next(line.strip() for line in gw.stdout if 'viewing' in line), '1 person viewing')
        finally:
            gw.send_signal(signal.SIGINT)
            gw.communicate(timeout=10)
        self.assertEqual(gw.returncode, 0)
        for args in (('--port', '8090'), ('--serve-local', '--serve-network'), ('--serve-local', '--port', '0'), ('--serve-network', '-f', 'a.png')):
            with self.subTest(args=args):
                self.assert_clean_error(self.root / '1.fa', *args)


if __name__ == '__main__':
    unittest.main()
