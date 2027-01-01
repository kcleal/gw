#!/usr/bin/env python3
"""Packs the web version of GW into one file that is built into the gw program, for 'gw --serve-network'.

    python3 pack_viewer.py FOLDER_WITH_GW_HTML OUTPUT

The file has a line for each part (name, size, type), an empty line, then the parts, compressed
with gzip as they are sent to browsers. src/share.cpp reads it.
"""
import gzip
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
START = b"<script>window.GW_ARGS=['--wait'];window.GW_SHARED=true;</script><script async src="


def main():
    built, output = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    page = (built / 'gw.html').read_bytes()
    if page.count(b'<script async src=') != 1:
        sys.exit('gw.html has changed: cannot find where its program is loaded')
    parts = [
        ('gw.html', 'text/html;charset=utf-8', page.replace(b'<script async src=', START)),
        ('follow.html', 'text/html;charset=utf-8', (HERE / 'follow.html').read_bytes()),
        ('gw.js', 'text/javascript', (built / 'gw.js').read_bytes()),
        ('gw.wasm', 'application/wasm', (built / 'gw.wasm').read_bytes()),
        ('online-files.mjs', 'text/javascript', (HERE / 'online-files.mjs').read_bytes()),
        ('local-files.mjs', 'text/javascript', (HERE / 'local-files.mjs').read_bytes()),
    ]
    packed = [(name, kind, gzip.compress(data, 9, mtime=0)) for name, kind, data in parts]
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(output.name + '.part')
    with open(temporary, 'wb') as out:
        for name, kind, data in packed:
            out.write(f'{name} {len(data)} {kind}\n'.encode())
        out.write(b'\n')
        for _, _, data in packed:
            out.write(data)
    temporary.replace(output)
    print(f'{output}: {output.stat().st_size / 1e6:.1f} MB')


if __name__ == '__main__':
    main()
