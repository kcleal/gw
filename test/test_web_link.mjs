// The links made by 'web-link' (src/web_link.cpp), read by the web page's own code (deps/wasm/shell.html).
// The links come from testWebLink() in test_ui_interactions.cpp, which writes them to a temporary file:
//   node test/test_web_link.mjs [gw_web_links.tsv]
import assert from 'node:assert/strict';
import {existsSync, readFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';

const read = path => readFileSync(new URL(path, import.meta.url), 'utf8');
const page = read('../deps/wasm/shell.html');
const aliases = page.match(/var GENOME_ALIASES = \{[\s\S]*?\n    \};/)[0];
const startup = page.match(/function startupCommands\(params, openBams\) \{[\s\S]*?\n    \}/)[0];
const {startupCommands, GENOME_ALIASES} = new Function(`${aliases}\n${startup}\nreturn {startupCommands, GENOME_ALIASES};`)();

// The short genome names GW writes are those the page knows, for the same files
const known = [...read('../src/web_link.cpp').matchAll(/\{"(\w+)", "\w+", "(https:[^"]+)"\}/g)].map(m => [m[1], m[2]]);
assert.deepEqual(Object.fromEntries(known), GENOME_ALIASES);

const file = process.argv[2] || join(tmpdir(), 'gw_web_links.tsv');
if (!existsSync(file)) { console.error(`${file} is missing: run 'make test-ui' first`); process.exit(1); }
const lines = readFileSync(file, 'utf8').trim().split('\n');
for (const line of lines) {
    const [link, ...params] = line.split('\t');
    const url = new URL(link);
    assert.equal(url.href, link);  // nothing the browser would rewrite
    assert.equal(url.origin + url.pathname, 'https://kcleal.github.io/gw/app/');
    assert.equal(url.hash, '');
    assert.deepEqual([...url.searchParams].map(([key, value]) => `${key}=${value}`), params);
    // What the page then does, worked out from the values before they were encoded
    const all = key => params.filter(p => p.startsWith(key + '=')).map(p => p.slice(key.length + 1));
    const names = all('name');
    const expected = [
        ...all('theme').map(v => 'theme ' + v),
        ...all('genome').map(v => 'load genome ' + (GENOME_ALIASES[v] || v)),
        ...all('bam').map(v => 'load ' + v),
        ...names.flatMap((v, i) => v ? [`name bam${i} ${v}`] : []),
        ...all('track').map(v => 'load track ' + v),
        ...all('region'),
        ...all('grid').map(v => 'grid ' + v),
        ...all('tiled').map(v => 'load tiled ' + v),
        ...all('cmd')];
    assert.deepEqual(startupCommands(url.searchParams, 0), expected);
    for (const command of expected.filter(c => c.startsWith('load '))) assert.match(command, /^load (genome |track |tiled )?https:\/\/\S+$/);
}
console.log(`Web links: ${lines.length} read back by the page`);
