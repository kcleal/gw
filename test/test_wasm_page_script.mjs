// The page's own command queue and window.gw (deps/wasm/shell.html), with a stand-in for the C++ frame loop.
// Usage: node test/test_wasm_page_script.mjs
import assert from 'node:assert/strict';
import fs from 'node:fs';
import vm from 'node:vm';

const html = fs.readFileSync(new URL('../deps/wasm/shell.html', import.meta.url), 'utf8');
const source = html.match(/<script>\n([\s\S]*?)<\/script>/)[1].replace(/import\('\.\/[a-z-]+\.mjs'\)/g, 'Promise.resolve({})');

function page({hidden = false, search = '', answers = {}, redraws = 0} = {}) {
    const frames = [], timers = [], ran = [];
    const element = () => ({style: {}, addEventListener() {}, dispatchEvent() {}, focus() {}, blur() {}, clientWidth: 100, clientHeight: 100});
    const elements = {};
    const context = {
        console: {log() {}, warn() {}, error() {}}, URL, URLSearchParams, AbortController, performance, Promise,
        location: {search, hash: '', href: 'https://gw.test/' + search}, setTimeout, clearTimeout,
        setInterval: fn => timers.push(fn), addEventListener() {},
        requestAnimationFrame: fn => frames.push(fn),
        document: {hidden, referrer: '', addEventListener() {}, getElementById: id => elements[id] ??= element()},
        UTF8ToString: text => text,
    };
    context.window = context.parent = context;
    vm.runInNewContext(source, context);
    const Module = context.Module;
    const state = {shared: {regions: ['chr1:1-100']}};
    let left = 0;
    // As startUIwasm: run one command, draw, then publish the state, on every frame
    function cppFrame() {
        if (Module.gwCommandQueue.length && !Module.gwDrawing) {
            Module.gwActiveCommand = Module.gwCommandQueue.shift();
            ran.push(Module.gwActiveCommand.text);
            Module.gwPublishState(state);
            Module.gwCompleteCommand(answers[Module.gwActiveCommand.text] ?? '');
            left = redraws;
        }
        Module.gwPublishState(state, left-- > 0);
        context.requestAnimationFrame(cppFrame);
    }
    Module.callMain = () => context.requestAnimationFrame(cppFrame);
    Module._gw_command_list = () => 'sort\t\tgroup\tSort reads\tReads\nhelp\th man\t\tShow help\tGeneral\n';
    Module._gw_wants_text_input = () => 0;
    const settle = () => new Promise(resolve => setImmediate(resolve));
    return {
        gw: context.gw, Module, ran, start: () => context.startGW(),
        async frame(count = 1) { while (count--) { frames.splice(0).forEach(fn => fn()); await settle(); } },
        async tick(count = 1) { while (count--) { timers.forEach(fn => fn()); await settle(); } },
    };
}
const settled = async promise => {
    let done = false; promise.then(() => { done = true; });
    await new Promise(resolve => setImmediate(resolve)); return done;
};

{   // Order, output and errors
    const p = page({search: '?cmd=first', answers: {bad: "Error: 'bad' is not a command\n", 'man load': '\nIf it says an error\n', odd: 'Why\nError: not applied\n'}});
    assert.equal(p.gw.state(), null);
    const results = Promise.all(['a', 'bad', 'man load', 'odd', 'quit', 'a\nb', 7].map(p.gw.run));
    p.start(); await p.frame(14);
    assert.equal((await p.gw.ready).ok, true);
    const [a, bad, man, odd, quit, lines, number] = await results;
    assert.deepEqual(p.ran, ['first', 'a', 'bad', 'man load', 'odd']);  // the link's own commands come first
    assert.equal(a.ok, true); assert.equal(a.error, null); assert.equal(a.state.regions[0], 'chr1:1-100');
    assert.equal(bad.ok, false); assert.equal(bad.error, "'bad' is not a command");
    assert.equal(man.ok, true, 'text that only mentions an error is not one'); assert.equal(man.output, 'If it says an error');
    assert.equal(odd.ok, false); assert.equal(odd.error, 'Why\nError: not applied');
    for (const refused of [quit, lines, number]) assert.match(refused.error, /Invalid browser command/);
    const [sort, help] = p.gw.commands();
    assert.equal(sort.aliases.length, 0); assert.equal(help.aliases.join(), 'h,man'); assert.equal(help.category, 'General');
}
{   // Not answered until GW stops changing the picture
    const p = page({redraws: 2});
    p.start(); await p.frame(4);
    const slow = p.gw.run('a'); await settled(slow);
    await p.frame(2); assert.equal(await settled(slow), false);
    await p.frame(1); assert.equal(await settled(slow), true);
}
{   // A link that fails, and GW stopping, are reported and leave nothing waiting
    const p = page({search: '?bam=https://x.test/a.bam', answers: {'load https://x.test/a.bam': 'Error: could not open it'}});
    p.start(); await p.frame(6);
    const ready = await p.gw.ready;
    assert.equal(ready.ok, false); assert.match(ready.error, /could not open it/);
    const waiting = p.gw.run('a'); await settled(waiting);
    p.Module.onAbort('out of memory');
    assert.match((await waiting).error, /GW has stopped: out of memory/);
    assert.match((await p.gw.run('b')).error, /GW has stopped/);
}
{   // In a hidden page the browser gives no frames: a timer draws them, only while there is work
    const p = page({hidden: true});
    p.start(); await p.tick(5);
    const result = p.gw.run('a'); await settled(result); await p.tick(2);
    assert.equal((await result).ok, true);
    const before = p.ran.length; let drawn = 0; const publish = p.Module.gwPublishState;
    p.Module.gwPublishState = (...args) => { ++drawn; publish(...args); };
    await p.tick(3); assert.equal(drawn, 0); assert.equal(p.ran.length, before);
}
console.log('PASS: window.gw order, output, errors, redraws, stopping and hidden pages');
