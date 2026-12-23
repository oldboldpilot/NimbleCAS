#!/usr/bin/env python3
"""How much of NimbleCAS works as WebAssembly: compile every module with em++, then build the test
program of each and run it under node.

@author Olumuyiwa Oluwasanmi

    source emsdk/emsdk_env.sh; export EM_CACHE=<a folder of your own>; embuilder build sysroot libc++
    python3 scripts/wasm_survey.py <repository> <output directory> <jobs> [module ...]

Needs Emscripten 7.0.0 or later, whose libc++ has std::views::enumerate. Writes final.json (module ->
how it compiled) and tests.json (module -> how its tests went); what is there is not done again,
except that with modules named their tests run again, and what they print goes to <module>.out.
WASM_FLAGS adds flags to every step (-fwasm-exceptions -pthread, in a directory of its own),
WASM_NODE adds flags for node (--stack-size=60000). docs/architecture/wasm-build.md has the result.
"""
import json, os, pathlib, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
repo, out, jobs = pathlib.Path(sys.argv[1]).resolve(), pathlib.Path(sys.argv[2]).resolve(), int(sys.argv[3])
src = repo / 'src'
out.mkdir(exist_ok=True)
# WASM_FLAGS: more flags for every step, for example -fwasm-exceptions -pthread.
F = ['em++', '-std=c++23', '-fexperimental-library', '-O2', '-Wno-reserved-module-identifier', *os.environ.get('WASM_FLAGS', '').split()]
face, body, part_of = {}, {}, {}
helpers = set()
for p in sorted([*src.rglob('*.cpp*'), *(repo / 'tests').glob('*.cppm'), *(repo / 'tests/support').glob('*.cpp*')]):
    t = p.read_text('utf-8')
    if m := re.search(r'^(?:export )?module nimblecas\.([\w.]+:\w+);', t, re.M): face[m[1]] = p
    elif m := re.search(r'^export module nimblecas\.([\w.]+);', t, re.M):
        face[m[1]] = p
        if 'tests' in p.parts: helpers.add(m[1])
    elif m := re.search(r'^module nimblecas\.([\w.]+);', t, re.M): body.setdefault(m[1], []).append(p)
face['fastjson'] = repo / 'external/fastestjsoninthewest/modules/fastjson.cppm'
def imp(p, m):
    t = p.read_text('utf-8')
    got = set(re.findall(r'^(?:export\s+)?import\s+nimblecas\.([\w.]+)\s*;', t, re.M))
    got |= {m.split(':')[0] + ':' + q for q in re.findall(r'^(?:export\s+)?import\s+:(\w+)\s*;', t, re.M)}
    if re.search(r'^import fastjson;', t, re.M): got.add('fastjson')
    return got - {m}
needs = {m: imp(p, m) for m, p in face.items()}
units = {m: set().union(*[imp(u, m) for u in body.get(m, [])]) for m in face}
full = lambda m: m if m == 'fastjson' else 'nimblecas.' + m
safe = lambda m: m.replace(':', '-')
def closure(ds, edges=needs):
    seen, todo = set(), list(ds)
    while todo:
        d = todo.pop()
        if d not in seen:
            seen.add(d); todo += edges.get(d, [])
    return seen
linked = {m: needs[m] | units[m] for m in face}
state = {}
def run(args, **k):
    r = subprocess.run(args, cwd=out, capture_output=True, text=True, errors='replace', **k)
    e = [l for l in (r.stderr + r.stdout).splitlines() if 'error' in l]
    return r.returncode == 0, (e or (r.stderr + r.stdout).splitlines()[-1:] or [''])[0].replace(str(repo) + '/', '')[:240]
if not (out / 'std.o').exists():
    std = os.environ['EM_CACHE'] + '/sysroot/share/libc++/v1/std.cppm'
    print('std', run(F + ['--precompile', '-x', 'c++-module', std, '-o', 'std.pcm']), run(F + ['-fmodule-file=std=std.pcm', '-c', 'std.pcm', '-o', 'std.o']), flush=True)
flags = lambda ds: ['-fmodule-file=std=std.pcm'] + [f'-fmodule-file={full(d)}={safe(d)}.pcm' for d in sorted(ds)]
def interface(m):
    ds = closure(needs[m])
    bad = sorted(d for d in ds if state.get(d, ('missing',))[0] != 'ok')
    if bad: return m, ('blocked', ','.join(bad[:4]))
    ok, why = run(F + flags(ds) + ['--precompile', '-x', 'c++-module', str(face[m]), '-o', safe(m) + '.pcm'])
    return m, ('ok', '') if ok else ('interface', why)
def objects(m):
    if state[m][0] != 'ok': return m, state[m]
    ds = closure(needs[m] | units[m])
    bad = sorted(d for d in ds if state.get(d, ('missing',))[0] != 'ok')
    if bad: return m, ('blocked', ','.join(bad[:4]))
    ok, why = run(F + flags(ds | {m}) + ['-c', safe(m) + '.pcm', '-o', safe(m) + '.o'])
    if not ok: return m, ('object', why)
    for i, u in enumerate(body.get(m, [])):
        ok, why = run(F + flags(ds | {m}) + ['-c', str(u), '-o', f'{safe(m)}.{i}.o'])
        if not ok: return m, ('unit', u.name + ': ' + why)
    return m, ('ok', '')
final = {m: tuple(v) for m, v in json.load(open(out / 'final.json')).items()} if (out / 'final.json').exists() else {}
state = {m: v for m, v in final.items() if v[0] == 'ok'}
if set(face) - set(final):
    with ThreadPoolExecutor(jobs) as pool:
        left = set(face) - set(final)
        fresh = sorted(left)
        while left:
            ready = [m for m in left if not (closure(needs[m]) & left)]
            if not ready: print('cycle', sorted(left)); break
            for m, r in pool.map(interface, sorted(ready)): state[m] = r
            left -= set(ready)
        final |= dict(pool.map(objects, fresh))
    json.dump(final, open(out / 'final.json', 'w'))
def tally(d):
    count = {}
    for s, _ in d.values(): count[s] = count.get(s, 0) + 1
    return count
whole = {m: v for m, v in final.items() if ':' not in m and m != 'fastjson' and m not in helpers}
print(len(whole), 'modules', tally(whole), flush=True)
for m, (s, w) in sorted(final.items()):
    if s != 'ok': print(m, s, w, flush=True)
def test(m):
    t = repo / 'tests' / f'{m}_tests.cpp'
    if not t.exists(): return m, ('no test program', '')
    ds = closure(imp(t, '') | {m}, linked)
    bad = sorted(d for d in ds if final.get(d, ('missing',))[0] != 'ok')
    if bad: return m, ('blocked', ','.join(bad[:4]))
    objs = ['std.o'] + [f'{safe(d)}.o' for d in sorted(ds)] + [f'{safe(d)}.{i}.o' for d in sorted(ds) for i in range(len(body.get(d, [])))]
    ok, why = run(F + flags(ds) + ['-c', str(t), '-o', m + '.test.o'])
    if not ok: return m, ('test does not compile', why)
    ok, why = run(F + [m + '.test.o'] + objs + ['-o', m + '.test.js', '-sEXIT_RUNTIME=1', '-sSTACK_SIZE=8388608', '-sINITIAL_MEMORY=67108864', '-sALLOW_MEMORY_GROWTH=1', '-sNODERAWFS=1'])
    if not ok: return m, ('does not link', why)
    try:
        r = subprocess.run(['node', *os.environ.get('WASM_NODE', '').split(), m + '.test.js'], cwd=out, capture_output=True, text=True, errors='replace', timeout=300)
    except subprocess.TimeoutExpired:
        return m, ('over 300 s', '')
    finally:
        for f in (m + '.test.o', m + '.test.js', m + '.test.wasm'): (out / f).unlink(missing_ok=True)
    lines = [l for l in (r.stdout + r.stderr).splitlines() if not l.startswith('var Module')]
    if sys.argv[4:]: (out / (m + '.out')).write_text(chr(10).join(lines))
    if r.returncode == 0: return m, ('pass', '')
    bad = [l.strip() for i, l in enumerate(lines) if '[FAIL]' in l or 'Aborted' in l or 'RuntimeError' in l or l.startswith('         - ')]
    return m, ('fails', ' | '.join(bad[:4])[:400] or ' '.join(lines[-2:])[:300])
done = json.load(open(out / 'tests.json')) if (out / 'tests.json').exists() else {}
for m in sys.argv[4:]: done.pop(m, None)
todo = [m for m in sorted(whole) if final[m][0] == 'ok' and m not in done and (not sys.argv[4:] or m in sys.argv[4:])]
with ThreadPoolExecutor(jobs) as pool:
    for i, (m, r) in enumerate(pool.map(test, todo)):
        done[m] = r
        if i % 20 == 0 or i + 1 == len(todo): json.dump(done, open(out / 'tests.json', 'w'))
print('tests', tally(done))
for m, (s, w) in sorted(done.items()):
    if s != 'pass': print(m, '|', s, '|', w)
