"""Revised Stage 4: ONE command that regenerates every Stage 4 revised output from the Stage 2 library.

    .venv/Scripts/python.exe experiments/stage4_revised/regenerate_all.py --quick        # minutes: verify + recompute the cheap stages
    .venv/Scripts/python.exe experiments/stage4_revised/regenerate_all.py --full --detach  # about 1.5-2 h on 12 workers, detached (WMI)
    .venv/Scripts/python.exe experiments/stage4_revised/regenerate_all.py --list           # stages, commands, outputs, rough times
    .venv/Scripts/python.exe experiments/stage4_revised/regenerate_all.py --full --dry-run # print the plan, run nothing

What it does
  * Stage 2 library: runs experiments/stage2/verify_library.py first (hashes + recomputed responses). Every later
    stage reads the Stage 2 library through its own runner; none reads a Stage 3/4 first-pass output except to
    reproduce it (4.3).
  * --quick  = verify + re-run the cheap stages in full (part 1, correlations) + re-AGGREGATE every checkpointed
    stage from its saved chunks (ensembles, new schemes, sensitivities, sweep, flint, offsets) + rebuild results_all.csv.
    The long sampling jobs are not repeated; their chunks are checked (count + digest) instead.
  * --full   = every runner from scratch order, resumable: each runner skips the chunks it already has, and a stage
    that finished OK with unchanged runner/upstream hashes is skipped (use --force to redo, --fresh STAGE to set the
    stage's chunks aside and recompute them).
  * Every recompute is compared with the saved outputs byte for byte (JSON/CSV with timing fields: after dropping the
    timing fields).  A stage whose outputs do NOT reproduce is reported MISMATCH and the saved files are RESTORED
    (use --accept-changes to keep the new files).  Old files are backed up under --scratch first.
  * Prints a manifest (sha256 of every output) and writes results/stage4_revised/regenerate_manifest.json.
    `--record-baseline` stores the current hashes as results/stage4_revised/regenerate_baseline.json; later runs
    report any drift against it.

Not in scope: Stage 5 (on hold, never run here); first-pass results (results/stage3, results/stage4,
experiments/stage4, data) are only read.  Nothing is committed or installed.  At most 12 worker processes in total.
"""
import argparse
import csv
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RES = ROOT / 'results/stage4_revised'
EXP = HERE
STATE = RES / 'regenerate_state.json'
MANIFEST = RES / 'regenerate_manifest.json'
BASELINE = RES / 'regenerate_baseline.json'
MAX_WORKERS = 12
TIMING_KEYS = {'seconds', 'runtime_s', 'workers', 'elapsed_s', 'wall_seconds'}
PY = sys.executable
sys.path.insert(0, str(HERE))


def R(name):
    return f'results/stage4_revised/{name}'


def E(name):
    return f'experiments/stage4_revised/{name}'


# Each stage: name, rough full minutes, upstream stage names, full commands, quick commands (None = same as full),
# outputs (repo-relative; a trailing / marks a checkpoint directory), drop = timing fields ignored when comparing.
STAGES = [
    dict(name='stage2_verify', minutes=0.1, after=[], full=[['experiments/stage2/verify_library.py']], quick=None,
         outputs=[], note='Stage 2 verifier (strict hashes + tolerant recomputation); exit code and "passed" are checked'),
    dict(name='part1', minutes=1, after=['stage2_verify'], full=[[E('run_part1.py'), '--workers', '{w8}']], quick=None,
         outputs=[R('part1_measurements.csv'), R('part1_summary.json')], note='4.1-4.3: grids, certified maxima, palindrome flag, 4.3 reproduction'),
    dict(name='ensembles', minutes=26, after=['part1'], full=[[E('run_ensembles.py'), '--workers', '{w8}']],
         quick=[[E('run_ensembles.py'), '--aggregate-only']],
         outputs=[R('ensemble_draws.csv'), E('ensembles.csv'), R('ensemble_summary.json'), R('ensemble_chunks/')], note='4.4: 40-draw grid-step ensembles'),
    dict(name='correlations', minutes=1.1, after=['ensembles'], full=[[E('run_correlations.py')]], quick=None,
         outputs=[R('correlation_draws.csv'), E('correlations.csv'), E('covariance_ratios.csv'), R('correlation_summary.json')],
         note='4.5: half-list + mirror correlations, covariance ratios'),
    dict(name='schemes', minutes=34, after=['ensembles'], full=[[E('run_new_schemes.py'), '--workers', '{w12}']],
         quick=[[E('run_new_schemes.py'), '--aggregate-only']],
         outputs=[R('schemes_draws.csv'), E('ensembles_new_schemes.csv'), R('schemes_summary.json'), R('schemes_chunks/')],
         note='4.7: symmetric sum correction, symmetric sigma-delta, dithering (60 realizations)'),
    dict(name='flint', minutes=4, after=['part1'], full=[[E('flint_enclosures.py'), 'all', '--workers', '{w12}']],
         quick=[[E('flint_enclosures.py'), 'assemble'], [E('flint_enclosures.py'), 'crosscheck']],
         outputs=[R('flint_enclosures.csv'), R('flint_summary.json'), R('flint_mpmath_crosscheck.csv'), R('flint_chunks/')],
         drop={R('flint_enclosures.csv'): ['runtime_s']}, note='4.8: python-flint ball enclosures, d >= 320 (quick re-assembles from the chunks and repeats the mpmath cross-check; full recomputes the chunks)'),
    dict(name='sens', minutes=6, after=['ensembles', 'schemes'], full=[[E('run_sensitivities.py'), '--workers', '{w12}']],
         quick=[[E('run_sensitivities.py'), '--aggregate-only']],
         outputs=[E('sensitivities.csv'), E('sensitivities_tv.csv'), R('sens_summary.json'), R('sens_chunks/')], note='4.6: sensitivity profiles, TV, first-order model'),
    dict(name='sweep', minutes=6, after=['sens'],
         full=[[E('run_fixed_degree_sweep.py'), '--workers', '{w12}'], [E('summarize_sens_sweep.py')]],
         quick=[[E('run_fixed_degree_sweep.py'), '--aggregate-only'], [E('summarize_sens_sweep.py')]],
         outputs=[E('sweep_fixed_degree.csv'), E('sweep_trends.csv'), R('sweep_summary.json'), R('sens_sweep_headlines.json'), R('sweep_chunks/')],
         note='4.9: fixed-degree tau / gap sweep at d = 160, 320 (+ the 4.6/4.9 headline summary)'),
    dict(name='pi4', minutes=3, after=['stage2_verify'], full=[[E('run_pi4_offset.py')]], quick=[],
         outputs=[R('pi4_offset.csv'), R('pi4_offset_summary.json')], note='4.10 first look: pi/4 offset (re-run only by --full)'),
    dict(name='offsets', minutes=4, after=['stage2_verify'], full=[[E('run_offsets_pipeline.py'), '--workers', '{w12}']],
         quick=[[E('run_offsets.py'), '--aggregate-only'], [E('fit_offsets.py')], [E('make_offsets_tables.py')], [E('diagnose_offsets_mechanism.py')]],
         outputs=[R('offsets_sweep.csv'), R('offsets_lists_summary.json'), R('offsets_conversion_check.json'), R('offsets_fits.csv'),
                  R('offsets_fit_summary.json'), R('offsets_tables.md'), R('offsets_mechanism.json'), R('offsets_chunks/'), R('offsets_lists/')],
         note='4.10: offset representations, exponent fits, mechanism lead'),
    dict(name='results_all', minutes=0.1, after=['part1', 'ensembles', 'correlations', 'schemes', 'flint'], full='BUILD', quick='BUILD',
         outputs=[R('results_all.csv')], note='the unified table: one row per list x scheme x bit depth x draw'),
]
STAGE = {s['name']: s for s in STAGES}
FIXED_DROP = {R('part1_summary.json'): TIMING_KEYS, R('correlation_summary.json'): TIMING_KEYS, R('pi4_offset_summary.json'): TIMING_KEYS}


# ---------------------------------------------------------------- hashing
def sha_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def _strip(x):
    if isinstance(x, dict):
        return {k: _strip(v) for k, v in x.items() if k not in TIMING_KEYS}
    if isinstance(x, list):
        return [_strip(v) for v in x]
    return x


def canon_sha(rel, drop_cols=()):
    """sha256 of a file after removing timing fields (JSON keys / listed CSV columns). Plain sha256 otherwise."""
    p = ROOT / rel
    if p.suffix == '.json':
        return hashlib.sha256(json.dumps(_strip(json.loads(p.read_text(encoding='utf8'))), sort_keys=True).encode()).hexdigest()
    if p.suffix == '.csv' and drop_cols:
        h = hashlib.sha256()
        with p.open(encoding='utf8', newline='') as f:
            rd = csv.reader(f)
            head = next(rd)
            keep = [i for i, c in enumerate(head) if c not in drop_cols]
            h.update(json.dumps([head[i] for i in keep]).encode())
            for row in rd:
                h.update(json.dumps([row[i] for i in keep]).encode())
        return h.hexdigest()
    return sha_file(p)


def _file_canon_sha(q):
    """sha256 of one checkpoint file; JSON files are hashed after dropping timing fields (chunks record their own run time)."""
    if q.suffix == '.json':
        try:
            return hashlib.sha256(json.dumps(_strip(json.loads(q.read_text(encoding='utf8'))), sort_keys=True).encode()).hexdigest()
        except ValueError:
            pass
    return sha_file(q)


def dir_digest(rel):
    """Digest of a checkpoint directory: names plus content hashes (timing fields in JSON chunks ignored)."""
    p = ROOT / rel
    files = sorted(q for q in p.rglob('*') if q.is_file())
    h = hashlib.sha256()
    for q in files:
        h.update(str(q.relative_to(p)).replace(chr(92), '/').encode() + b'|' + _file_canon_sha(q).encode() + b';')
    return dict(files=len(files), bytes=sum(q.stat().st_size for q in files), digest=h.hexdigest())


def output_hashes(stage):
    """{rel: {'sha256', 'canonical_sha256', 'bytes'} | {'dir': ...}} for the files that exist now."""
    out = {}
    drop = dict(FIXED_DROP, **stage.get('drop', {}))
    for rel in stage['outputs']:
        if rel.endswith('/'):
            out[rel] = dir_digest(rel) if (ROOT / rel).is_dir() else None
        elif (ROOT / rel).is_file():
            p = ROOT / rel
            d = drop.get(rel, ())
            out[rel] = dict(sha256=sha_file(p), canonical_sha256=canon_sha(rel, tuple(d) if not isinstance(d, set) else tuple(d)), bytes=p.stat().st_size)
        else:
            out[rel] = None
    return out


def comparable(h):
    return None if h is None else (h.get('canonical_sha256') or h.get('digest'))


# ---------------------------------------------------------------- state
def load_json(p, default):
    return json.loads(p.read_text(encoding='utf8')) if p.is_file() else default


def save_json(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + '.tmp')
    tmp.write_text(json.dumps(obj, indent=1, sort_keys=True) + '\n', encoding='utf8')
    os.replace(tmp, p)


def fingerprint(stage, done):
    """Hash of the stage's runner scripts and its upstream outputs (so a stage reruns when its inputs change)."""
    h = hashlib.sha256()
    scripts = set()
    cmds = [] if not isinstance(stage['full'], list) else stage['full']
    for c in cmds:
        scripts.add(c[0])
    for rel in sorted(scripts) + [E('revised_common.py'), E('ensemble_common.py'), 'results/stage2/summary.json']:
        p = ROOT / rel
        if p.is_file():
            h.update(rel.encode() + sha_file(p).encode())
    for up in stage['after']:
        h.update(up.encode() + json.dumps(done.get(up, {}).get('canonical', {}), sort_keys=True).encode())
    return h.hexdigest()


# ---------------------------------------------------------------- running
def expand(cmd, workers):
    return [str(workers if a == '{w12}' else min(workers, 8) if a == '{w8}' else a) for a in cmd]


def run_cmd(cmd, workers, log):
    argv = [PY] + expand(cmd, workers)
    t0 = time.time()
    log.write(f'\n$ {" ".join(argv)}\n'); log.flush()
    r = subprocess.run(argv, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    return r.returncode, time.time() - t0


def backup(stage, scratch):
    dest = scratch / 'backup' / stage['name']
    if dest.exists():
        shutil.rmtree(dest)
    for rel in stage['outputs']:
        src = ROOT / rel
        if src.exists():
            tgt = dest / rel.rstrip('/')
            tgt.parent.mkdir(parents=True, exist_ok=True)
            (shutil.copytree if src.is_dir() else shutil.copy2)(src, tgt)
    return dest


def restore(stage, bak):
    for rel in stage['outputs']:
        saved = bak / rel.rstrip('/')
        live = ROOT / rel.rstrip('/')
        if live.exists():
            shutil.rmtree(live) if live.is_dir() else live.unlink()
        if saved.exists():
            live.parent.mkdir(parents=True, exist_ok=True)
            (shutil.copytree if saved.is_dir() else shutil.copy2)(saved, live)


def check_stage2(logpath):
    txt = Path(logpath).read_text(encoding='utf8', errors='replace')
    i = txt.rfind('\n{')
    blob = txt[txt.rfind('$ ') :]
    start = blob.find('{')
    try:
        data = json.JSONDecoder().raw_decode(blob[start:])[0]
    except ValueError:
        return False, 'could not parse the verifier output'
    return bool(data.get('passed')), f"mode={data.get('mode')}, cases={data.get('verified_cases')}, phases={data.get('full_precision_phases')}, worst={data.get('worst_observed')}"


def do_stage(stage, mode, a, scratch, state):
    """Run one stage. Returns a result dict (status: reproduced | rebuilt | first_build | MISMATCH | FAILED | skipped | ok)."""
    name = stage['name']
    cmds = stage['full'] if mode == 'full' else (stage['quick'] if stage['quick'] is not None else stage['full'])
    res = dict(stage=name, mode=mode)
    before = output_hashes(stage)
    present_before = {k for k, v in before.items() if v is not None}
    logpath = scratch / 'logs' / f'{name}_{mode}.log'
    logpath.parent.mkdir(parents=True, exist_ok=True)
    if cmds == []:
        res.update(status='skipped', detail='not part of --quick; saved outputs are only hash-checked')
        res['outputs'] = before
        return res
    if mode == 'full' and not a.force and name not in a.fresh_list:
        rec = state.get(name, {})
        if rec.get('status') == 'ok' and rec.get('mode') == 'full' and rec.get('fingerprint') == fingerprint(stage, state) \
                and all(comparable(before.get(k)) == v for k, v in rec.get('canonical', {}).items()):
            res.update(status='skipped', detail='finished OK earlier with unchanged runner scripts, upstream outputs and outputs (use --force)', outputs=before)
            return res
    bak = backup(stage, scratch)
    if name in a.fresh_list:
        for rel in stage['outputs']:
            if rel.endswith('/') and (ROOT / rel).is_dir():
                shutil.rmtree(ROOT / rel)
    t0 = time.time()
    with open(logpath, 'w', encoding='utf8') as log:
        if cmds == 'BUILD':
            import build_results_all
            summary = build_results_all.build(verbose=False)
            log.write(json.dumps(summary, indent=1))
            rc = 0
        else:
            rc = 0
            for c in cmds:
                rc, _ = run_cmd(c, a.workers, log)
                if rc:
                    break
    seconds = time.time() - t0
    res['seconds'] = round(seconds, 1)
    res['log'] = str(logpath)
    if rc:
        restore(stage, bak)
        res.update(status='FAILED', detail=f'a command exited with {rc}; saved outputs restored; see {logpath}')
        return res
    if name == 'stage2_verify':
        ok, detail = check_stage2(logpath)
        res.update(status='reproduced' if ok else 'FAILED', detail=detail, outputs={})
        return res
    after = output_hashes(stage)
    diffs = [k for k in stage['outputs'] if comparable(before.get(k)) != comparable(after.get(k))]
    res['outputs'] = after
    if not present_before:
        res.update(status='first_build', detail='no saved outputs existed')
    elif not diffs:
        res.update(status='reproduced', detail='every output is identical to the saved one' + ('' if not stage.get('drop') and not any(
            k in FIXED_DROP for k in stage['outputs']) else ' (timing fields ignored)'))
    elif a.accept_changes:
        res.update(status='rebuilt', detail=f'changed and KEPT (--accept-changes); old files in {bak}: {diffs}')
    else:
        restore(stage, bak)
        res.update(status='MISMATCH', detail=f'recomputed outputs differ from the saved ones and were NOT kept (saved files restored; new run is in the log): {diffs}',
                   differing=diffs)
        res['outputs'] = output_hashes(stage)
    return res


def versions():
    v = dict(python=platform.python_version(), platform=platform.platform(), machine=platform.machine())
    for mod in ('numpy', 'scipy', 'pyqsp', 'qsppack', 'matplotlib', 'mpmath', 'flint'):
        try:
            from importlib import metadata
            dist = {'flint': 'python-flint'}.get(mod, mod)
            v[mod] = metadata.version(dist)
        except Exception as e:  # noqa: BLE001
            v[mod] = f'not found ({type(e).__name__})'
    return v


def write_manifest(results, mode, argv, started):
    files = {}
    for s in STAGES:
        for rel, h in output_hashes(s).items():
            files[rel] = dict(h or dict(missing=True), stage=s['name'])
    # logs and the checkpointed run logs: listed, volatile
    for p in sorted(RES.glob('*.log')):
        rel = str(p.relative_to(ROOT)).replace('\\', '/')
        files[rel] = dict(sha256=sha_file(p), bytes=p.stat().st_size, stage='run_log', volatile=True)
    man = dict(schema_version=1, mode=mode, argv=argv, started=started, finished=time.strftime('%Y-%m-%dT%H:%M:%S'),
               environment=versions(), stages=[{k: v for k, v in r.items() if k != 'outputs'} for r in results], files=files)
    save_json(MANIFEST, man)
    return man


def print_manifest(man):
    print('\n=== MANIFEST (sha256  bytes  path) ===')
    for rel, h in sorted(man['files'].items()):
        if h.get('missing'):
            print(f'{"MISSING":64s}  {"-":>12s}  {rel}')
        elif 'digest' in h:
            print(f'{h["digest"]}  {h["files"]:>9d} f  {rel}')
        else:
            tag = '  (canonical ' + h['canonical_sha256'][:12] + ')' if h.get('canonical_sha256') not in (None, h.get('sha256')) else ''
            print(f'{h["sha256"]}  {h["bytes"]:>12d}  {rel}{tag}')


def baseline_report(man):
    base = load_json(BASELINE, None)
    if not base:
        print('\nbaseline: none recorded (use --record-baseline once the outputs are final)')
        return 0
    drift = []
    for rel, h in man['files'].items():
        b = base['files'].get(rel)
        if b is None or h.get('volatile'):
            continue
        if comparable(h) != comparable(b):
            drift.append(rel)
    print(f'\nbaseline ({base["recorded"]}): {len(base["files"])} files; drift in {len(drift)}: {drift if drift else "none"}')
    return len(drift)


def record_baseline(man):
    files = {k: v for k, v in man['files'].items() if not v.get('volatile') and not v.get('missing')}
    save_json(BASELINE, dict(recorded=time.strftime('%Y-%m-%dT%H:%M:%S'), environment=man['environment'], files=files,
                             note='canonical hashes of every Stage 4 revised output when recorded; regenerate_all.py reports drift against this'))
    print(f'baseline recorded: {BASELINE} ({len(files)} files)')


def detach(argv):
    """Relaunch this command detached through WMI Win32_Process.Create so it survives the session."""
    log = RES / f'regenerate_all_detached_{time.strftime("%Y%m%d_%H%M%S")}.log'
    inner = ' '.join(f'"{x}"' for x in [PY, str(Path(__file__).resolve())] + [x for x in argv if x != '--detach'])
    cmdline = f'cmd.exe /c "{inner} > "{log}" 2>&1"'
    ps = ("$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine=$env:QSP_CMD; CurrentDirectory=$env:QSP_CWD}; "
          "Write-Output ('ReturnValue=' + $r.ReturnValue + ' ProcessId=' + $r.ProcessId)")
    env = dict(os.environ, QSP_CMD=cmdline, QSP_CWD=str(ROOT))
    out = subprocess.run(['powershell', '-NoProfile', '-Command', ps], capture_output=True, text=True, env=env)
    print(out.stdout.strip() or out.stderr.strip())
    print(f'detached; poll the log: {log}')
    return 0 if 'ReturnValue=0' in out.stdout else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--quick', action='store_true', help='fast path: verify, recompute the cheap stages, re-aggregate the checkpointed ones')
    g.add_argument('--full', action='store_true', help='every stage from its runner (resumable; hours)')
    g.add_argument('--list', action='store_true', help='print the stages and exit')
    ap.add_argument('--only', default=None, help='comma-separated stage names (their upstream stages are NOT added automatically)')
    ap.add_argument('--workers', type=int, default=MAX_WORKERS, help=f'worker processes per stage, capped at {MAX_WORKERS}')
    ap.add_argument('--force', action='store_true', help='--full: redo stages that finished OK earlier')
    ap.add_argument('--fresh', default='', help='--full: comma-separated stages whose checkpoint dirs are removed first (old ones stay in --scratch)')
    ap.add_argument('--accept-changes', action='store_true', help='keep recomputed outputs that differ from the saved ones')
    ap.add_argument('--scratch', default=None, help='backup and log directory (default: a temp dir)')
    ap.add_argument('--dry-run', action='store_true', help='print the plan and run nothing')
    ap.add_argument('--detach', action='store_true', help='relaunch detached through WMI (for --full)')
    ap.add_argument('--record-baseline', action='store_true', help='after the run, record the output hashes as the baseline')
    ap.add_argument('--tests', action='store_true', help='also run the full pytest suite at the end')
    a = ap.parse_args(argv)
    argv_list = list(sys.argv[1:] if argv is None else argv)
    a.workers = max(1, min(a.workers, MAX_WORKERS))
    a.fresh_list = [x for x in a.fresh.split(',') if x]
    if a.list or not (a.quick or a.full):
        print(f'{"stage":14s} {"full min":>8s}  after / outputs')
        for s in STAGES:
            print(f'{s["name"]:14s} {s["minutes"]:>8}  after={s["after"]}  {s["note"]}')
            for o in s['outputs']:
                print(f'{"":24s}-> {o}')
            q = s['quick'] if s['quick'] is not None else s['full']
            print(f'{"":24s}quick: {"BUILD" if q == "BUILD" else "(none)" if q == [] else " ; ".join(" ".join(c) for c in q)}')
        print(f'total full time about {sum(s["minutes"] for s in STAGES):.0f} min on {MAX_WORKERS} workers')
        return 0
    mode = 'quick' if a.quick else 'full'
    names = [n for n in a.only.split(',') if n] if a.only else [s['name'] for s in STAGES]
    bad = [n for n in names if n not in STAGE]
    if bad:
        ap.error(f'unknown stage(s) {bad}; see --list')
    plan = [STAGE[n] for n in names]
    if a.dry_run:
        print(f'plan ({mode}, workers {a.workers}):')
        for s in plan:
            cmds = s['full'] if mode == 'full' else (s['quick'] if s['quick'] is not None else s['full'])
            print(f'  {s["name"]}: ' + ('BUILD results_all.csv from the part CSVs' if cmds == 'BUILD' else
                  'saved outputs only hash-checked' if cmds == [] else ' ; '.join(' '.join(expand(c, a.workers)) for c in cmds)))
        return 0
    if a.detach:
        return detach(argv_list)

    scratch = Path(a.scratch) if a.scratch else Path(tempfile.gettempdir()) / f'qsp_regen_{time.strftime("%Y%m%d_%H%M%S")}'
    scratch.mkdir(parents=True, exist_ok=True)
    started = time.strftime('%Y-%m-%dT%H:%M:%S')
    print(f'regenerate_all --{mode}  workers<={a.workers}  scratch={scratch}\nenvironment: {json.dumps(versions())}', flush=True)
    state = load_json(STATE, {})
    results, failed = [], False
    for s in plan:
        t0 = time.time()
        print(f'\n[{time.strftime("%H:%M:%S")}] stage {s["name"]} ({mode}) ...', flush=True)
        r = do_stage(s, mode, a, scratch, state)
        results.append(r)
        print(f'  -> {r["status"]}  {r.get("detail", "")}  ({time.time() - t0:.0f}s)', flush=True)
        if r['status'] in ('FAILED', 'MISMATCH'):
            failed = True
        if mode == 'full' and r['status'] in ('reproduced', 'first_build', 'rebuilt'):
            state[s['name']] = dict(status='ok', mode='full', finished=time.strftime('%Y-%m-%dT%H:%M:%S'), fingerprint=fingerprint(s, state),
                                    canonical={k: comparable(v) for k, v in r.get('outputs', {}).items()})
            save_json(STATE, state)
        elif mode == 'full' and r['status'] in ('FAILED', 'MISMATCH'):
            state.pop(s['name'], None)
            save_json(STATE, state)
        if r['status'] == 'FAILED' and s['name'] in ('stage2_verify', 'part1'):
            print('stopping: a base stage failed')
            break
    man = write_manifest(results, mode, argv_list, started)
    print_manifest(man)
    drift = baseline_report(man)
    if a.record_baseline:
        record_baseline(man)
    if a.tests:
        rc = subprocess.run([PY, '-m', 'pytest', 'tests', '-q'], cwd=ROOT).returncode
        failed = failed or rc != 0
    print('\n=== SUMMARY ===')
    for r in results:
        print(f'{r["stage"]:14s} {r["status"]:12s} {r.get("seconds", "")!s:>8s}  {r.get("detail", "")[:150]}')
    ok = not failed
    print(f'\nresult: {"OK" if ok else "PROBLEMS (see above)"}; manifest: {MANIFEST}')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
