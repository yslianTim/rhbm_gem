"""Run the fixed validation matrix from the repository root."""
import argparse
import json
import math
import os
from pathlib import Path
import sqlite3
import subprocess
import time

from perturb_atomic_model import perturb, sha

HERE = Path(__file__).resolve().parent
STUDY = json.loads((HERE / 'study_manifest.json').read_text())
REF = json.loads(Path(STUDY['reference']).read_text())
MODEL = Path(REF['formal_model']['file'])
CLI = Path('build/release/bin/RHBM-GEM')
DRIVER = CLI.with_name('coordinate_diagnostics')
ARCHIVE = Path('output/coordinate_perturbation_v10') / STUDY['pdb']
OUT = Path('output/coordinate_perturbation_v10_bcd_v3') / STUDY['pdb']


def write(path, record):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(record, indent=2) + '\n')
    tmp.replace(path)


def execute(folder, name, args):
    command = [str(x) for x in [CLI, name, '-j', STUDY['threads'], '-d',
                               folder / 'snapshot.sqlite', '-o', folder, *args]]
    record = folder / (name + '.json')
    if record.exists():
        saved = json.loads(record.read_text())
        if saved['command'] != command:
            raise ValueError(f'Command changed in {folder}')
        return saved['exit_code']
    if name == 'potential_analysis' and (folder / 'snapshot.sqlite').exists():
        raise FileExistsError(f'Unverified snapshot in {folder}')
    start = time.monotonic()
    with (folder / (name + '.log')).open('w') as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if name != 'potential_analysis' or result.returncode not in (2, 3, 4):
        result.check_returncode()
    write(record, dict(command=command, seconds=time.monotonic()-start, exit_code=result.returncode))
    return result.returncode


def qualification(db, inputs, code):
    with sqlite3.connect(db.resolve().as_uri() + '?mode=ro', uri=True) as conn:
        raw, = conn.execute('SELECT result_json FROM model_joint_result WHERE key_tag=?',
                            (inputs['pdb'],)).fetchone()
    joint = json.loads(raw)
    meta = joint['metadata']
    ref = STUDY
    domain = joint['selection_domain']
    if (meta['map_sha256'] != inputs['map'] or meta['model_sha256'] != inputs['model']
            or meta['simulation'] or not meta['map_normalization']['applied']
            or meta['solver'] != ref['solver'] or len(domain['output_indices']) != inputs['targets']):
        raise ValueError(f'Joint input or policy mismatch in {db}')
    passed = (joint['runtime_convergence'] == joint['target_runtime_convergence'] == 'passed'
              and joint['search_completed'] and joint['initialization']['valid'])
    if passed != (code in (0, 4)):
        raise ValueError(f'Inconsistent Joint exit in {db}')
    reasons = [e['name'] + '/' + e['reason'] for e in joint['evidence'] if e['status'] != 'passed']
    components = joint['components']
    if code and not reasons:
        reasons = [joint['initialization']['reason']] + [c['stop_reason'] for c in components]
    return dict(exit_code=code, qualified=passed, available=code == 0, reasons=reasons,
                sweeps=[c['search_sweeps'] for c in components],
                stop_reasons=[c['stop_reason'] for c in components], evidence=joint['evidence'],
                residual_norm=math.sqrt(2 * joint['objective']) if not code else None,
                software=meta['software'], normalization=meta['map_normalization'],
                snapshot_sha256=sha(db))


def directory(seed, sigma):
    return OUT / (f'{seed}_{sigma:.2f}' if seed else 'baseline')


def reuse_snapshot(source, folder, inputs):
    saved = json.loads((source / 'inputs.json').read_text())
    if any(saved[k] != inputs[k] for k in ('pdb', 'seed', 'sigma', 'model', 'map', 'targets', 'chains')):
        raise ValueError(f'Incompatible JCE inputs in {source}')
    receipt = json.loads((source / 'qualification.json').read_text())
    db = source / 'snapshot.sqlite'
    state = qualification(db, inputs, receipt['exit_code'])
    if (state['software']['build_sha256'] not in STUDY['replay_builds']
            or any(receipt[k] != state[k] for k in ('snapshot_sha256', 'software', 'available', 'sweeps'))):
        raise ValueError(f'Unverified JCE snapshot in {source}')
    state.update(seconds=receipt['seconds'], replayed_from=str(source))
    (folder / db.name).symlink_to(db.resolve())
    return state


def run(data, seed, sigma, reuse=None):
    pdb = STUDY['pdb']
    ref = STUDY
    folder = directory(seed, sigma)
    folder.mkdir(parents=True, exist_ok=True)
    source = data / ref['model_file']
    density = data / ref['map_file']
    model = folder / source.name if seed else source
    if seed:
        if not model.exists():
            perturb(source, model, sigma, seed)
        info = json.loads(model.with_suffix('.json').read_text())
        if (info['source_sha256'] != ref['model_sha256'] or info['output_sha256'] != sha(model)
                or info['seed'] != seed or info['sigma'] != sigma
                or info['vectors_sha256'] != sha(model.with_suffix('.npy'))):
            raise ValueError(f'Invalid perturbation in {folder}')
        first = directory(seed, STUDY['sigma_angstrom'][0]) / (pdb + '.npy')
        if sha(first) != info['vectors_sha256']:
            raise ValueError('Unpaired perturbation')
    inputs = dict(pdb=pdb, seed=seed, sigma=sigma, model=sha(model),
                  map=ref['map_sha256'], classifier=STUDY['classifier_sha256'], executable=sha(CLI),
                  targets=ref['output_targets'], chains=ref['selected_chains'])
    saved = folder / 'inputs.json'
    if saved.exists() and json.loads(saved.read_text()) != inputs:
        raise ValueError(f'Changed inputs in {folder}')
    write(saved, inputs)
    db = folder / 'snapshot.sqlite'
    base = directory(0, 0)
    state = folder / 'qualification.json'
    if state.exists():
        previous = json.loads(state.read_text())
        verified = qualification(db, inputs, previous['exit_code'])
        if any(previous[k] != value for k, value in verified.items()):
            raise ValueError(f'Snapshot or qualification changed in {folder}')
    elif reuse:
        previous = reuse_snapshot(reuse / folder.name, folder, inputs)
        write(state, previous)
    else:
        print(folder, flush=True)
        code = execute(folder, 'potential_analysis', ['-k', pdb, '-m', density, '-a', model,
                                                     '--select-chain', ','.join(ref['selected_chains'])])
        previous = qualification(db, inputs, code)
        previous['seconds'] = json.loads((folder / 'potential_analysis.json').read_text())['seconds']
        write(state, previous)
    if seed and previous['normalization'] != json.loads((base / 'qualification.json').read_text())['normalization']:
        raise ValueError(f'Normalization changed in {folder}')
    if previous['available']:
        execute(folder, 'element_prediction', ['-k', pdb, '--evaluate-labels', '--element-model-file', MODEL])
        stem = folder / (pdb + '_element_prediction')
        meta = json.loads(Path(str(stem) + '_metadata.json').read_text())
        if (meta['artifact_sha256'] != inputs['classifier'] or meta['target_count'] != inputs['targets']
                or meta['csv_sha256'] != sha(stem.with_suffix('.csv'))):
            raise ValueError(f'Prediction integrity error in {folder}')
    elif not seed:
        raise ValueError(f'Baseline failed in {folder}')
    diagnostics = folder / 'diagnostics.csv'
    receipt = folder / 'diagnostics.json'
    if not receipt.exists() or json.loads(receipt.read_text())['driver'] != sha(DRIVER):
        subprocess.run([DRIVER, MODEL, pdb, base / db.name, db,
                        'pass' if previous['available'] else 'fail', diagnostics], check=True)
        write(receipt, dict(driver=sha(DRIVER), csv=sha(diagnostics)))
    if json.loads(receipt.read_text())['csv'] != sha(diagnostics):
        raise ValueError(f'Diagnostics changed in {folder}')


def matrix(seeds):
    yield 0, 0
    for seed in seeds:
        for sigma in STUDY['sigma_angstrom']:
            yield seed, sigma


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('--reuse-jce', type=Path, help='Read verified 9KAY snapshots from this study directory')
    parser.add_argument('--pilot', action='store_true')
    args = parser.parse_args()
    os.environ.update(OMP_NUM_THREADS='4', OMP_THREAD_LIMIT='4', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
    formal = REF['formal_model']
    if (sha(MODEL) != STUDY['classifier_sha256'] or formal['sha256'] != sha(MODEL)
            or sha(Path(formal['training_manifest'])) != formal['training_manifest_sha256']):
        raise ValueError('Frozen model or training manifest mismatch')
    for kind in ('model', 'map'):
        if sha(args.data / STUDY[kind + '_file']) != STUDY[kind + '_sha256']:
            raise ValueError(f'{kind} input mismatch')
    seeds = STUDY['seeds'][:1] if args.pilot else STUDY['seeds']
    for seed, sigma in matrix(seeds):
        run(args.data, seed, sigma, args.reuse_jce)
        if not seed:
            from analyze_sensitivity import verify_baseline
            verify_baseline()
