"""Read the fixed validation snapshots and deployed v14 outputs. Never run JCE."""
import argparse
import json
from pathlib import Path
import subprocess

from analyze_knn_sweep import CNO, DEST, evaluate
from run_sensitivity_study import CLI, MODEL, STUDY, sha, write


def run(verify_prefixes):
    DEST.mkdir(exist_ok=True, parents=True)
    runs = STUDY['knn_runs']
    for item in runs:
        pdb = item['pdb']
        source = Path(item['snapshot'])
        baseline = Path(runs[0]['snapshot']) if item['seed'] else source
        if sha(source) != item['sha256']:
            raise ValueError(f'Snapshot mismatch in {source}')
        stem = pdb + ('_' + source.parent.name if item['seed'] else '')
        output = DEST / (stem + '.csv')
        command = [CLI.with_name('coordinate_knn_sweep'), MODEL, pdb, baseline, source]
        if verify_prefixes:
            command.append('--verify-prefixes')
        print(stem, flush=True)
        with output.with_suffix('.tmp').open('w') as stream:
            subprocess.run(command, stdout=stream, check=True)
        output.with_suffix('.tmp').replace(output)
    cutoffs = {c: {'cutoff': value} for c, value in zip(CNO, STUDY['cutoffs'])}
    write(DEST / 'inputs.json', dict(cutoffs=cutoffs, runs=runs))
    evaluate()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-prefixes', action='store_true',
                        help='Additionally check every prefix against independent KNN searches')
    run(parser.parse_args().verify_prefixes)
