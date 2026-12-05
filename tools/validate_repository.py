"""Check repository structure and metadata; optionally check archived results.

No file hashes or fixed source snapshots are checked. The default check is
intended for a mutable development repository. --results checks the v032
archived numerical summaries and selected required artefacts, not file identity.
"""
import argparse
import ast
import json
import re
from pathlib import Path

R = Path(__file__).resolve().parents[1]


def require(ok, message):
    if not ok:
        raise SystemExit('FAIL: ' + message)


def load(p):
    return json.loads((R / p).read_text(encoding='utf-8-sig'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', action='store_true',
                        help='Also check the archived v032 numerical summaries and selected artefacts.')
    args = parser.parse_args()

    m = load('PROJECT_METADATA.json')
    c = load('codemeta.json')
    art = load('ARTICLE_METADATA.json')
    require(m['title'] == art['name'] == c['referencePublication']['name'], 'article identity mismatch')
    require(m['version'] == c['version'], 'version mismatch')
    require(m['name'] == c['name'], 'software identity mismatch')
    if not m['authors']:
        require(not (R / 'CITATION.cff').exists(), 'anonymous CFF should be deferred')
        require('author' not in c and 'author' not in art, 'unexpected named author metadata')
    require(len(m['topics']) <= 20 and all(re.fullmatch('[a-z0-9-]+', s) for s in m['topics']), 'invalid topics')
    for f in R.rglob('*.py'):
        if not any(x in ('.git', '.venv', 'venv', '__pycache__', '.pytest_cache', 'out') for x in f.relative_to(R).parts):
            ast.parse(f.read_text(encoding='utf-8-sig'), filename=str(f))

    if args.results:
        for path in ('analysis_data/affine_grid.npz', 'campaigns/followup/results/basin123/c00_s00.npz'):
            require((R / path).is_file(), 'missing archived artefact: ' + path + '; extract the results archive first')
        r = load('analysis_data/retained_audit.json')
        s = load('radial_and_step_runs/step_results/metadata.json')
        t = load('extended_studies/step_results/metadata.json')
        require(r['combined']['trajectories'] + s['runs'] + t['runs'] == 837, 'run count')
        require(r['combined']['states'] + s['stored_states'] + t['stored_states'] == 652317, 'state count')
        require(r['combined']['updates'] + s['updates'] + t['updates'] == 651480, 'update count')
        w = load('extended_studies/results/capability_counts.json')
        require(sum(x['search_command_calls'] for x in w) == 82895, 'search calls')
        require(sum(x['objective_specific_count'] for x in w) == 84419, 'objective counts')
        require(sum(x['recheck_calls'] for x in w) == 36, 'fresh rechecks')
    print('PASS: repository metadata and Python syntax' + ('; selected v032 result checks' if args.results else ' (no file hashes)'))


if __name__ == '__main__':
    main()
