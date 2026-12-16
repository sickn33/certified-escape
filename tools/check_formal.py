"""Cross-check the manuscript, selected Lean sources and recorded dependencies.

Pass --archives DIR to compare directly with both downloaded ZIP files.
This is a consistency check. It does not execute Lean or rebuild a proof.
"""
import argparse
import hashlib
import json
import re
import zipfile
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
F = ROOT / 'formal'
STANDARD = {'Classical.choice', 'propext', 'Quot.sound'}
EXPECTED = {
    'Compiled.speed_bound': ['Free'],
    'Compiled.by_tracks': ['Free', 'Main'],
    'Compiled.deadline_bound': ['Free', 'Overlay'],
    'Compiled.all_claims_reduced': ['Free', 'Overlay', 'Main', 'Extra'],
}
PREMISES = {
    'Certificates.theorem4': ['Free'],
    'Certificates.Horizon.window': ['Free', 'Main'],
    'Certificates.article_of_four': ['Free', 'Overlay', 'Main', 'Extra'],
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as src:
        for chunk in iter(lambda: src.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return path.read_text(encoding='utf-8')


def native_axiom(item):
    return f'_private.Compiled.{item}.0.Compiled.byCompiler{item}._native.native_decide.ax_1_1'


def verify_sources():
    report = json.loads(read(F/'axioms.json'))
    meta = json.loads(read(ROOT/'.zenodo.json'))
    check(meta['version'] == report['version'] == '1.1.0', 'version')
    check(report['toolchain'] == 'leanprover/lean4:v4.36.0', 'toolchain')
    check(any(r['identifier'] == report['supplement'] and r['relation'].lower() == 'issupplementedby'
              for r in meta['related_identifiers']), 'supplement DOI')
    check(report['supplement'] in read(ROOT/'source/formal.tex'), 'paper DOI')
    seen = set()
    for row in report['records']:
        name = row['name']
        check(name not in seen, 'duplicate declaration')
        seen.add(name)
        src = (F/row['file']).resolve()
        check((F/'statements') in src.parents and sha(src) == row['source_sha256'], name)
        line = read(src).splitlines()[row['line'] - 1]
        check(re.match(r'theorem (?:\w+\.)*' + re.escape(name.split('.')[-1]) + r'(\s|$)', line), name)
        check(row['check_hypotheses'] == PREMISES.get(name, []), name + ' hypotheses')
        check(row['compiled'] == EXPECTED.get(name, []), name + ' native')
        check(set(row['axioms']) - STANDARD == {native_axiom(k) for k in row['compiled']}, name)
        if name.startswith('Compiled.'):
            log = read(F/'reports'/('Join' + src.stem + '.log'))
            found = re.findall("'" + re.escape(name) + r"' depends on axioms: \[([^\]]*)\]", log)
            check(len(found) == 1 and [k.strip() for k in found[0].split(',')] == row['axioms'], name)
    check(len(seen) == 24 and (EXPECTED.keys() | PREMISES.keys()) <= seen, 'declaration coverage')
    check({'Certificates.' + k for k in ['theorem2', 'theorem5_two', 'theorem5_three',
           'two_samples', 'three_samples', 'beyond_chords', 'force_tests', 'Horizon.full_traces',
           'prescribed_time', 'competitive_rise', 'competitive_deficit']} <= seen, 'proof map')
    return len(seen)


def verify_numbers():
    data = json.loads(read(F/'reports/summary.json'))
    check(data['complete'] and data['paper_theorems_2_and_5'] and data['kernel_duration_complete'],
          'completion')
    check(data['layer_tests_per_margin'] == {'two': 1254*48, 'three': 2536*80}, 'row counts')
    check(data['total_layer_tests'] == 2*sum(data['layer_tests_per_margin'].values()) == 526144, 'tests')
    check(data['checked_cases'] == 83 and data['kernel_duration_ids'] == list(range(20, 48)), 'cases')
    paper = read(ROOT/'source/extension.tex')
    lean = read(F/'statements/Certificates/SampledBounds.lean')
    for k, floors in [(2, ['1729.972568269', '1730.217597087']),
                      (3, ['1729.888986776', '1730.122527596'])]:
        check(f'{k} & ' + ' & '.join(floors) in paper, 'Theorem 7')
        for q in floors:
            check(q+' < dryTrace F' in lean, q)
    shape = read(ROOT/'source/shape.tex')
    for goal, gap, bend in [('1730.775385', '63343/284600', '63343/32729'),
                            ('1730.380600', '1/2', '100/23')]:
        check(Fraction('1731.092100')-Fraction('1.423')*Fraction(gap) == Fraction(goal), goal)
        check(2*Fraction(gap)/Fraction('0.23') == Fraction(bend), bend)
        check(all(val in shape for val in (goal, gap, bend)), goal+' source')
    formal = read(ROOT/'source/formal.tex')
    speed = read(F/'statements/Compiled/Full.lean')
    for value in ('1729.775385283', '1729.859989341', '0.084604058'):
        check(value in formal and value in speed, value)
    check(Fraction('1729.859989341')-Fraction('1729.775385283') == Fraction('0.084604058'), 'width')


def verify_archives(directory):
    pairs = {k: v for v, k in (s.split('  ', 1) for s in read(F/'SHA256SUMS.txt').splitlines())}
    check(set(pairs) == {'CertifiedEscape-Lean.zip', 'CertifiedEscape-Lean-Compilatore.zip'}, 'archives')
    for name, digest in pairs.items():
        p = directory/name
        check(read(F/(name+'.sha256')).strip() == digest+'  '+name and sha(p) == digest, name)
    with zipfile.ZipFile(directory/'CertifiedEscape-Lean.zip') as a, \
            zipfile.ZipFile(directory/'CertifiedEscape-Lean-Compilatore.zip') as b:
        def equal(path, key, companion=False):
            project, z = ('CertifiedEscape-Lean-Compilatore', b) if companion else ('CertifiedEscape-Lean', a)
            check(z.read(project+'/'+key) == path.read_bytes(), str(path))
        for path in (F/'statements').rglob('*.lean'):
            key = path.relative_to(F/'statements').as_posix()
            equal(path, key, key.startswith('Compiled/'))
        for path in (F/'reports').glob('*.log'):
            equal(path, 'evidence/'+path.name, True)
        equal(F/'reports/summary.json', 'Reports/summary.json')
        equal(F/'Verifica-Colab.ipynb', 'Verifica-Colab.ipynb')
        equal(F/'Verifica-Compilatore-Colab.ipynb', 'Verifica-Compilatore-Colab.ipynb', True)
    print('FORMAL_ARCHIVES_MATCH')


def verify():
    count = verify_sources()
    verify_numbers()
    print('FORMAL_RECORDS_PASS', count, 'declarations (record checks only)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archives', type=Path)
    opt = parser.parse_args()
    verify()
    if opt.archives:
        verify_archives(opt.archives)
