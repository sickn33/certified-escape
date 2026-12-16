"""Verify release hashes and reconcile printed bounds with archived numbers.
Read-only. No optimization, integration or interval subdivision.
"""
from pathlib import Path
from decimal import Decimal as D
import csv
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1]
SNAP = ROOT / 'reproduction/CertifiedEscape'
RESULTS = SNAP / 'results'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    h = hashlib.sha256()
    with file.open('rb') as src:
        for chunk in iter(lambda: src.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def index(base, name):
    rows = (base/name).read_text(encoding='utf-8').splitlines()
    result = {}
    for line in rows:
        sha, key = line.split('  ', 1)
        path = base/key
        require(base in path.resolve().parents and not path.is_symlink(), key)
        require(key not in result and re.fullmatch('[a-f0-9]{64}', sha), key)
        result[key] = sha
    return result


def files():
    data = json.loads((ROOT/'MANIFEST.json').read_text(encoding='utf-8'))
    manifest = index(ROOT, 'SHA256SUMS.txt')
    for key, sha in manifest.items():
        require(digest(ROOT/key) == sha, key)
    described = {item['path']: item['sha256'] for item in data['files']}
    require(len(described) == len(data['files']), 'duplicate release path')
    require(described == {k:v for k,v in manifest.items() if k != 'MANIFEST.json'}, 'inventory')
    for item in data['files']:
        require((ROOT/item['path']).stat().st_size == item['bytes'], item['path'])
    original = index(SNAP, 'SHA256SUMS')
    require(len(original) == 1330, 'snapshot count')
    for key, sha in original.items():
        require(sha == described['reproduction/CertifiedEscape/' + key], key)
    for item in [ROOT/'values.tex', *(ROOT/'results').glob('*.tex')]:
        require(item.read_bytes() == (SNAP/item.relative_to(ROOT)).read_bytes(), item.name)
    print(f'Files checked: {len(manifest)}. Original manifest entries matched: {len(original)}.')


def table(name):
    with (RESULTS/name).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def record(name):
    return json.loads((RESULTS/name).read_text(encoding='utf-8'))


def report(path, prefix, column):
    lines = (SNAP/'evidence'/path).read_text(encoding='utf-8').splitlines()
    [value] = [int(s.split()[column]) for s in lines if s.startswith(prefix+' ')]
    return value


def compare():
    tex = (ROOT/'values.tex').read_text(encoding='utf-8').replace(r'\,', '')
    macros = dict(re.findall(r'\\newcommand\{\\(\w+)\}\{([^}]+)\}', tex))
    curve = {r['checkpoint']: r for r in table('curve.csv')}
    row = curve['C22']
    off = record('offset.json')['c22']
    flight = record('flight.json')
    require(row['network_sha256'] == off['sha256'], 'C22 weights')
    require(curve['R0']['raw_m_s'] == '1735.461' and curve['R0']['raw_margin_0p001'] == 'no', 'R0')
    require(row['raw_margin_0p001'] == 'yes' and row['raw_m_s'] == macros['StrictV'], 'margin')
    require(row['offset_exact_radius_m_s'] == macros['BestV'], 'translation')
    require(off['offset_ppm'] == int(row['offset_ppm']) == 249, 'mass shift')
    upper = D(macros['BestV'])
    lower = D(flight['lower_um_s']) / 10**6
    require(upper * 1000 == off['exit']['mm_s'], 'exit units')
    require(lower == D('1729.775385') and upper == D('1729.860'), 'interval')
    require(lower * 10**9 <= flight['exit_floor_nm_s'] < off['exit']['nm_s'][1] <= upper * 10**9, 'rounding')
    width = upper - lower
    require(width == D(macros['GapV']) == D(row['gap_this_step_m_s']) == D('0.084615'), 'width')
    require(off['exit']['nm_s'][1] - flight['exit_floor_nm_s'] == 84604058, 'nm/s width')
    total = int(row['primary_hjb_nodes']) + off['transport']['nodes'] + off['contact']['nodes']
    require(total == int(row['nodes_for_offset']) == 8365354, 'node count')
    for mode, ceiling, expected in [('strict', D(macros['StrictV']), D('0.013527')),
                                    ('weak', upper, D('0.028986'))]:
        prefix = 'CASCADE_PASS ' + mode
        nm = report('cascade/results/flow.log', prefix, 4)
        require(nm == report('cascade/results/other-flow.log', 'ALT_'+prefix, 3), prefix)
        prefix = 'PAIR_PASS ' + mode
        two = report('layers/results/pair.log', prefix, 4)
        require(two == report('layers/results/other.log', 'ALT_'+prefix, 3), prefix)
        distance = D(nm // 1000) / 10**6 - ceiling
        require(two > nm and distance == expected, mode)
        print(f'{mode} separation from printed three-interval floor: {distance} m/s')
    print(f'Flight and ceiling: {lower} < S <= {upper} m/s. Width: {width} m/s.')
    require(off['target_nm_s'] == lower*10**9, 'time target')
    days = [off[k+'_microdays'] for k in ('lower', 'upper')]
    require(days == [D(macros[k])*10**6 for k in ('FlightDays', 'FullDays')], 'target days')
    minutes = D(days[1] - days[0]) * 1440 / 10**6
    require(minutes.quantize(D('0.1')) == D('63.3'), 'minutes')
    require(record('bands.json')['c22']['upper_width_nm_s'] < D(macros['BandWidth']) * 10**9, 'band')
    legs = table('continuum.csv')
    actual = sorted((int(r['first_1_400']), int(r['last_1_400']), int(r['cap_mm_s'])) for r in legs)
    require(actual == [(i,i+1,410) for i in range(20,48)], 'clock intervals')
    timed = {r['case']:r for r in table('timed.csv')}
    for key, gap in zip(('p05','p08','p10','p12'), (18413,29479,26940,56452)):
        r = timed[key]
        require(int(r['shifted_mm_s'])*1000 - int(r['witness_um_s']) == int(r['shifted_gap_um_s']) == gap, key)
    print('Target time, mission band, 28 clock intervals and four clock cases agree.')


if __name__ == '__main__':
    from check_formal import verify
    files()
    compare()
    verify()
    print('RELEASE_CHECK_PASS')
