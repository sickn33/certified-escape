"""Recreate the historical input ZIP required by the optional portable checker."""
from pathlib import Path
import argparse
import hashlib
import stat
import zipfile

BASE = Path(__file__).resolve().parents[1] / 'reproduction'
SNAP = BASE / 'CertifiedEscape'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path, help='Fresh path for CertifiedEscape.zip')
    dst = parser.parse_args().destination
    expected = (BASE / 'record/CertifiedEscape.zip.sha256').read_text().split()[0]
    manifest = Path('SHA256SUMS')
    rows = (SNAP / manifest).read_text().splitlines()
    hashes = {}
    for line in rows:
        digest, name = line.split('  ', 1)
        key = Path(name)
        if key.is_absolute() or '..' in key.parts or key in hashes or key == manifest:
            raise ValueError(name)
        hashes[key] = digest
    with zipfile.ZipFile(dst, 'x') as out:
        for rel in sorted([*hashes, manifest]):
            file = SNAP / rel
            if file.is_symlink() or SNAP.resolve() not in file.resolve().parents:
                raise ValueError(rel)
            data = file.read_bytes()
            if rel != manifest and hashlib.sha256(data).hexdigest() != hashes[rel]:
                raise ValueError(f'File hash mismatch for {rel}')
            item = zipfile.ZipInfo('CertifiedEscape/' + rel.as_posix(), (2026, 12, 13, 0, 0, 0))
            item.create_system = 3
            item.external_attr = (stat.S_IFREG | 0o644) << 16
            method = zipfile.ZIP_STORED if rel.suffix in ('.gz', '.zip') else zipfile.ZIP_DEFLATED
            out.writestr(item, data, compress_type=method, compresslevel=5)
    h = hashlib.sha256()
    with dst.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    print(h.hexdigest(), dst)
    if h.hexdigest() != expected:
        raise SystemExit('Archive bytes differ. Check the Python and zlib versions before using the portable checker.')


if __name__ == '__main__':
    main()
