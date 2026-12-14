"""Preserve the archived mass plot as vector paths, including its mathematical labels."""
from pathlib import Path
import tempfile, subprocess
root=Path(__file__).resolve().parents[1]
src=root/'reproduction'/'CertifiedEscape'/'figures'/'mass.pdf'
with tempfile.TemporaryDirectory() as d:
    svg=Path(d)/'mass.svg'
    subprocess.run(['pdftocairo','-svg',src,svg], check=True)
    subprocess.run(['rsvg-convert','-f','pdf1.5','-o',root/'figures'/'mass.pdf',svg],check=True)
