"""Create a source-and-model ZIP, excluding local builds and machine state."""
from pathlib import Path
import zipfile

root=Path(__file__).resolve().parent
target=root.parent/'M-1B2B-0.1.2.zip'
with zipfile.ZipFile(target,'x',compression=zipfile.ZIP_DEFLATED) as archive:
    for path in sorted(root.rglob('*')):
        rel=path.relative_to(root)
        if not path.is_file() or any(p in ('build','__pycache__','.git') for p in rel.parts):continue
        if path.name=='.DS_Store' or path.suffix=='.pyc':continue
        archive.write(path,Path(root.name)/rel)
print(target.name)
