import argparse, hashlib, json
from pathlib import Path
p=argparse.ArgumentParser(); p.add_argument('directory',type=Path); p.add_argument('output',type=Path); a=p.parse_args()
root=a.directory.resolve(); output=a.output.resolve()
files={f.relative_to(root).as_posix():hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(root.rglob('*')) if f.is_file() and f.resolve()!=output and not any(x in ('.git','.venv','__pycache__','.pytest_cache') for x in f.relative_to(root).parts)}
output.write_text(json.dumps(files,indent=2)+'\n',encoding='utf-8')
