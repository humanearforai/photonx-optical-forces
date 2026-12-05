from pathlib import Path
import json,hashlib
B=Path(__file__).resolve().parent
m=json.loads((B/'MANIFEST_SHA256.json').read_text(encoding='utf8'))
for f in m['files']:
    p=B/f['path'];b=p.read_bytes()
    assert len(b)==f['size'],f['path']
    assert hashlib.sha256(b).hexdigest()==f['sha256'],f['path']
print('PASS',len(m['files']),'files; integrity only, not physical validation')
