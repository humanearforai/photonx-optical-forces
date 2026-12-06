"""Explicit allowlist packaging and integrity verification. MIT license."""
from pathlib import Path
import hashlib,json,zipfile
P=Path(__file__).resolve().parent
names=['NOTE.txt','NOTE.pdf','README.md','verification.py','RESULTATS.json',
       'figure_homogeneite.svg','requirements.txt','build_pdf.py','pack.py','LICENSES.txt','LICENSE-MIT.txt']
digest=lambda b:hashlib.sha256(b).hexdigest()
manifest=[dict(path=n,size=(P/n).stat().st_size,sha256=digest((P/n).read_bytes())) for n in names]
(P/'MANIFESTE.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
archive=P/'homogeneite-1.0.0.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for name in names+['MANIFESTE.json']:z.write(P/name,name)
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert set(z.namelist())==set(names+['MANIFESTE.json'])
    for f in manifest:
        b=z.read(f['path']); assert len(b)==f['size'] and digest(b)==f['sha256']
(P/'SHA256SUMS.txt').write_text(digest(archive.read_bytes())+'  '+archive.name+'\n',encoding='utf-8')
print(json.dumps(dict(files=len(manifest),archive_bytes=archive.stat().st_size,sha256=digest(archive.read_bytes()))))
