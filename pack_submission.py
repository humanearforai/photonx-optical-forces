from pathlib import Path
import json,hashlib,zipfile
B=Path(__file__).resolve().parent
files=[p for p in B.rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts and p.suffix not in ['.pyc','.zip'] and p.name not in ['MANIFEST_SHA256.json','SHA256_LIVRAISON.txt','LIVRAISON_LOCALE.json'] and not p.name.startswith('page-') and p.name!='PhotonX_note_technique_v1.pdf']
files=sorted(files)
entries=[dict(path=p.relative_to(B).as_posix(),size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files]
(B/'MANIFEST_SHA256.json').write_text(json.dumps({'version':'1.0.0','doi':'10.5281/zenodo.24873943','files':entries},ensure_ascii=False,indent=2)+'\n',encoding='utf8')
archive=B/'PhotonX_1.0.0_reproductible.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in files+[B/'MANIFEST_SHA256.json']:z.write(p,p.relative_to(B).as_posix())
deliver=[archive,B/'output/PhotonX_note_technique_1.0.0.pdf']
h=[dict(file=p.name,size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),md5=hashlib.md5(p.read_bytes()).hexdigest()) for p in deliver]
(B/'SHA256_LIVRAISON.txt').write_text('\n'.join(f"{e['sha256']}  {e['file']}" for e in h)+'\n',encoding='utf8')
(B/'LIVRAISON_LOCALE.json').write_text(json.dumps(h,indent=2)+'\n',encoding='utf8')
print(json.dumps(h,indent=2))
