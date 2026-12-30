"""Bundle Variant3D into a single HTML file with no external runtime dependencies."""
from pathlib import Path
import json
def read(s):return Path(s).read_text(encoding='utf8')
def embed(s):return json.dumps(json.loads(read(s)),ensure_ascii=True,separators=(',',':')).replace('<',r'\u003c')
page=read('src/index.html')
for tag,value in {
    'CSS':read('src/style.css'),'DATA':embed('data/atlas.json'),'BLANK':embed('src/blank.json'),
    'WORKER':read('src/analysis.js'),'VIEWER':read('src/viewer.js'),'EXPORT':read('src/export.js'),
    'APP':read('src/app.js')}.items():
    k='/*'+tag+'*/'
    assert page.count(k)==1 and '</script' not in value.lower()
    page=page.replace(k,value)
Path('dist').mkdir(exist_ok=True)
Path('dist/index.html').write_text(page,encoding='utf8')
print('Variant3D',len(page.encode()),'bytes')
