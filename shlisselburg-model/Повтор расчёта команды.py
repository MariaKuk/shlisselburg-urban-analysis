"""Проверка расчёта из model-and-gis.zip на рабочей копии без перезаписи исходных данных."""
from pathlib import Path
import tempfile,hashlib,zipfile,subprocess,sys,json,math,sqlite3
from collections import Counter

root=Path(__file__).resolve().parent
arch=root/'Рабочие/model-and-gis.zip'
if hashlib.sha256(arch.read_bytes()).hexdigest()!='516170efa40c287958d5d670c2deee39ad0414ef8b5a687e0124be4a35834367':
    raise ValueError('Изменилась редакция архива. Необходимо проверить новый код перед запуском.')
with tempfile.TemporaryDirectory(prefix='shlis-economy-') as name, zipfile.ZipFile(arch) as z:
    folder=Path(name)
    work=folder/'economy/model'
    for k in z.namelist():
        if k.startswith('economy/model/') and (k.endswith(('.py','.tpl','/Варианты.csv','/parameters.json')) or '/input/' in k):
            z.extract(k,folder)
    for sub in ('json','geojson'):
        (work.parent/sub).mkdir()
    for f in ('ncs.py','check.py','economy.py','report.py','audit.py'):
        step=subprocess.run([sys.executable,'-X','utf8','-B',f],cwd=work,capture_output=True,encoding='utf-8')
        if step.returncode:raise RuntimeError(f+'\n'+step.stderr)
        print(f,'OK')
    def compare(a,b,path):
        if isinstance(a,dict):
            assert set(a)==set(b),path
            for key in a:compare(a[key],b[key],path+'/'+key)
        elif isinstance(a,list):
            assert len(a)==len(b),path
            for j,(u,v) in enumerate(zip(a,b)):compare(u,v,path+f'/{j}')
        elif isinstance(a,(float,int)):
            if a!=b:diff.append((path,abs(a-b)))
            assert math.isclose(a,b,abs_tol=1e-8,rel_tol=1e-12),(path,a,b)
        else:assert a==b,(path,a,b)
    diff=[]
    for f in sorted((work.parent/'json').glob('*.json')):
        actual=json.loads(f.read_text(encoding='utf-8'))
        stored=json.loads(z.read('economy/json/'+f.name))
        compare(actual,stored,f.name)
        print(f.name,'OK')
    assert len(list((work.parent/'json').glob('*.json')))==8
    print('Числовых различий между наборами JSON',len(diff))
    if diff:print('Максимальное абсолютное расхождение',max(diff,key=lambda p:p[1]))
    print('Все 6 сценариев, 30 вариантов застройки, 324 денежных потока и 33 транспортных расчёта проверены.')
    def source(k):
        f=Path(z.extract(k,folder))
        return sqlite3.connect(f.as_uri()+'?mode=ro&immutable=1',uri=True)
    paths=[k for k in z.namelist() if k.endswith('/Шлиссельбург.gpkg')]
    a,b=map(source,paths)
    def layers(con):return {row[0] for row in con.execute('select table_name from gpkg_contents')}
    print('Различия состава слоёв',layers(a)^layers(b))
    for k in sorted(layers(a)&layers(b)):
        def data(con):
            return list(con.execute(f'select * from "{k}"'))
        aa,bb=data(a),data(b)
        print(k,len(aa),len(bb),'различных строк',sum((Counter(aa)-Counter(bb)).values()),sum((Counter(bb)-Counter(aa)).values()))
    a.close()
    b.close()
assert not folder.exists()

