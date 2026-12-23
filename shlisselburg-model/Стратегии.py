"""Проверка стратегий Шлиссельбурга. Python 3.12, pyproj и shapely >=2.0.
python Стратегии.py <каталог с исходным landuse.geojson и папками Сервисы и Сценарий> <путь к model-and-gis.zip>
Без аргументов оба источника ищутся в папке Рабочие. Вывод в JSON.
"""
from pathlib import Path
import math, json, zipfile, hashlib, csv, io, sys
from pyproj import Transformer
from shapely.geometry import shape
import shapely as sh
from shapely.ops import transform

base=Path(__file__).resolve().parent/'Рабочие'
root=Path(sys.argv[1]) if len(sys.argv)>1 else base
archive=Path(sys.argv[2]) if len(sys.argv)>2 else base/'model-and-gis.zip'
def checked(f,h):
    if hashlib.sha256(f.read_bytes()).hexdigest()!=h:
        raise ValueError(f'Другая редакция {f.name}')
checked(archive,'0123ec31fd98ec86a929ae7f045e1284badcb558b86c500c675349b898d6f7aa')
digests={
'landuse':'468d9a1e63e43caeb5736726239f6225669fec4594a571c2ae648be69ac07895',
'Сценарий/landuse':'b54bc95c1fd48538ff840053b81367b1c50bf4762a23a6a6e01ea53cb65f8d2a',
'Сервисы/library':'0e1a4c2dd7f2502860432a51bd74f0bf46b11746959a58ff6767e7c483881beb',
'Сервисы/sport_centre':'19ee60650dfc0bfdbe8848956ae7f67c3430ff9deca9f39c6db9a33fec0f7fcb',
'Сценарий/camp':'3dec1a331140639589ffa16bee13ba6894402fdb3a5ea170a087ef1341a5e717',
'Сценарий/library':'f405ae48bae88f9a9dcfc30646fe5f790737616d48b02c9519738dcef016061b',
'Сценарий/sport_centre':'c19024c2514eee41b8e547ff7ffabf8031396d5627bd3e2d827dc9843716bc9e',
'Сценарий/port':'206dd3614903f0cad90cecd43698e23a3678370cfcea7117cd61975e76f3a2b7'}
metric=Transformer.from_crs(4326,32636,always_xy=True).transform
def sites(name):
    f=root/(name+'.geojson')
    checked(f,digests[name])
    data=json.loads(f.read_text('utf-8-sig'))
    assert data.get('crs',{}).get('properties',{}).get('name','CRS84').endswith(('CRS84','4326'))
    return [transform(metric,shape(t['geometry'])) for t in data['features']]
with zipfile.ZipFile(archive) as z:
    def rows(name,sep=','):
        return list(csv.DictReader(io.StringIO(z.read(name).decode('utf-8-sig')),delimiter=sep))
    pts=rows('access/inputs/Близость/Точки.csv',';')
    stop=rows('transport/bus/Пути к остановкам.csv')
    early=rows('transport/early-test/plan.csv')
    access=rows('access/calc/results.csv')
def num(v):return float(v.replace(',','.'))
def weight(t):return num(t['weight'])
def pop(q):return math.fsum(map(weight,q))
homes=[t for t in pts if t['origin']=='home']
added=[t for t in pts if t['origin']=='zone']
assert math.isclose(pop(homes),13850) and math.isclose(pop(added),4542)
def zoning(name):
    features=json.loads((root/(name+'.geojson')).read_text('utf-8-sig'))['features']
    return sh.make_valid(sites(name)),[f['properties'] for f in features]
old,orig=zoning('landuse')
plan,props=zoning('Сценарий/landuse')
typ='Тип функциональной зоны'
biz='Общественно-деловая зона'
rec='Рекреационная зона'
ind='Промышленная зона'
assert all(r['Год']==2023 for r in orig)
def union(gs):return sh.union_all(list(gs))
classes=sorted(set(r[typ] for r in props))
areas={k:union(g for g,r in zip(plan,props) if r[typ]==k) for k in classes}
extent=union(plan)
conflict=union(g.intersection(areas[k]) for l,g in areas.items() for k in classes if l<k)
unique=extent.difference(conflict)
# Из пересечений в одинаковых границах собираем матрицу смены функции.
changed={}
tree=sh.STRtree(old)
for k in classes:
    footprint=areas[k].difference(conflict)
    for i in tree.query(footprint):
        key=orig[i][typ]
        if key=='Неизвестная зона':continue
        ha=old[i].intersection(footprint).area/10000
        if ha>0:changed.setdefault(key,{})[k]=changed.get(key,{}).get(k,0)+ha
before={k:sum(r.values()) for k,r in changed.items()}
after={k:sum(r.get(k,0) for r in changed.values()) for k in classes}
assert math.isclose(sum(before.values()),sum(after.values()))
balance={k:{'base':before.get(k,0),'plan':after.get(k,0),'delta':after.get(k,0)-before.get(k,0)} for k in sorted(set(before)|set(after))}
out={'extent_ha':extent.area/10000,'conflict_ha':conflict.area/10000,'comparable_ha':sum(before.values()),'balance_ha':balance,'changes_ha':changed}
out['business_share_pct']=100*balance[biz]['delta']/(balance[biz]['delta']+balance[rec]['delta'])
if "--core-only" in sys.argv[3:]:
    out["skipped"]=["camp","port","library","sport_centre"]
else:
    camps=sites('Сценарий/camp')
    sites_sw=[i for i,g in enumerate(plan)if any(g.contains(pt)for pt in camps)]
    assert {props[i]['fid'] for i in sites_sw}=={84,85,86}
    assert all(props[i][typ]==rec for i in sites_sw)
    sw=union(plan[i] for i in sites_sw).difference(conflict)
    out['southwest']={'area_ha':sw.area/10000,'former_industrial_ha':sum(sw.intersection(old[i]).area for i in tree.query(sw) if orig[i][typ]==ind)/10000,'camp_points':len(camps)}
    port,=sites('Сценарий/port')
    out['port_ha']=port.area/10000
    out['port_recreation_ha']=port.intersection(areas[rec]).area/10000
    def nearest(t,places):
        return min(math.hypot(num(t['x'])-p.x,num(t['y'])-p.y) for p in places)
    def mean(q,places):return math.fsum(weight(t)*nearest(t,places) for t in q)/pop(q)
    for name in ['library','sport_centre']:
        first=sites('Сервисы/'+name)
        both=first+sites('Сценарий/'+name)
        assert all(g.geom_type=='Point' for g in both)
        out[name]=dict(base_m=mean(homes,first),base_count=len(first),plan_count=len(both),fixed_population_m=mean(homes,both),new_residents_m=mean(added,both),plan_m=mean(pts,both))
assert math.isclose(pop(stop),4542)
orig={t['oid']:t for t in early if t['origin']=='zone'}
assert len(orig)==len(stop)==len(set(t['oid'] for t in stop))
for t in stop:
    b=orig[t['oid']]
    assert all(t[x]==b[x] for x in ('block','src_id','origin')) and math.isclose(weight(t),weight(b))
    assert min(float(v or 'inf') for k,v in b.items() if k.startswith('st'))>500
    for v in ['A','B']:
        d=min(float(t[k] or 'inf') for k in t if k.startswith(v))
        assert math.isclose(d,float(t['min_'+v] or 'inf'))
out['bus']={}
for k in ['all']+sorted(set(t['src_id'] for t in stop)):
    q=stop if k=='all' else [t for t in stop if t['src_id']==k]
    out['bus'][k]=dict(added=pop(q),**{v:pop(t for t in q if float(t['min_'+v] or 'inf')<=500) for v in ('A','B')})
out['education']={}
base_pc={r['kind']:100*float(r['within'])/float(r['demand']) for r in access if r['stage']=='A'}
for r in access:
    if r['stage'] not in 'ABCEJ':continue
    index=r['stage']+'_'+r['kind']
    pc=100*float(r['within'])/float(r['demand'])
    assert abs(pc-float(r['provision']))<1e-5
    out['education'][index]=dict(provision=pc,delta_pp=pc-base_pc[r['kind']],gap=int(r['gap']))
print(json.dumps(out,ensure_ascii=False,indent=2))
