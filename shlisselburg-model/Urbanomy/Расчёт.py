"""Шлиссельбург. Запуск из каталога с исходной версией скрипта. Входы только для чтения."""
from pathlib import Path
import sys, hashlib, zipfile, json, argparse, platform
from importlib.metadata import version
import numpy as np
import pandas as pd
import geopandas as gpd
import shapely as sh
import catboost as cb
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial.distance import cdist

here = Path(__file__).resolve().parent
i = here/'Данные'
src = i
gp = i/'Шлиссельбург.gpkg'
zpath = i/'urbanomy_qgis_portable_0.3.3.zip'
wheel = i/'blocksnet-1.0.0a9-py3-none-any.whl'
folders = ('', 'Сценарий/')
inputs = [gp, zpath, wheel] + [src/(f+n+'.geojson') for f in folders for n in ('landuse','roads')]
missing = [f for f in inputs if not f.is_file()]
if missing:
    raise SystemExit('Добавьте исходные файлы по README.md: '+', '.join(str(f.relative_to(here)) for f in missing))
sha = lambda x: hashlib.sha256(x.read_bytes()).hexdigest()
files = {x.relative_to(i).as_posix():sha(x) for x in inputs}
assert sha(zpath)=='b6fc2973a7e028778fd3c4e5a85a9edd7486e81b0126d232b8c861ca168cb8a7'
assert sha(wheel)=='512cdbe1cd1a56f76960a8d7db8045212ceef1e14f274cc9b00a9f7ae1856df7'
with zipfile.ZipFile(zpath) as z:
    blob=z.read(next(k for k in z.namelist() if k.endswith(".cbm")))
model_sha=hashlib.sha256(blob).hexdigest()
assert model_sha=='a39448f9521fc533f86594f541962d0780a35439b4bbd5a443f23dbb5ba530b0'
m=cb.CatBoostRegressor()
m.load_model(blob=blob)
original_path=sys.path.copy()
try:
    sys.path[:0]=[str(zpath/'urbanomy_qgis/backend/src'),str(wheel)]
    from urbanomy import qgis_backend as ub
    from urbanomy.methods.land_value_modeling import LandPriceEstimator
finally:
    sys.path[:]=original_path

def score(frame):
    """Два расчёта. Плагин Urbanomy и прямая сборка всех 101 признака."""
    features=frame[['geometry',*ub.FEATURE_COLUMNS]].copy().reset_index(drop=True)
    estimator=ub._new_estimator(features,m)
    result=ub._predict(estimator,features)
    x=features.drop(columns='geometry').copy()
    for col in ('land_use','morphotype'):
        x[col]=x[col].map(lambda v: 'missing' if pd.isna(v) else v.upper().removeprefix('LANDUSE.'))
    numeric=x.select_dtypes(include='number')
    xy=sh.get_coordinates(features.centroid)
    dist=cdist(xy,xy)
    for r in (500,1000,2000,3000):
        adj=((dist>0)&(dist<=r)).astype(float)
        n=adj.sum(axis=1)
        means=(adj@numeric.fillna(numeric.mean()).to_numpy())/np.maximum(n,1)[:,None]
        x=pd.concat([x,pd.DataFrame(means,columns=[f'lag{r}_{k}' for k in numeric])],axis=1)
        x[f'n_neighbors_{r}']=n
    cols=m.feature_names_
    assert len(cols)==101 and set(cols)==set(x.columns)
    pd.testing.assert_frame_equal(x[cols],estimator._design_matrix(features)[cols],
                                  check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-10)
    np.testing.assert_array_equal(np.expm1(m.predict(x[cols])),result.land_value)
    np.testing.assert_allclose(result.land_value_per_100m2,100*result.land_value/features.site_area.where(features.site_area>0))
    return result[['land_value','land_value_per_100m2']]

def read(name):
    f=gpd.read_file(gp,layer=name)
    assert f.crs.to_epsg()==32636 and f.geometry.is_valid.all()
    return f
def geo(folder,name):
    f=gpd.read_file(src/(folder+name+'.geojson')).to_crs(32636)
    f.geometry=f.geometry.make_valid()
    return f[~f.geometry.is_empty & ~sh.is_missing(f.geometry)].copy()

def graph(lines):
    """Плоский неориентированный граф, узлы в местах пересечений."""
    parts=sh.get_parts(sh.union_all(lines))
    coords,ids=sh.get_coordinates(parts,return_index=True)
    points,inv=np.unique(coords,axis=0,return_inverse=True)
    inv=inv.ravel()
    e=np.column_stack([inv[:-1],inv[1:]])[ids[:-1]==ids[1:]]
    e=np.unique(np.sort(e,axis=1),axis=0)
    e=e[e[:,0]!=e[:,1]]
    length=np.linalg.norm(points[e[:,0]]-points[e[:,1]],axis=1)
    net=csr_matrix((length,(e[:,0],e[:,1])),shape=(len(points),)*2)
    count,c=connected_components(net,directed=False)
    comp=c[e[:,0]]
    keep=comp==np.bincount(comp,weights=length).argmax()
    segments=sh.linestrings(points[e[keep]])
    return net,segments,e[keep],dict(parts=int(count),km=length.sum()/1000,used_km=length[keep].sum()/1000)

def access(blocks,network):
    net,segments,edges,diag=network
    origin=blocks.geometry.representative_point().to_numpy()
    idx=sh.STRtree(segments).nearest(origin)
    snap=sh.distance(origin,segments[idx])
    along=sh.line_locate_point(segments[idx],origin)
    ends=edges[idx]
    costs=np.column_stack([along,sh.length(segments[idx])-along])
    D=dijkstra(net,directed=False,indices=ends.ravel())[:,ends.ravel()]
    total=np.min(D.reshape(len(idx),2,len(idx),2)+costs[:,:,None,None]+costs[None,None,:,:],axis=(1,3))
    total=np.where(idx[:,None]==idx,np.abs(along[:,None]-along),total)
    minutes=(total+snap[:,None]+snap)*60/5000
    np.fill_diagonal(minutes,0)
    assert np.isfinite(minutes).all()
    np.testing.assert_allclose(minutes,minutes.T,atol=1e-9)
    return minutes@blocks.area.to_numpy()/blocks.area.sum(),snap,minutes

rules={'Жилая зона':'residential','Общественно-деловая зона':'business',
       'Рекреационная зона':'recreation','Особого назначения':'special',
       'Транспортная зона':'transport','Промышленная зона':'industrial'}
classes=list(rules.values())+['agriculture']
def zoning(project):
    used=sh.Polygon()
    result={k:sh.Polygon() for k in classes}
    for folder in (reversed(folders) if project else ['']):
        zone=geo(folder,'landuse')
        names=zone['Тип функциональной зоны'].map(rules)
        for k in ['special','business','recreation','industrial','transport','residential']:
            poly=sh.union_all(zone.geometry[names==k]).difference(used)
            if poly.area>0:
                result[k]=result[k].union(poly)
                used=used.union(poly)
    return result

def shares(blocks,zones):
    s=pd.DataFrame(index=blocks.index)
    geoms=blocks.geometry.to_numpy()
    idx=sh.STRtree(geoms)
    for k,g in zones.items():
        parts=sh.get_parts(g)
        a,b=idx.query(parts,predicate='intersects')
        overlap=sh.area(sh.intersection(parts[a],geoms[b]))
        s[k]=np.bincount(b,weights=overlap,minlength=len(blocks))/blocks.area
    assert s.sum(axis=1).max()<=1+1e-8
    s['share']=s.max(axis=1).replace(0,np.nan)
    s['land_use']=('LandUse.'+s[classes].idxmax(axis=1).str.upper()).where(s.share.notna(),None)
    return s

def morph(l,fsi,mxi):
    # Пороговые правила BlocksNet 1.0.0a9, analysis/morphotypes/strelka.py
    if fsi<=0:return None
    if l>=9:
        if mxi<.1:return 'high-rise non-residential'
        return 'high-rise soviet microdistrict' if fsi<=1.5 else 'high-rise modern microdistrict'
    if l>=4:
        if mxi<.2:return 'mid-rise non-residential'
        if mxi<.45:return 'mid-rise microdistrict' if fsi<=.8 else 'mid-rise block'
        if mxi>=.6 and fsi>1.5:return 'central model'
        return 'mid-rise'
    if mxi<.05:return 'low-rise non-residential'
    return 'individual residential' if fsi<=.1 else 'low-rise model'

def features(blocks,building,key,zone,paths,pop,floors):
    cols=['footprint_area','build_floor_area','living_area','non_living_area','population']
    agg=building.groupby(key)[cols].sum().reindex(blocks.block_id,fill_value=0).reset_index(drop=True)
    np.testing.assert_array_equal(agg.population,blocks.pop_base)
    assert blocks.block_id.is_unique and (blocks.area>0).all()
    agg['population']=blocks[pop]
    extra=blocks[pop]-blocks.pop_base
    house=building[building.is_living==1]
    for k in cols[1:4]:
        agg[k]+=extra*house[k].sum()/blocks.pop_base.sum()
    agg['footprint_area']+=extra*house.build_floor_area.sum()/blocks.pop_base.sum()/floors
    v=gpd.GeoDataFrame(pd.concat([blocks[['geometry','block_id']],agg,zone],axis=1),crs=blocks.crs)
    v['site_area']=v.area
    v['fsi']=v.build_floor_area/v.site_area
    v['gsi']=v.footprint_area/v.site_area
    v['mxi']=(v.living_area/v.build_floor_area).fillna(0)
    v['l']=(v.build_floor_area/v.footprint_area).fillna(0)
    v['morphotype']=[morph(*row) for row in zip(v.l,v.fsi,v.mxi)]
    v['area_accessibility'],v['snap_m']=paths[:2]
    v['add']=extra
    v[['land_value','land_value_per_100m2']]=score(v)
    return v

def run():
    base,plan,build=map(read,['base_blocks','plan_blocks','buildings'])
    assert (len(base),len(plan),len(build))==(220,275,3401)
    assert sh.symmetric_difference(base.geometry.union_all(),plan.geometry.union_all()).area<1e-5
    roads,new=[geo(f,'roads').geometry for f in folders]
    net=graph(roads)
    ext=graph(pd.concat([roads,new]))
    links=access(plan,net)
    alt=access(plan,ext)
    pos=sh.get_coordinates(plan.geometry.representative_point())
    direct=(cdist(pos,pos)@plan.area.to_numpy()/plan.area.sum()*60/5000,np.zeros(len(plan)))
    default=zoning(False)
    a=shares(base,default)
    b=shares(plan,default)
    c=shares(plan,zoning(True))
    house=build[build.is_living==1]
    floors=house.build_floor_area.sum()/house.footprint_area.sum()
    data={'base220':features(base,build,'block_id',a,access(base,net),'pop_base',floors)}
    for key,zone,path,pop,h in [
        ('before',b,links,'pop_base',floors),('zoning',c,links,'pop_base',floors),
        ('low',c,links,'pop_low',floors),('main',c,links,'population',floors),
        ('high',c,links,'pop_high',floors),('five',c,links,'population',5),
        ('roads',c,alt,'population',floors),('direct0',b,direct,'pop_base',floors),
        ('direct1',c,direct,'population',floors)]:
        data[key]=features(plan,build,'plan_id',zone,path,pop,h)
    ref=data['before']
    assert [data[k].population.sum() for k in ('before','low','main','high')]==[13850,17159,18392,19625]
    for k,v in data.items():
        if k not in ('base220','direct0'):
            v['delta']=v.land_value-ref.land_value
            v['delta100']=v.land_value_per_100m2-ref.land_value_per_100m2
            if k=='direct1':
                v['delta']=v.land_value-data['direct0'].land_value
                v['delta100']=v.land_value_per_100m2-data['direct0'].land_value_per_100m2
    pieces=sh.intersection(plan.geometry.to_numpy(),read('plan_housing').geometry.union_all())
    ix,j=sh.STRtree(build.geometry).query(pieces,predicate='intersects')
    used=np.bincount(ix,weights=sh.area(sh.intersection(pieces[ix],build.geometry.to_numpy()[j])),minlength=len(plan))
    free=sh.area(pieces)-used
    needed=data['high'].footprint_area-ref.footprint_area
    assert (needed<=free).all()
    return data,dict(max_share=float((needed/free).max()),base=net[-1],extended=ext[-1],floors=floors),links[2],alt[2]

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Расчёт всех сценариев Шлиссельбурга')
    parser.add_argument('--out',type=Path,default=here/'Повторный расчёт',help='Новая папка для результатов')
    parser.add_argument('--check',action='store_true',help='Повторить расчёт и сравнить с сохранённым')
    args=parser.parse_args()
    saved=here/'Результаты'
    if (saved/'Входы.json').is_file():
        previous=json.loads((saved/'Входы.json').read_text(encoding='utf-8'))
        if files!=previous['sha256']:raise ValueError('Изменилась редакция исходных данных')
    if not args.check and args.out.exists():raise FileExistsError('Укажите новую папку через --out')
    frames,info,t0,t1=run()
    matrix={'roads0':t0,'roads1':t1,'block_id':frames['before'].block_id.to_numpy(dtype=str)}
    summary=pd.DataFrame([dict(case=k,blocks=len(f),area_m2=f.area.sum(),pop=int(f.population.sum()),
                              rub=f.land_value.sum(),rub100=f.land_value.sum()*100/f.area.sum(),
                              delta=f.delta.sum() if 'delta' in f else None,
                              coverage=(f[classes].sum(axis=1)*f.area).sum()/f.area.sum(),
                              missing=int(f.share.isna().sum())) for k,f in frames.items()])
    print(summary.to_string(index=False))
    if args.check:
        with np.load(saved/'Время.npz') as prev:
            for k,v in matrix.items():np.testing.assert_array_equal(prev[k],v)
        for k,f in frames.items():
            prev=gpd.read_file(saved/'Кварталы.gpkg',layer=k)
            assert sh.equals_exact(prev.geometry.to_numpy(),f.geometry.to_numpy(),0).all()
            pd.testing.assert_frame_equal(prev.drop(columns='geometry'),f.drop(columns='geometry'),
                                          check_exact=True,check_dtype=False,check_like=True)
        pd.testing.assert_frame_equal(summary,pd.read_csv(saved/'Сценарии.csv',sep=';',decimal=',',
                                    float_precision='round_trip'),check_exact=True)
        print('Все значения и геометрия совпадают.')
    else:
        out=args.out
        out.mkdir(parents=True,exist_ok=False)
        for k,f in frames.items():
            f.to_file(out/'Кварталы.gpkg',layer=k,index=False,driver='GPKG')
        np.savez_compressed(out/'Время.npz',**matrix)
        summary.to_csv(out/'Сценарии.csv',index=False,sep=';',decimal=',',encoding='utf-8-sig')
        meta=dict(sha256=files,model=model_sha,script=sha(Path(__file__)),python=platform.python_version(),
                  packages={k:version(k) for k in ['pyogrio','pyproj','catboost','scipy','libpysal','pandas',
                  'geopandas','shapely','scikit-learn','numpy','matplotlib']},network=info)
        (out/'Входы.json').write_text(json.dumps(meta,indent=2,ensure_ascii=True),encoding='utf-8')

