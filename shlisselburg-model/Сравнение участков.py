"""Второй сад в Шлиссельбурге. Сравнение точек на пешеходной сети и дополнительная проверка в зоне 62.
Код 620 в выходной таблице обозначает смещённую точку этой же зоны.
Из проверенного архива берётся исходная процедура построения графа. Расстояния проверяются в NetworkX.
Параметр --pairs Пары.json сравнивает 20 пар входов. Параметр --sample проверяет точку № 59. Вызов без аргументов выводит сводку. Первый аргумент, если указан, задаёт новый JSON для сохранения.
"""
from pathlib import Path
import tempfile,hashlib,zipfile,io,json,sys
import pandas as pd,numpy as np,geopandas as gpd
p=Path(__file__).resolve().parent
arch=p/'Рабочие/model-and-gis.zip'
assert hashlib.sha256(arch.read_bytes()).hexdigest()=='516170efa40c287958d5d670c2deee39ad0414ef8b5a687e0124be4a35834367'
with tempfile.TemporaryDirectory(prefix='shlis-approach-') as name,zipfile.ZipFile(arch) as z:
 root=Path(name)/'access'
 for k in z.namelist():
    if k.startswith('access/') and (not k.startswith('access/calc/') or k.endswith(('parameters.json','/plan.csv'))):z.extract(k,name)
 net=(root/'network.py').read_text(encoding="utf-8")
 net=net[:net.index('from iduedu')]+'''
def get_dist_matrix(G,sources,targets,weight,dtype):
    values=[nx.single_source_dijkstra_path_length(G,u,weight=weight) for u in sources]
    return pd.DataFrame([[dist.get(v,np.inf) for v in targets] for dist in values],index=sources,columns=targets)
class ServiceType:
    def __init__(self,name):
        self.demand,self.accessibility=json.loads(Path('calc/parameters.json').read_text())[name][:2]
    def calculate_in_need(self,n):return (n*self.demand+999)//1000
SERVICE_TYPES=[dict(name='school'),dict(name='kindergarten')]
'''+net[net.index('base=Path'):]

 net=net[:net.index("  best=max(opts")]+"""
  zone=g.read_file(db,layer='plan_housing').query('src_id==62').geometry.item()
  buildings=g.read_file(db,layer='buildings')
  original=next(o for o in opts if o['zone']==62)
  assert buildings.loc[buildings.intersects(original['geometry']),'src_id'].to_list()==[2244]
  tree=s.STRtree(buildings.geometry)
  def outside(pt):
    if not zone.contains(pt) or len(tree.query(pt,predicate='intersects')):return False
    return any(len(tree.query(s.LineString([pt.coords[0],rev2[j]]),predicate='intersects'))==0 for j in G.neighbors(ids[pt.coords[0]]))
  rev2=list(ids)
  points=sorted(set(snapped[nn+i] for i in np.flatnonzero((d.origin=='zone')&(d.src_id==62)&uncovered) if snapped[nn+i] is not None))
  candidates=[s.Point(u) for u in points if outside(s.Point(u))]
  best=min(candidates,key=lambda pt:pt.distance(original['geometry']))
  route=nx.single_source_dijkstra_path_length(G,ids[best.coords[0]],weight='m')
  old=pd.read_csv(out/'original.csv')
  np.testing.assert_allclose(d['opt62'],old['opt62'],atol=1.e-7)
  walk=np.array([route.get(ids.get(q,-1),np.inf) for q in snapped[nn:]])+np.array(dist[nn:])
  print('point',best.x,best.y,'shift',best.distance(original['geometry']),'distance',buildings.distance(best).min(),'extra',d.weight[uncovered&(walk<=525)].sum(),flush=True)
  pd.DataFrame(dict(oid=d.oid,alternative=walk,x=best.x,y=best.y)).to_csv(out/'alternative.csv',index=False)
run('plan')
"""
 (root/'calc/original.csv').write_bytes(z.read('access/calc/plan.csv'))
 (root/'verify.py').write_text(net,encoding="utf-8")
 import subprocess
 a=subprocess.run([sys.executable,'-X','utf8','-B','verify.py'],cwd=root,capture_output=True,encoding="utf-8")
 if a.returncode:raise RuntimeError(a.stderr[-700:])
 print(a.stdout[-360:])
 alt=pd.read_csv(root/'calc/alternative.csv')
assert not Path(name).exists()
import objectnat as on
p=Path(__file__).resolve().parent
archive=p/'Рабочие/model-and-gis.zip'
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='516170efa40c287958d5d670c2deee39ad0414ef8b5a687e0124be4a35834367'
def assign(weights,n,seed):
    # Стратифицированное округление как в access/provision.py
    rng=np.random.default_rng(seed)
    order=rng.permutation(len(weights))
    ends=np.r_[0,np.cumsum(weights[order])]
    result=np.zeros(len(order),dtype=int)
    result[order]=np.diff(np.floor(ends/ends[-1]*n+rng.random())).astype(int)
    return result
with zipfile.ZipFile(archive) as z, tempfile.TemporaryDirectory(prefix='shlis-sites-') as name:
    def csv(k):return pd.read_csv(io.BytesIO(z.read('access/calc/'+k+'.csv')))
    gp=z.extract('access/calc/walk.gpkg',name)
    P=gpd.read_file(gp,layer='origins').set_index('oid')
    S=gpd.read_file(gp,layer='services').set_index('sid')
    cand=gpd.read_file(gp,layer='candidates').set_index('zone')
    plan=csv('plan').set_index('oid').loc[P.index]
    results=csv('results')
    sample=csv('runs')
assert on.__version__=='3.2.1'
proposals=[]
def test(kind,zone=None,first=None):
    svc=S[S.kind==kind].copy()
    mat=plan[svc.index].copy()
    if kind=='school':
        svc.loc['scn0','capacity']=591
        N,base,T=2208,1662,15
    else:
        N,base,T=1122,845,7
        if zone is None:svc.loc['kin0','capacity']=387
        else:
            from shapely.geometry import Point
            svc.loc['extra']=['kindergarten','new',145,cand.loc[zone,'geometry'] if zone!=620 else Point(alt.x.iloc[0],alt.y.iloc[0])]
            mat['extra']=plan['opt'+str(zone)] if zone!=620 else alt.set_index('oid').loc[plan.index,'alternative']
    if first is not None:
        assert first!=zone and kind=='kindergarten'
        svc.loc['kin0','geometry']=cand.loc[first,'geometry']
        mat['kin0']=plan['opt'+str(first)]
    mat=mat/75
    assert svc.capacity.sum()==N
    at_home=P.origin.eq('home').to_numpy()
    W=P.weight.to_numpy()
    acc=np.zeros(len(P));need=np.zeros(len(P));kept=[];far=[];unplaced=[]
    for seed in range(30):
        demand=np.zeros(len(P),dtype=int)
        demand[at_home]=assign(W[at_home],base,seed)
        demand[~at_home]=assign(W[~at_home],N-base,seed+100)
        assert demand.sum()==N
        P['demand']=demand
        ans=on.get_service_provision(buildings=P,services=svc,distance_matrix=mat,threshold=T,seed=seed)
        flow=ans.flow.sparse.to_dense().to_numpy()
        inside=np.where(mat.to_numpy()<=T,flow,0)
        assert (flow.sum(axis=0)<=svc.capacity.values).all() and (flow.sum(axis=1)<=demand).all()
        acc+=inside.sum(axis=1)
        need+=demand
        kept.append(int(inside.sum()))
        far.append(int(flow.sum()-inside.sum()))
        unplaced.append(int(N-flow.sum()))
    if zone in (None,62):
        state='E' if zone is None else 'J'
        reference=sample[(sample.stage==state)&(sample.kind==kind)].sort_values('seed')
        np.testing.assert_array_equal(reference[['within','outside','unassigned']],np.array([kept,far,unplaced]).T)
    block=pd.DataFrame(dict(id=P.block,assigned=acc,demand=need)).groupby('id').sum()
    # Сохраняем те же назначения для каждой группы. Доли считаются от суммарного спроса группы.
    masks={'old':at_home,'added':~at_home,'east':(~at_home)&plan.src_id.between(35,39).to_numpy()}
    for k in cand.index:
        masks[str(k)]=(~at_home)&(plan.src_id.to_numpy()==k)
    groups={}
    for k,q in masks.items():
        assert need[q].sum()>0
        groups[k]=dict(pop=float(W[q].sum()),demand=float(need[q].sum()/30),within=float(acc[q].sum()/30),
                       provision=float(100*acc[q].sum()/need[q].sum()),coverage=float(100*W[q&(mat.min(axis=1).to_numpy()<=T)].sum()/W[q].sum()))
    assert abs(groups['east']['pop']-618)<1e-5
    assert abs(sum(groups[k]['within'] for k in ['old','added'])-np.mean(kept))<1e-6
    return dict(zone=zone,first=first,kind=kind,groups=groups,covered=float(W[mat.min(axis=1)<=T].sum()),within=np.mean(kept),
                outside=np.mean(far),unassigned=np.mean(unplaced),provision=np.mean(kept)*100/N,
                runs=kept,blocks=json.loads((block.assigned/block.demand*100).to_json()))
# Расстояние по прямой от тех же точек, которые использованы в расчёте исходного Джини.
def stats(dist, w):
    seq=np.argsort(dist)
    x,w=dist[seq],w[seq]
    w=w/w.sum()
    mean=np.dot(x,w)
    g=np.dot(x*w,2*w.cumsum()-w-1)/mean
    return dict(mean=float(mean),gini=float(g))
with zipfile.ZipFile(archive) as source:
    pts=pd.read_csv(io.BytesIO(source.read('access/inputs/Близость/Точки.csv')),sep=';',decimal=',')
    raw=pd.read_csv(io.BytesIO(source.read('access/calc/candidates.csv'))).set_index('zone')
def comparison(x):
    return {key:stats(x[q],pts.weight.to_numpy()[q]) for key,q in [('all',np.ones(len(pts),bool)),('added',pts.origin.eq('zone').to_numpy())]}
assert np.isclose(pts.weight.sum(),18392)
assert np.isclose(comparison(pts.kg_new.to_numpy())['all']['gini'],.4010719506,atol=1e-8)
def distance(zone):
    if zone==620: ax,ay=alt.x.iloc[0],alt.y.iloc[0]
    else: ax,ay=raw.loc[zone,['x','y']]
    return np.hypot(pts.x.to_numpy()-ax,pts.y.to_numpy()-ay)
def attach(row):
    if row['kind']=='school':x=pts.sch_new.to_numpy()
    else:
        x=pts.kg_new.to_numpy() if row['first'] is None else np.minimum(pts.kg_old.to_numpy(),distance(row['first']))
        if row['zone'] is not None:x=np.minimum(x,distance(row['zone']))
    row['direct']=comparison(x)

if '--sample' in sys.argv:
    trial=test('kindergarten',59)
    print(trial['provision'],trial['groups']['east'],trial['groups']['59'])
    sys.exit(0)
if '--pairs' in sys.argv:
    # Исключены две точки за границами зон и две в контурах зданий.
    candidates=[36,38,39,43,59]
    pairs=[test('kindergarten',end,first) for first in candidates for end in candidates if end!=first]
    for q in pairs:attach(q)
    with Path(sys.argv[sys.argv.index('--pairs')+1]).open('x',encoding='utf-8') as f:json.dump(pairs,f,ensure_ascii=False)
    for row in sorted(pairs,key=lambda q:-q['provision'])[:4]:print(row['first'],row['zone'],row['provision'],row['groups']['east']['provision'])
    sys.exit(0)
proposals=[test('school'),test('kindergarten')]+[test('kindergarten',int(k)) for k in cand.index]+[test("kindergarten",620)]
proposals[-1].update(x=alt.x.iloc[0],y=alt.y.iloc[0])
for row in proposals:
    attach(row)
    print(row['kind'],row['zone'],round(row['covered'],2),round(row['within'],2),round(row['provision'],3))
if len(sys.argv)>1:
    with Path(sys.argv[1]).open('x',encoding='utf-8') as f:json.dump(proposals,f,ensure_ascii=False)


