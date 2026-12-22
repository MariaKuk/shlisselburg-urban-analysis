"""Укрупнённые оценки. Инженерные параметры подключения задаются вне модели."""
from dataclasses import dataclass,asdict
from pathlib import Path
import math,json
import geopandas as gpd
import numpy as np
import pandas as pd
import shapely as sh
from shapely.geometry import LineString,Point
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra


@dataclass(frozen=True)
class Scenario:
    step: int=20
    road_m: float=18
    offroad: float=2.2
    bridge: float=5
    west: int=387800
    east: int=393550
    south: int=6643400
    north: int=6647200
    epsg: int=32636
    def __post_init__(self):
        if not (5<=self.step<=60 and self.road_m>0 and self.bridge>=1 and self.offroad>=1
                and self.east>self.west and self.north>self.south):
            raise ValueError('Некорректные параметры сетки')

def linear_cost(metres,thousand_per_km,factor):
    """Рубли без НДС. Численно тыс. руб./км совпадает с руб./м."""
    if any(not math.isfinite(x) or x<0 for x in [metres,thousand_per_km,factor]):
        raise ValueError('Проверьте длину и расценку')
    return metres*thousand_per_km*factor

def balance(available,required):
    """Мощности в одних единицах, в одной зоне и одном расчётном режиме."""
    if any(x is not None and (x<0 or not math.isfinite(x)) for x in [available,required]):
        raise ValueError('Проверьте мощности')
    if available is None or required is None:return dict(reserve=None,coverage_pct=None)
    return dict(reserve=available-required,coverage_pct=100*available/required if required else None)

def demand(n,area,ihs=.5,litres=165,school=0,garden=0):
    """Число жителей, площадь жилья в м², доля ИЖС, расход, места в учреждениях."""
    if not 0<=ihs<=1 or any(x<0 or not math.isfinite(x) for x in [n,area,litres,school,garden]):
        raise ValueError('Проверьте параметры спроса')
    q=n*litres/1000
    return dict(water_m3d=q,sewer_m3d=q,power_min_mw=n*.8*1700/5200000,
                power_max_mw=n*.8*2100/5300000,
                heat_gcalh=area*(1-ihs)*44/1163000+(school*15765/600*.359*43+garden*5140/240*.448*45)*3.6/1e6,
                ihs_low_gcalh=area*ihs*54/1163000,ihs_high_gcalh=area*ihs*66/1163000)

def read(root,name,c):
    a=gpd.read_file(root/(name+'.geojson')).to_crs(c.epsg)
    if a.crs.axis_info[0].unit_name!='metre' or a.empty or a.geometry.isna().any() or a.is_empty.any():
        raise ValueError('Нужны геометрии и метрическая проекция: '+name)
    if not a.is_valid.all():raise ValueError('Ошибки геометрии: '+name)
    return a

class Grid:
    """Сетка с 8 соседями. Стоимость прохода задаёт выбор пути, длина всегда геометрическая."""
    def __init__(self,c,roads,water,buildings):
        self.c=c
        X,Y=np.meshgrid(np.arange(c.west,c.east,c.step),np.arange(c.south,c.north,c.step))
        self.xy=np.c_[X.ravel(),Y.ravel()]
        nd=np.arange(len(self.xy)).reshape(X.shape)
        pairs=[(nd[:,1:],nd[:,:-1]),(nd[1:],nd[:-1]),(nd[1:,1:],nd[:-1,:-1]),(nd[1:,:-1],nd[:-1,1:])]
        a,b=[np.concatenate([pair[j].ravel() for pair in pairs]) for j in (0,1)]
        edges=sh.linestrings(np.stack([self.xy[a],self.xy[b]],axis=1))
        def hits(layer):
            return sh.STRtree(layer).query(edges,predicate='intersects')[0]
        self.barrier=water.geometry.union_all() if hasattr(water.geometry,'union_all') else water.geometry.unary_union
        sh.prepare(self.barrier)
        wet=np.zeros(len(edges),bool);wet[hits(water.geometry)]=True
        ok=np.ones(len(edges),bool);ok[hits(buildings.geometry)]=False
        tree=sh.STRtree(roads.geometry)
        idx,d=tree.query_nearest(sh.points((self.xy[a]+self.xy[b])/2),return_distance=True,all_matches=False)
        near=np.zeros(len(a),bool);near[idx[0]]=d<c.road_m
        # Разрешаем пересечение воды лишь в полосе у нанесённой дороги.
        ok&=~wet|near
        cost=sh.length(edges)*np.where(near,1,c.offroad)*np.where(wet,c.bridge,1)
        self.graph=coo_matrix((cost[ok],(a[ok],b[ok])),shape=(nd.size,nd.size)).tocsr()
        self.graph=self.graph+self.graph.T
        self.open=np.flatnonzero(self.graph.getnnz(axis=1)>0)
        self.open=self.open[~sh.contains_xy(self.barrier,*self.xy[self.open].T)]
        self.points=sh.points(self.xy[self.open])
        self.obstacles=sh.STRtree(buildings.geometry)

    def plan(self,src,zones):
        # Источники соединяем короткой перемычкой с ближайшими допустимыми узлами.
        targets=sh.get_parts(src)
        st=sh.STRtree(targets)
        idx,d=st.query_nearest(self.points,max_distance=self.c.step*1.1,return_distance=True,all_matches=False)
        if not len(d):raise ValueError('Расширьте охват сетки')
        nearest=sh.shortest_line(self.points[idx[0]],targets[idx[1]])
        ok=~sh.intersects(self.barrier,nearest)
        ok[self.obstacles.query(nearest,predicate='intersects')[0]]=False
        starts=self.open[idx[0][ok]]
        if not len(starts):raise ValueError('Нет доступных точек сети')
        virtual=len(self.xy)
        graph=self.graph.tocoo()
        graph=coo_matrix((np.r_[graph.data,d[ok]+1e-6],(np.r_[graph.row,np.full(len(starts),virtual)],np.r_[graph.col,starts])),shape=(virtual+1,virtual+1)).tocsr()
        dist,prev=dijkstra(graph,directed=True,indices=virtual,return_predecessors=True)
        tails=dict(zip(starts,nearest[ok]))
        for z in zones.itertuples():
            area=z.geometry
            candidates=self.open[sh.contains_xy(area,*self.xy[self.open].T)]
            candidates=candidates[np.isfinite(dist[candidates])]
            if not len(candidates):raise ValueError(f'Нет входа на участок {z.src_id}. Уменьшите шаг.')
            center=area.centroid if area.contains(area.centroid) else area.representative_point()
            v=candidates[np.argmin(np.linalg.norm(self.xy[candidates]-[center.x,center.y],axis=1))]
            path=[self.xy[v]]
            while prev[v]!=virtual:
                v=prev[v];path.append(self.xy[v])
            path.append(tails[v].coords[-1])
            yield z,LineString(path),area.distance(src)

def calculate(folder,out,scenario=Scenario()):
    """Загрузить GeoJSON, построить маршруты, сохранить результаты. Вернуть словарь сводки."""
    root=Path(folder); out=Path(out);out.mkdir(exist_ok=True,parents=True)
    z,ln,pt,roads,water,bld=[read(root,n,scenario) for n in ('zones','lines','nodes','roads','water','building')]
    if z.src_id.isna().any() or not z.src_id.is_unique: raise ValueError('Требуются уникальные номера участков')
    if (z.base_add<0).any() or z.base_add.isna().any(): raise ValueError('Проверьте число жителей')
    if z.area.sum()-z.geometry.unary_union.area>1:raise ValueError('Наложение кварталов')
    config=json.loads((root/'rates.json').read_text())
    params=json.loads((root/'settings.json').read_text())
    grid=Grid(scenario,roads,water,bld)
    summary=dict(grid=asdict(scenario),zones=len(z),added=int(z.base_add.sum()),systems={})
    union=z.geometry.unary_union
    routes=[];trunks=[]
    for sys,r in config.items():
        subset=pt if sys=='power' else ln
        source=subset.loc[(subset.system==sys)&(subset.status==('substation' if sys=='power' else 'mapped'))]
        if source.empty:raise ValueError('Нет опоры для '+sys)
        src=source.geometry.unary_union
        if sys=='power' and src.geom_type=='Point':
            for geom in bld.geometry[bld.intersects(src)]:
                edge=sh.shortest_line(src,geom.buffer(.25).boundary)
                summary['power_adjust_m']=edge.length
                src=Point(edge.coords[-1])
        def price(m):return linear_cost(m,r['thousand_per_km'],r['factor'])
        group=[]
        for row,line,straight in grid.plan(src,z):
            group.append(line)
            routes.append(dict(zone=int(row.src_id),system=sys,straight_m=straight,
              approx=bool(straight<=params['rmse'][sys]),length_m=line.length,
              solo_rub=price(line.length),cross_m=line.intersection(grid.barrier).length,
              geometry=line))
        merge=sh.union_all(group)
        trunks.append(dict(system=sys,geometry=merge))
        m=merge.length
        summary['systems'][sys]=dict(length_m=m,solo_m=sum(v.length for v in group),
          outside_m=merge.difference(union).length,cross_m=merge.intersection(grid.barrier).length,
          rub=price(m),base_rub_m=price(1))
    summary['total_rub']=sum(d['rub'] for d in summary['systems'].values())
    summary['total_m']=sum(d['length_m'] for d in summary['systems'].values())
    summary['needs']=demand(float(z.base_add.sum()),float(z.base_housing_m2.sum()),
                           school=params['school'],garden=params['garden'])
    summary['city_heat']=balance(**params['city_heat'])
    for name,rows in [('routes',routes),('trunks',trunks),('demand',[dict(zone=int(r.src_id),added=int(r.base_add),geometry=r.geometry,
            **demand(r.base_add,r.base_housing_m2)) for r in z.itertuples()])]:
        frame=gpd.GeoDataFrame(rows,crs=scenario.epsg)
        frame.to_crs(4326).to_file(out/(name+'.geojson'),driver='GeoJSON')
        if name!='trunks':frame.drop(columns='geometry').to_csv(out/(name+'.csv'),sep=';',decimal=',',index=False,encoding='utf-8-sig')
    (out/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False))
    return summary
