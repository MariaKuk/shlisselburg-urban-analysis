"""Операции с произвольными слоями GeoPandas."""
import geopandas as gpd
import shapely as sh
import numpy as np

def nearest(zones,network,*,epsg=32636):
    """Кратчайшие отрезки от полигонов до заданного набора источников. Результат в метрах."""
    if network.empty or zones.empty:raise ValueError('Нет данных')
    a=zones.to_crs(epsg).copy()
    b=network.to_crs(epsg)
    if a.crs.axis_info[0].unit_name!='metre':raise ValueError('Нужна метрическая система')
    for layer in [a,b]:
        if layer.is_empty.any() or not layer.is_valid.all():raise ValueError('Проверьте геометрию')
    ref=sh.union_all(b.geometry.values)
    a['straight_m']=a.distance(ref)
    a.geometry=sh.shortest_line(a.geometry.values,ref)
    return a

def comparison(before,after):
    """Разность потребностей из двух вызовов demand в тех же единицах."""
    if before.keys()!=after.keys():raise ValueError('Состав показателей не совпадает')
    return {k:after[k]-before[k] for k in before}

def plot(zones,networks,paths,ax=None):
    """Быстрый просмотр без подложки, требуется matplotlib."""
    ax=zones.plot(ax=ax,color='#ffdb9a',edgecolor='#a9612e',figsize=(11,6))
    networks.to_crs(zones.crs).plot(ax=ax,color='#253844',linewidth=1.3)
    paths.to_crs(zones.crs).plot(ax=ax,color='#007cac',linewidth=2.2)
    ax.set_axis_off()
    return ax
