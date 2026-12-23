"""Влияние признаков квартала и соседей. Запуск рядом с Расчёт.py."""
import importlib.util
from pathlib import Path
import numpy as np
import geopandas as gpd
import pandas as pd
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('land',here/'Расчёт.py')
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
read=lambda k:gpd.read_file(here/'Результаты/Кварталы.gpkg',layer=k).set_index('block_id').sort_index()
base,zoning,interim,plan=map(read,['before','zoning','main','roads'])
def design(f):
    x=f[['geometry',*m.ub.FEATURE_COLUMNS]].copy().reset_index(drop=True)
    return m.ub._new_estimator(x,m.m)._design_matrix(x)[m.m.feature_names_]
def predict(x):return np.expm1(m.m.predict(x))
x0,xz,xi,x1=map(design,[base,zoning,interim,plan])
for x,f in zip([x0,xz,xi,x1],[base,zoning,interim,plan]):
    np.testing.assert_array_equal(predict(x),f.land_value)
    assert f.index.equals(base.index) and f.geometry.equals(base.geometry)
local=[k for k in x0 if not k.startswith(('lag','n_neighbors'))]
assert len(local)==21
# В каждой строке подменяем только признаки самого квартала при фиксированных признаках соседей.
def step(x,y):
    result=x.copy()
    result[local]=y[local]
    return predict(result)
old=predict(x0)
new=predict(x1)
local_first=step(x0,x1)-old
context_first=step(x1,x0)-old
changed=(x0[local]!=x1[local]) & ~(x0[local].isna() & x1[local].isna())
output=pd.DataFrame(dict(before=old,after=new,delta=new-old,housing_step=predict(xi)-predict(xz),roads_step=new-predict(xi),own_first=local_first,neighbors_second=new-old-local_first,neighbors_first=context_first,own_second=new-old-context_first,zone_only=predict(xz)-old,own_zoning_first=step(x0,xz)-old,own_fields_changed=changed.sum(axis=1).to_numpy()),index=base.index)
np.testing.assert_allclose(output.own_first+output.neighbors_second,output.delta)
np.testing.assert_allclose(output.neighbors_first+output.own_second,output.delta)
print(output.loc[['S012','S027','S008','B148']].to_string())
fall=output[output.delta<0]
print(len(fall),len(fall[fall.own_fields_changed==0]),len(fall[fall.own_first<0]),len(fall[fall.own_second<0]),len(fall[fall.zone_only<0]))
if __name__=='__main__':
    import sys
    if '--csv' in sys.argv:
        output.to_csv(here/'Факторы.csv',encoding='utf-8-sig',decimal=',',sep=';',mode='x')

