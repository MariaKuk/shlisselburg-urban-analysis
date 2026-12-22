"""Проверка комплекта без сетевых обращений. Запуск python3 verify.py."""
from pathlib import Path
import csv, hashlib, io, json, zipfile
base=Path(__file__).resolve().parent
def read(n):
    return json.loads((base/n).read_text(encoding="utf-8"))
for name,expected in read("sha256.json").items():
    assert hashlib.sha256((base/name).read_bytes()).hexdigest()==expected,name
data=read("shlisselburg.json")
for key,section in data.items():
    assert section==read(key+".json"),key
z=read("zones.geojson")["features"]
b=read("blocks.geojson")["features"]
s=read("education_sites.geojson")["features"]
assert (len(z),len(b),len(s))==(9,275,3)
for scenario in data["01_scenarios"]["records"]:
    tag=scenario["case_id"].split("_")[0]
    for features in [z,b]:
        assert sum(f["properties"][tag+"_add"] for f in features)==scenario["added"]
        assert abs(sum(f["properties"][tag+"_housing_rub"] for f in features)-scenario["housing_50_50_rub"])<0.01
    assert abs(sum(f["properties"][scenario["case_id"]+"_rub"] for f in s)-scenario["education_rub"])<0.01
with zipfile.ZipFile(base/"model-and-gis.zip") as archive:
    assert archive.testzip() is None
    points=csv.DictReader(io.StringIO(archive.read("transport/bus/Пути к остановкам.csv").decode("utf-8-sig")))
    assert round(sum(float(q["weight"]) for q in points if float(q["min_B"] or "inf")<=500))==2026
    for name,value in json.loads(archive.read("economy/validation.json"))["checksums"].items():
        assert hashlib.sha256(archive.read("economy/"+name)).hexdigest()==value,name
print("OK. Проверены контрольные суммы, JSON, 6 сценариев, GeoJSON, архив и доступность остановок.")
