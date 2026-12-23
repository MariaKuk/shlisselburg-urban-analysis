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
assert (len(z),len(b),len(s))==(9,275,2)
assert len(s)==2
garden,=[q for q in s if q["properties"]["name"]=="Детский сад"]
assert garden["properties"]["block_id"]=="B108"
assert garden["geometry"]["coordinates"]==[31.03950073391254,59.92626056172475]
for scenario in data["01_scenarios"]["records"]:
    tag=scenario["case_id"].split("_")[0]
    assert scenario["kg1_new"]==garden["properties"][scenario["case_id"]+"_seats"]
    assert abs(scenario["education_rub"]-scenario["school_rub"]-scenario["kg1_rub"])<0.01
    if tag=="base":assert (scenario["kg1_new"],scenario["gap_kg"])==(242,145)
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
school,=[q for q in s if q["properties"]["name"]=="Школа"]
assert school["properties"]["block_id"]=="B212"
assert school["properties"]["base_full_seats"]==591
assert len(data["01_scenarios"]["records"])==6
assert abs(read("UrbanUtilities/summary.json")["needs"]["heat_gcalh"]-4.07445)<0.00001
with (base/"bus-coverage.csv").open(encoding="utf-8-sig") as src:
    city,=[q for q in list(csv.reader(src,delimiter=";")) if q[0].startswith("№ 575Б и") and q[1:3]==["800","Город"]]
    assert city[-1].replace(",",".")=="90.908"
for filename in ("UrbanUtilities/UrbanUtilities-0.1.0.zip","building-models.zip","atlas/Shlisselburg-Atlas.zip"):
    with zipfile.ZipFile(base/filename) as zf:
        assert zf.testzip() is None
        if filename.startswith("atlas/"):
            assert zf.read("index.html")== (base/"atlas/index.html").read_bytes()
print("OK. Проверены контрольные суммы, шесть сценариев, проектные точки, транспорт, тепло и архивы.")
