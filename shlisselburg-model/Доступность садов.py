"""Семиминутная доступность детских садов в Шлиссельбурге.
Python 3.12, ortools==9.15.6755. Запуск из любой папки, без сети.
Вывод в консоль. Параметр --json выводит те же показатели как JSON.
"""
from pathlib import Path
import csv, hashlib, io, json, sys, zipfile, itertools, math
from collections import defaultdict
import ortools
from ortools.sat.python import cp_model

archive = Path(__file__).resolve().parent / 'Рабочие' / 'model-and-gis.zip'
assert hashlib.sha256(archive.read_bytes()).hexdigest() == '516170efa40c287958d5d670c2deee39ad0414ef8b5a687e0124be4a35834367'
assert ortools.__version__ == '9.15.6755'
with zipfile.ZipFile(archive) as z:
    def rows(name):
        return list(csv.DictReader(io.StringIO(z.read('access/calc/' + name + '.csv').decode('utf-8-sig'))))
    old = [r for r in rows('base') if r['origin']=='home']
    plan = rows('plan')
    options = tuple(int(r['zone']) for r in rows('candidates'))
    rate, minutes, _, _ = json.loads(z.read('access/calc/parameters.json'))['kindergarten']
assert len(old)==943 and len(plan)==3459 and len(options)==9 and minutes==7
existing = tuple('kib'+str(i) for i in range(4))
zones = tuple(range(35,40))
masses = [18392,618,350,21,197,34,16]
scale = 10**6

def reachable(r, field, limit):
    v = float(r[field] or 'inf')
    assert not v < 0
    return v <= limit

def run(speed):
    limit = minutes * speed * 1000 / 60
    initial = sum(float(r['weight']) for r in old if any(reachable(r,f,limit) for f in existing))
    assert sum(float(r['weight']) for r in old)==13850
    # Биты 0..8 задают возможные входы. Бит 9 обозначает доступность хотя бы одного из пяти закреплённых садов.
    baseline = 1 << len(options)
    groups = [defaultdict(float) for _ in masses]
    for r in plan:
        mask = sum(1<<i for i,k in enumerate(options) if reachable(r,'opt'+str(k),limit))
        if any(reachable(r,f,limit) for f in existing+('kin0',)):
            mask |= baseline
        w = float(r['weight'])
        groups[0][mask] += w
        zone = int(r['src_id'])
        if r['origin']=='zone' and zone in zones:
            groups[1][mask] += w
            groups[2+zones.index(zone)][mask] += w
    assert all(abs(sum(g.values())-n)<1e-6 for g,n in zip(groups,masses))
    # Независимый контроль на неокруглённых весах по всем комбинациям.
    def ratings(choice):
        bits = baseline | sum(1<<options.index(k) for k in choice)
        return [100*math.fsum(w for mask,w in g.items() if mask & bits)/n for g,n in zip(groups,masses)]
    scores = {q:ratings(q) for size in range(10) for q in itertools.combinations(options,size)}
    target = initial*100/13850
    def solve(indices,excluded=(),count=None,goal=0):
        m = cp_model.CpModel()
        x = [m.new_bool_var('open'+str(k)) for k in options]
        for k in excluded:
            m.add(x[options.index(k)]==0)
        cov = {}
        for mask in set().union(*(set(g) for g in groups)):
            if mask & baseline or mask==0:
                cov[mask] = int(bool(mask))
            else:
                y = m.new_bool_var('covered'+str(mask))
                m.add_max_equality(y,[v for j,v in enumerate(x) if (1<<j)&mask])
                cov[mask] = y
        people = [sum(round(w*scale)*cov[b] for b,w in g.items()) for g in groups]
        for g in indices:
            m.add(13850*people[g]>=int(initial)*masses[g]*scale)
        if count is not None:
            m.add(sum(x)==count)
        # Сначала минимум входов, при равном числе максимум охваченных.
        m.maximize(people[goal] - sum(x)*(masses[goal]+1)*scale)
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers=1
        status = solver.solve(m)
        valid = [q for q,v in scores.items() if not set(excluded).intersection(q)
                 and (count is None or len(q)==count) and all(v[g]>=target for g in indices)]
        if not valid:
            assert status==cp_model.INFEASIBLE
            return None
        assert status==cp_model.OPTIMAL
        choice = tuple(k for k,v in zip(options,x) if solver.value(v))
        best = min(valid,key=lambda q:(len(q),-scores[q][goal]))
        assert choice in valid and len(choice)==len(best) and abs(scores[choice][goal]-scores[best][goal])<1e-9
        return [choice,scores[choice],sum(len(q)==len(best) for q in valid)]
    each = (0,2,3,4,5,6)
    return dict(speed=speed, initial=target, base=scores[()], J=scores[(62,)],
                city=solve((0,)),east=solve((1,),goal=1),both=solve((0,1)),each=solve(each),
                east1=solve((),count=1,goal=1),east2=solve((),count=2,goal=1),east3=solve((),count=3,goal=1),
                clean=solve(each,(35,37,62,63)),all=scores[options],safe=scores[(36,38,39,43,59)])

if __name__=='__main__':
    report = [run(s) for s in (4,4.5,5)]
    if '--json' in sys.argv:
        print(json.dumps(report,ensure_ascii=False))
    else:
        print('Доли в процентах. Город, восток, зоны 35, 36, 37, 38, 39.')
        for record in report:
            print('\nСкорость, км/ч',record['speed'],'Цель, %',round(record['initial'],3))
            for k,label in zip(('base','J','city','east','both','each','east1','east2','east3','clean','all','safe'),
                ('Сад проекта','Вариант J','Город','Восток','Город и восток','Город и каждая зона',
                 'Восток, 1 вход','Восток, 2 входа','Восток, 3 входа','Цель без спорных точек','Все точки','Все бесспорные по двум фильтрам')):
                x=record[k]
                if x is None:
                    print(label,'недостижимо')
                else:
                    print(label, x[0] if len(x)==3 else '', [round(v,2) for v in (x[1] if len(x)==3 else x)])

