"""Summarise the distributed paired trials using only the Python standard library."""
from pathlib import Path
from statistics import mean, stdev
import csv

base = Path(__file__).resolve().parent / 'examples'
def load(name):
    with (base/(name+'.csv')).open(encoding='utf-8-sig') as file:
        return list(csv.DictReader(file))
def export(name,rows):
    with (base/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as file:
        out=csv.DictWriter(file,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)

conditions = ['locality','taxis','elastic','clec','dp','feedback','entry']
ends={}
summary=[]
for key in conditions:
    rows=load(key)
    assert len(rows)==610
    for name,arm in [('baseline','A'),(key,'B')]:
        records={int(row['seed']):row for row in rows if int(row['time'])==600 and row['arm']==arm}
        assert sorted(records)==list(range(42,47))
        if name in ends:
            for seed in records:
                assert all(v==ends[name][seed][k] for k,v in records[seed].items() if k not in ['key','value'])
        ends[name]=records
    for metric in list(rows[0])[5:]:
        a=[float(row[metric]) for row in ends['baseline'].values()]
        b=[float(row[metric]) for row in ends[key].values()]
        d=[v-u for u,v in zip(a,b)]
        summary.append(dict(key=key,metric=metric,A_mean=mean(a),B_mean=mean(b),B_minus_A=mean(d),
                            paired_SD=stdev(d),paired_min=min(d),paired_max=max(d)))
export('paired_summary',summary)
conditional=load('conditional')
radii=load('null')
rings=load('intervals')
assert len(conditional)==45 and len(radii)==135 and len(rings)==225
out=[]
for name,trials in ends.items():
    for seed,row in trials.items():
        def subset(rows):
            return [r for r in rows if r['key']==name and int(r['seed'])==seed and int(r['time'])==600]
        cond,=subset(conditional)
        null={r['radius']:r for r in subset(radii)}
        assert abs(float(row['sep'])-float(cond['sep']))<1e-8
        record=dict(condition=name,seed=seed,time_s=600,nB=cond['nB'],nT=cond['nT'],
                    same_pct=row['same'],expected_pct=row['expected'],sep45_pp=row['sep'],
                    sep45_vs_baseline_pp=float(row['sep'])-float(ends['baseline'][seed]['sep']),
                    p45_permutation=null['45']['p'],sep45_stratified_pp=cond['sep_cond'],
                    p45_stratified=cond['p'],sep30_pp=null['30']['sep'],sep75_pp=null['75']['sep'])
        for kind,pairs in [('b','bb'),('t','tt')]:
            total=int(cond['nB'])+int(cond['nT'])
            k=int(cond['n'+kind.upper()])
            h=2*int(cond[pairs])
            record[kind+'_neighbor_pp']=100*(h/(h+int(cond['bt']))-(k-1)/(total-1))
        for r in subset(rings):
            record['sep_'+r['lo_um']+'_'+r['hi_um']+'_pp']=r['sep']
        record.update({k:row[k] for k in list(row)[8:]})
        out.append(record)
    subset_out=out[-5:]
    print(name, ' '.join(f'{k}={mean(float(r[k]) for r in subset_out):.4f}' for k in ['sep45_pp','sep45_stratified_pp','sep_75_150_pp','vol','stress','entry','exit']))
export('endpoints',out)
print('Baseline mean by distance in percentage points')
print({k:round(mean(float(r[k]) for r in out[:5]),4) for k in out[0] if k.startswith('sep')})
print('B minus A, mean and sample standard deviation')
for r in summary:
    if r['metric']=='sep':
        print(r['key'],*(round(r[k],4) for k in ['B_minus_A','paired_SD','paired_min','paired_max']))
