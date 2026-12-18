"""Funnel of the errata-newstars search: three ZTF fields, then follow-up verdicts.
Reads results/differential_*/stages.json and results/verdicts.json from the errata-newstars repo."""
import json, sys, collections, pathlib
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else '../..') / 'results'
FIELDS = [('differential_100_+20_3am', 'Gemini 100,+20 (3\u2032)'),
          ('differential_150_+60_10am', 'Ursa Major 150,+60 (10\u2032)'),
          ('differential_291_+45_2.14286am', 'Kepler 291,+45 (2.1\u2032)')]
rows = []
for d, name in FIELDS:
    s = json.load(open(R / d / 'stages.json'))
    o = s.get('outcomes', {}); c = s.get('catalogue', {})
    r = dict(field=name, objects=s['objects'], searched=s['searched'], significant=s['significant'],
             passed=o.get('passed', 0), known=c.get('known', 0), uncatalogued=c.get('candidate', 0),
             vsx_periodic=s['periodic_vsx'], vsx_recovered=s['recovered_vsx'], rejects={k: v for k, v in o.items() if k != 'passed'})
    rows.append(r); print(json.dumps(r, ensure_ascii=False))
tot = {k: sum(r[k] for r in rows) for k in ('objects', 'searched', 'significant', 'passed', 'known', 'uncatalogued', 'vsx_periodic', 'vsx_recovered')}
print('TOTAL', json.dumps(tot))
rej = collections.Counter()
for r in rows: rej.update(r['rejects'])
print('REJECTS', dict(rej.most_common()))
v = json.load(open(R / 'verdicts.json'))
groups = collections.Counter()
for k, x in v.items():
    t = x['verdict']
    g = ('Kepler photometry: flat' if 'Kepler' in t else 'same signal in field stars' if 'field stars' in t else
         'one band only' if 'zr-only' in t else 'a few outlier points' if '5 bright' in t else
         'already in SCoPe' if 'SCoPe' in t else 'unconfirmed' if 'unconfirmed' in t else t)
    groups[g] += 1
print('VERDICTS', len(v), dict(groups))
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 6.3), gridspec_kw=dict(width_ratios=[1.5, 1]))
stages = ['searched', 'significant', 'passed', 'uncatalogued']
labels = ['light curves\nsearched', 'significant\nperiod', 'passed all\nphotometry checks', 'no catalogue\nentry']
vals = [tot[k] for k in stages]
a.bar(labels, vals, color='#3b6ea5'); a.set_yscale('log')
for i, x in enumerate(vals): a.text(i, x * 1.15, str(x), ha='center', fontsize=12)
a.set_title('Blind screen, three ZTF fields, current pipeline', loc='left'); a.set_ylabel('count (log scale)')
a.spines[['top', 'right']].set_visible(False)
items = groups.most_common()
b.barh([g for g, _ in items][::-1], [n for _, n in items][::-1], color=['#9aa5b1' if g not in ('unconfirmed', 'already in SCoPe') else '#c98a2b' for g, _ in items][::-1])
for i, (g, n) in enumerate(items[::-1]): b.text(n + 0.1, i, str(n), va='center', fontsize=12)
b.set_title(f'Follow-up of {len(v)} survivors (all runs)', loc='left'); b.set_xlabel('stars')
b.spines[['top', 'right']].set_visible(False)
fig.suptitle('Searching ZTF for uncatalogued variable stars: 0 confirmed', x=0.01, ha='left', fontsize=15, weight='bold')
fig.tight_layout(); fig.savefig('ztf-new-variable-star-funnel.png', dpi=100)
