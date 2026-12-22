"""What the default choice of exposures keeps and leaves out, from archive listings only (no spectrum, no velocity).
Per star: exposures in the supported set-up within 108 arcsec (frozen rules) and after the default rule; the target names that are not plain known
names; and the same with only the HD number known and with no known name at all. With rv.tsv of Teklu et al. 2025 also: under which star
the catalogue lists the exposures that were kept and left out.
Usage: selection_check.py CACHE_FOLDER RV.TSV STAR.json [STAR.json ...]     (CACHE_FOLDER holds frames_<STAR>.json, written by iodine-c find)"""
import collections, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import archive
cache, tsv, files = sys.argv[1], sys.argv[2], sys.argv[3:]; cat = {}
for l in open(tsv, encoding='utf-8', errors='replace'):
    c = [x.strip() for x in l.split('\t')]
    if len(c) > 12 and c[0].startswith('HD'): cat[c[-1].replace('.fits', '')] = c[0]
S = [s for f in files for s in (lambda j: j if isinstance(j, list) else [j])(json.load(open(f)))]; n = lambda L, k: sum(map(len, L[k].values())); ids = lambda L: {r['koaid'] for k in ('iodine', 'template') for v in L[k].values() for r in v}; tot = [0, 0]
for s in sorted(S, key=lambda s: archive.key(s['name'])):
    path = os.path.join(cache, f"frames_{archive.key(s['name'])}.json")
    if not os.path.exists(path): print(f"{s['name']}: no listing in the cache"); continue
    old = archive.find(s, cache, max_age_days=None); new = archive.find(s, cache, max_age_days=None, within=60, names=True); a, b = ids(old), ids(new); tot[0] += len(a); tot[1] += len(b)
    print(f"{s['name']}: iodine {n(old, 'iodine')} -> {n(new, 'iodine')}, without iodine {n(old, 'template')} -> {n(new, 'template')}, nights {len(old['iodine'])} -> {len(new['iodine'])}")
    for k, j in new['names'].items():
        if j['verdict'] != 'same': print(f"    name {k}: {j['n']} exposures, median {j['median_arcsec']} arcsec: {j['verdict']}")
    for what, k in (('kept', b), ('left out', a - b)): print(f"    {what} {len(k)}; in the catalogue under: " + (', '.join(f'{x} {m}' for x, m in collections.Counter(cat[i] for i in k if i in cat).most_common()) or 'none'))
    for what, t in (('only the HD number known', dict(s, aliases=[])), ('no known name', dict(s, name='my star', aliases=[]))):
        rows = archive.cached(path, None); old_cached = archive.cached; archive.cached = lambda *q: rows; x = ids(archive.find(t, cache, within=60, names=True)); archive.cached = old_cached
        print(f"    {what}: " + ('the same exposures' if x == b else f'DIFFERENT: {len(x)} exposures'))
print(f'all: {tot[0]} exposures -> {tot[1]}')
