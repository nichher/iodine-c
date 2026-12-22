"""Does --science frozen reproduce the held-out run? Exposures chosen for every star, and velocities of the stars named after the options.
Usage: frozen_check.py HELDOUT_FOLDER CACHE_FOLDER [STAR ...]     (HELDOUT_FOLDER: HD*.json, HD*.dates, run/HD*/ of the frozen run; nothing is written there)"""
import glob, json, os, sys, tempfile, warnings
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))); warnings.simplefilter('ignore')
import numpy as np
from iodc import archive, fit, newtemplate, nights, profile, rules, stages
H, C = sys.argv[1:3]; rules.use('frozen'); old = archive.cached; archive.cached = lambda p, fn, m=None: old(p, fn)      # the stored listings, whatever their age
def ids(P, k): return {d: [r['koaid'] for r in v] for d, v in P[k].items()}
for f in sorted(glob.glob(os.path.join(H, 'HD*.json'))):
    k = os.path.basename(f)[:-5]
    with tempfile.TemporaryDirectory() as d: P = stages.find(stages.Star(None, d, C, f, quiet=True), dates=open(os.path.join(H, k + '.dates')).read().split())
    Q = json.load(open(os.path.join(H, 'run', k, 'plan.json'))); print(f'{k}: exposures', 'identical,' if ids(P, 'nights') == ids(Q, 'nights') else 'DIFFERENT,', 'template exposures', 'identical' if ids(P, 'template_nights') == ids(Q, 'template_nights') else 'DIFFERENT')
for k in sys.argv[3:]:
    d = os.path.join(H, 'run', k); O = [nights.load(x)[0] for x in sorted(glob.glob(os.path.join(d, 'nights', '*_0.npz')))]; tem = newtemplate.load(os.path.join(d, 'template.npz'))[0]; n, o = profile.options(profile.choose(k, dict(nights=len(O)))); o.pop('nthreads', None)
    R = fit.chain(O, tem, stages.atlas(C), n, None, lambda m: None, 1, **o)[0]; v = fit.velocities(R, O, tem, json.load(open(os.path.join(H, k + '.json'))), 'v3.0', False); N = stages.read_csv(os.path.join(d, 'night.csv')); ok = v['ok']
    print(f"{k}: same spectra and template, {ok.sum()} nights: largest difference of a velocity {np.abs(v['rv'][ok] - N['rv_ms']).max():.4f} m/s, of an error {np.abs(v['err'][ok] - N['err_ms']).max():.4f} m/s")
