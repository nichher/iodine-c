"""H-alpha and Ca II bands of every exposure in extracted nights, with the published values of the same exposures.
Usage: activity_table.py NIGHTS_DIR rv.tsv out.pkl   (NIGHTS_DIR/<HD number>/*.npz; rv.tsv: VizieR J/A+A/702/A68)"""
import glob, os, pickle, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import activity as AC, archive
pub = {}; rows = []
for l in open(sys.argv[2]):
    c = [x.strip() for x in l.split('\t')]
    if len(c) > 12 and c[0].startswith('HD'): pub[c[-1].replace('.fits', '')] = (float(c[11] or 'nan'), float(c[12] or 'nan'))
for k in sorted(os.listdir(sys.argv[1])):
    s = archive.resolve('HD ' + k)
    for f in sorted(glob.glob(f'{sys.argv[1]}/{k}/*.npz')):
        z = np.load(f)
        for i, id_ in enumerate(z['ids']): q = AC.indices(z['act_flux'][i], z['act_err'][i], z['act_wave'][i], z['act_order'], s['rv0'] - z['act_bvc'][i], z['act_saturated'][i]); rows.append(dict(star=k, night=str(id_)[3:11], koaid=str(id_), S_pub=pub.get(str(id_), (np.nan,) * 2)[0], Ha_pub=pub.get(str(id_), (np.nan,) * 2)[1], **q))
pickle.dump(rows, open(sys.argv[3], 'wb')); print(len(rows), 'exposures')
