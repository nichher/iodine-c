"""Quality flags of frames and nights. No flag uses a velocity: only header entries, positions of Sun and Moon, and the light on the detector."""

from . import rules

LIMITS = dict(snr_low=40, saturated=0.05, partly_saturated=0.002, corr=0.25, shift_scatter=0.5, background=0.03, repaired=2500, sun_alt=-9.0, moon_dist=20.0)
TEXT = {      # flag: (what it means, does the frame get left out)
    'saturated': ('more than 5% of the spectrum is too bright for the detector (not linear)', True),
    'partly_saturated': ('a few pixels were too bright for the detector; they are masked', False),
    'order_match': ('the iodine lines or spectral orders were not recognised', True),
    'lost_order': ('one or more orders of the spectrum were not where they should be and are not used', False),
    'low_snr': ('little light: the photon noise is large', False),
    'wavelength': ('the iodine lines give inconsistent wavelength shifts', False),
    'background': ('the sky or scattered light beside the star is bright compared with the star', False),
    'twilight': ('the Sun was less than 9 degrees below the horizon', False),
    'moon': ('a bright Moon within 20 degrees: reflected sunlight may contaminate the spectrum', False),
    'cosmic_rays': ('unusually many damaged pixels were repaired', False),
    'wrong_target': ('the target name in the header does not fit the star', False),
    'check_target': ('the telescope pointed more than 60 arcsec from the star: this may be another star (use --radius 60 to leave it out)', False),
    'check_time': ('the exposure time in the header is doubtful, so the time and the barycentric correction may be wrong (noticed only: the velocity is as the frozen rules give it)', False),
    'check_orders': ('an order of the spectrum seems out of place (noticed only: the velocity is as the frozen rules give it)', False),
    'check_wavelength': ('the wavelength scale rests on few iodine lines (noticed only: the velocity is as the frozen rules give it)', False),
    'check_pieces': ('the pieces of spectrum contradict each other: do not use this velocity (noticed only: it is as the frozen rules give it)', False),
    'inconsistent': ('the pieces of spectrum contradict each other (another star, or next to no light): no velocity is given', True),
    'few_chunks': ('fewer than half of the pieces of spectrum are usable: no velocity is given', True),
}


def names_agree(target, star):
    """False only when the header names another catalogue star (e.g. HR 1234 for HD 9407). Free-form names are not judged."""
    from .archive import key
    t = key(target); al = {key(a) for a in star.get('aliases', []) + [star['name']]}
    if t in al or 'HD' + t in al or not t: return True
    import re
    return not (re.fullmatch(r'(HD|HR|HIP)?\d+[AB]?', t) and re.sub(r'\D', '', t) not in {re.sub(r'\D', '', a) for a in al}) or not any(re.fullmatch(r'HD\d+', a) for a in al)


def frame(q, star, limits=LIMITS):
    """q: quality numbers of one frame (see nights.py). Returns the list of flags."""
    L = limits; out = []
    if q['saturated'] > L['saturated']: out.append('saturated')
    elif q['saturated'] > L['partly_saturated']: out.append('partly_saturated')
    if q['corr'] < L['corr']: out.append('order_match')
    if q.get('lost_orders'): out.append('check_orders' if rules.frozen() else 'lost_order')
    if (q.get('sep') or 0) > 60: out.append('check_target')
    if rules.frozen() and not abs(q.get('time_doubt', 0.0)) < 5: out.append('check_time')
    if rules.frozen() and q.get('n_segments', 99) < 20: out.append('check_wavelength')
    if q['snr'] < L['snr_low']: out.append('low_snr')
    if q['shift_scatter_px'] > L['shift_scatter']: out.append('wavelength')
    if q['background'] > L['background']: out.append('background')
    if q['sun_alt'] > L['sun_alt']: out.append('twilight')
    if q['moon_dist'] < L['moon_dist'] and q['moon_lit'] > 0.5 and q['moon_alt'] > 0: out.append('moon')
    if q['repaired'] > L['repaired']: out.append('cosmic_rays')
    if not names_agree(q['target'], star): out.append('wrong_target')
    return out


def fatal(flags): return [f for f in flags if TEXT[f][1]]


def explain(flags): return '; '.join(TEXT[f][0] for f in flags)
