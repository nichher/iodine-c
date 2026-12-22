"""Time and peak memory of one frame (basis of iodc/jobs.py: GB_JOB). Usage: memory.py FRAME.fits CACHE"""
import os, resource, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from iodc import hires, stages
A = stages.atlas(sys.argv[2]); t = time.time(); hires.extract(sys.argv[1], None, A); print(f'{time.time() - t:.1f} s, peak {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MB')
