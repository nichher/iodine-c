import os, sys, unittest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common
pat = sys.argv[1] if len(sys.argv) > 1 else 'test_*.py'
r = unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.discover(os.path.dirname(os.path.abspath(__file__)), pat))
sys.exit(not r.wasSuccessful())
