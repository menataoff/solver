import sys

from visualiser import Visualiser

vis = Visualiser()
for path in sys.argv[1:] or ["zachet/usual/kaverna.csv"]:
    print(vis.visualise_cavity(path, fps=20 if sys.argv[1:] else 4))
