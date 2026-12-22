from pathlib import Path
import runpy
runpy.run_path(str(Path(__file__).with_name('write_river_results_compact.py')), run_name='__main__')
