"""
Run all three steps for one nebula, then open the 3D view.

  C:\\apps\\nebula\\.venv\\Scripts\\python.exe C:\\apps\\nebula\\run_all.py orion_a
"""

import subprocess
import sys
import webbrowser
from pathlib import Path

from common import ROOT, nebula_name_from_args

name = nebula_name_from_args()
for step in ("step1_download.py", "step2_find_dimming.py", "step3_build_viewer.py"):
    print(f"\n=== {step} ===", flush=True)
    subprocess.run([sys.executable, str(ROOT / step), name], check=True, cwd=ROOT)

page = ROOT / "viewer" / f"{name}.html"
if "--no-open" not in sys.argv:
    webbrowser.open(page.as_uri())
print(f"\n3D view: {page}")
