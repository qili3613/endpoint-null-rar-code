import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
scripts = sorted((ROOT / "scripts").glob("[0-9][0-9]_*.py"))
start = time.time()
for s in scripts:
    t0 = time.time()
    subprocess.run([sys.executable, str(s)], check=True, cwd=ROOT)
    print(f"{s.name} finished in {time.time() - t0:.0f} s", flush=True)
subprocess.run([sys.executable, str(ROOT / "tests" / "check_reported_values.py")], check=True, cwd=ROOT)
print(f"All done in {time.time() - start:.0f} s")
