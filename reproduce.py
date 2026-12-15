"""Run development calculations only, without any hardware or blind data."""
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent / "scripts"
if __name__ == "__main__":
    for name in ("five_point", "phase00", "four_point", "finite_field",
                 "magnetization", "reference", "swap", "verify", "simulate"):
        print(f"\n--- {name} ---", flush=True)
        with tempfile.TemporaryDirectory() as work:
            subprocess.run([sys.executable, str(SCRIPTS / f"{name}.py")],
                           cwd=work, check=True)
