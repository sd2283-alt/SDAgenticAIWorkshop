"""Record the software environment (Python equivalent of R's sessionInfo()) to results/sessionInfo.txt.

Run: python scripts/90_session_info.py
"""
import platform
import sys
from importlib.metadata import PackageNotFoundError, distributions, version
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KEY = ["scanpy", "squidpy", "anndata", "numpy", "pandas", "scipy", "statsmodels", "matplotlib",
       "scikit-learn", "h5py", "rdata", "weasyprint", "markdown", "jinja2", "pypdf", "nbconvert",
       "nbclient", "ipykernel", "gdown"]

lines = [f"Python {sys.version.split()[0]} ({platform.python_implementation()})",
         f"Platform: {platform.platform()}",
         f"Machine: {platform.machine()}, CPUs: {__import__('os').cpu_count()}",
         "", "Key packages:"]
for k in KEY:
    try:
        lines.append(f"  {k}=={version(k)}")
    except PackageNotFoundError:
        lines.append(f"  {k}: not installed")
lines += ["", "All installed distributions:"]
lines += sorted(f"  {d.metadata['Name']}=={d.version}" for d in distributions() if d.metadata["Name"])
(ROOT / "results" / "sessionInfo.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines[:5 + len(KEY)]))
