from pathlib import Path
import sys,subprocess,tempfile,shutil
base=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as d:
 for f in next(base.parent.glob("02_*")).glob("*_GSE132465*.gz"):
  shutil.copyfile(f,Path(d)/f.name[3:])
 subprocess.run([sys.executable,str(base/"extract.py"),d,str(base/"source")],check=True)
