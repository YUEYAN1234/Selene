from pathlib import Path
import os

class DataCorruptedError(Exception):
    """Stored record exists but cannot be parsed safely (e.g. non-finite values)."""


PLATFORM_ROOT = Path(os.environ.get("SELENE_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = Path(os.environ.get("SELENE_DATA_DIR", str(PLATFORM_ROOT / "data")))
JOBS_DIR = DATA_DIR / "jobs"
UPLOADS_DIR = DATA_DIR / "uploads"
TOOLS_DIR = PLATFORM_ROOT / "tools"
VINA_BIN = TOOLS_DIR / "vina"
FRONTEND_DIR = PLATFORM_ROOT / "frontend"
RF4_ROOT = Path(os.environ.get("RF4_ROOT", str(Path.home() / "RF4_newdesign")))
RFD4_REPO = RF4_ROOT / "vendor" / "RFD4-Proteina"
RFD4_PY = RFD4_REPO / ".venv" / "bin" / "python"
RFD4_GENERATE = RFD4_REPO / ".venv" / "bin" / "rfd4-generate"
RFD4_EVALUATE = RFD4_REPO / ".venv" / "bin" / "rfd4-evaluate"
RF4_ENV = RF4_ROOT / "scripts" / "rfd4_env.sh"

MAX_UPLOAD_BYTES = int(os.environ.get("SELENE_MAX_UPLOAD_BYTES", 50 * 1024 * 1024))
MAX_SMILES_CHARS = int(os.environ.get("SELENE_MAX_SMILES_CHARS", 10000))
MAX_QUEUE_DEPTH = int(os.environ.get("SELENE_MAX_QUEUE", 20))

for d in (DATA_DIR, JOBS_DIR, UPLOADS_DIR):
    d.mkdir(parents=True, exist_ok=True)

STD_AA = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
    "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL",
}
DNA_RES = {"DA","DC","DG","DT","DU","DI"}
RNA_RES = {"A","C","G","U","I"}
AA3TO1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
    "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
    "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V",
}
