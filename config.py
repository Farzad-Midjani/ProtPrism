"""Shared paths, model metadata, and amino-acid constants."""
import json
import os
from pathlib import Path

BASE = Path(__file__).resolve().parent
CAT = json.loads((BASE / "catalog.json").read_text("utf-8"))
ATLAS_HOME = Path(os.environ.get("PROTPRISM_HOME") or os.environ.get("ATLAS_HOME") or Path.home() / "ProtPrism").expanduser().resolve()
CACHE = ATLAS_HOME / "hub"
PDB_CACHE = ATLAS_HOME / "pdb"
AA = "ACDEFGHIKLMNPQRSTVWYX"
CANON = "ACDEFGHIKLMNPQRSTVWY"
DEMO_SEQUENCE = "NLYIQWLKDGGPSSGRPPPS"
AA3_TO_1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M",
}
KD_HYDRO = {
    "A": 1.8, "C": 2.5, "D": -3.5, "E": -3.5, "F": 2.8, "G": -0.4, "H": -3.2,
    "I": 4.5, "K": -3.9, "L": 3.8, "M": 1.9, "N": -3.5, "P": -1.6, "Q": -3.5,
    "R": -4.5, "S": -0.8, "T": -0.7, "V": 4.2, "W": -0.9, "Y": -1.3, "X": 0.0,
}
BIO_CLASS_NAMES = ["Hydrophobic", "Aromatic", "Positive", "Negative", "Polar", "Special"]
BIO_CLASS_MAP = {
    "A": 0, "V": 0, "I": 0, "L": 0, "M": 0, "F": 1, "W": 1, "Y": 1,
    "K": 2, "R": 2, "H": 2, "D": 3, "E": 3, "S": 4, "T": 4, "N": 4,
    "Q": 4, "C": 4, "G": 5, "P": 5, "X": 5,
}
KNOWN_RCSB = {
    "KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL": ("1DPX", "A", "X-ray diffraction"),
    "VLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASEDLKKHGVTVLTALGAILKKKGHHEAELKPLAQSHATKHKIPIKYLEFISEAIIHVLHSRHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG": ("1MBN", "A", "X-ray diffraction"),
    "MNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNCNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRCALINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPNRAKRVITTFRTGTWDAYKNL": ("2LZM", "A", "X-ray diffraction"),
    "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYK": ("1GFL", "A", "X-ray diffraction"),
}

def is_causal(c):
    return bool(c.get("causal")) or c["kind"] in ("gpt", "mixtral", "progen", "rita")

def supports_lm(c):
    return c["kind"] in ("esm", "gpt", "mixtral", "progen", "rita")

def is_moe(c):
    return c["kind"] == "mixtral" or bool(c.get("experts"))
