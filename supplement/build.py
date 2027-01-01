"""Build from the directory containing the manuscript and its two vector figures."""
from pathlib import Path
import os,sys
os.chdir(Path(__file__).resolve().parent)
sys.path.insert(0,'tooling')
import typst
try:
    data, warnings=typst.compile_with_warnings("manuscript.typ",pdf_standards=["a-2b"])
except typst.TypstError as e:
    print(e.diagnostic)
    sys.exit(1)
for item in warnings:
    print(item.diagnostic)
Path("Cubic_Word_Spectrum_v2.pdf").write_bytes(data)
print("Built",len(data),"bytes with Typst",typst.__version__)
