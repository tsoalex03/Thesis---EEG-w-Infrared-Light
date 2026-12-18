import sys
from pathlib import Path

# ----------------------------
# Paths
# ----------------------------
TMSI_INTERFACE_DIR = Path(
    r"C:\Users\ajpts\Downloads\tmsi-python-interface-main\tmsi-python-interface-main"
)

PILOT_DATA_DIR = Path(
    r"C:\Users\ajpts\PycharmProjects\PBMThesis\Pilot Data"
)

# Add TMSi source folder to Python path
sys.path.insert(0, str(TMSI_INTERFACE_DIR))

print("Python executable:")
print(sys.executable)

print("\nTMSi interface path exists:")
print(TMSI_INTERFACE_DIR.exists())

print("\nTMSiFileFormats folder exists:")
print((TMSI_INTERFACE_DIR / "TMSiFileFormats").exists())

print("\nPilot data path exists:")
print(PILOT_DATA_DIR.exists())

print("\nPoly5 files Python can see:")
poly5_files = list(PILOT_DATA_DIR.rglob("*.Poly5")) + list(PILOT_DATA_DIR.rglob("*.poly5"))

for file in poly5_files:
    print(" -", file)

if not poly5_files:
    raise FileNotFoundError(
        "Python could not find any .Poly5 files under Pilot Data. "
        "Check the folder path and file extension."
    )

from TMSiFileFormats.file_formats import Poly5_to_EDF_Converter

print("\nImport worked. Starting TMSi batch converter...")

# This opens a folder-selection dialog.
# Select:
# C:\Users\ajpts\PycharmProjects\PBMThesis\Pilot Data
Poly5Converter = Poly5_to_EDF_Converter(batch=True, f_c=0.1)

print("\nBatch conversion finished.")
print("Check June8/June9 folders for new .edf files.")
