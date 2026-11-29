"""Extract records100 from topic20.zip to the ptbxl data folder."""
import os
import zipfile
import shutil

ZIP_PATH = "D:/5.Data/12.ECG/topic20.zip"
EXTRACT_TO = "D:/5.Data/12.ECG/topic20_data/ptbxl"
TEMP_EXTRACT = "D:/5.Data/12.ECG/topic20_data/_temp_extract"

PREFIX = "学生实操包/课题20-心电信号自动分类与心胸外风险提示/data/ptb-xl/ptb-xl-a-large-publicly-available-electrocardiography-dataset-1.0.3/records100/"


def main():
    # Clean previous attempts
    if os.path.exists(TEMP_EXTRACT):
        shutil.rmtree(TEMP_EXTRACT)
    os.makedirs(TEMP_EXTRACT, exist_ok=True)

    print(f"Opening {ZIP_PATH} ...")
    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        members = [m for m in zf.namelist() if m.startswith(PREFIX) and not m.endswith("/")]
        print(f"Found {len(members)} files to extract under records100/")
        zf.extractall(TEMP_EXTRACT, members=members)

    src_dir = os.path.join(TEMP_EXTRACT, PREFIX)
    dst_dir = os.path.join(EXTRACT_TO, "records100")

    # Backup existing records100 if it has content
    if os.path.exists(dst_dir):
        backup_dir = os.path.join(EXTRACT_TO, "records100_old_partial")
        if os.path.exists(backup_dir):
            shutil.rmtree(backup_dir)
        shutil.move(dst_dir, backup_dir)
        print(f"Moved existing partial records100 to {backup_dir}")

    shutil.move(src_dir, dst_dir)
    shutil.rmtree(TEMP_EXTRACT)

    # Count extracted files
    n_dat = 0
    for root, dirs, files in os.walk(dst_dir):
        for f in files:
            if f.endswith(".dat"):
                n_dat += 1
    print(f"Extraction complete. records100 .dat files: {n_dat}")
    print(f"Destination: {dst_dir}")


if __name__ == "__main__":
    main()
