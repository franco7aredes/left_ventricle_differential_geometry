from pathlib import Path
import nibabel as nib
import numpy as np


def _find_mask(patient_dir: Path, pid:str, frame:str) -> Path:
    """
    searches the mask in format .nii.gz or .nii
    """
    for ext in (".nii.gz", ".nii"):
        path = patient_dir / f"{pid}_frame{frame}_gt{ext}"
        if path.is_file():
            return path
        if path.is_dir():
            inner = list(path.glob("*.nii"))
            if inner:
                return inner[0]

    raise FileNotFoundError(f" no mask found for {pid} frame {frame} in {patient_dir}")
    


def parse_info_cfg(patient_dir: Path) -> dict:
    """
    reads Info.cfg and returns a dict with patient's metadata
    """
    info = {}
    cfg_path = patient_dir / "Info.cfg"
    with open(cfg_path, "r", encoding="utf-8") as f:
        for line in f:
            if ":" in line:
                key, val = line.strip().split(":", 1)
                val = val.strip()
                info[key.strip()] = int(val) if val.isdigit() else val

    return info

def extract_lv_profile(mask_path: Path, lv_label: int = 3) -> tuple[np.ndarray, np.ndarray]:
    """
    extracts the radial profile equivalent r(z) of lv from an NIfTI mask (.nii.gz)
    returns:
    z_mm: longitudinal coordinates in mm (starting from 0)
    r_mm: equivalent radio in mm in each axial cut
    """

    img = nib.load(str(mask_path))
    mask = img.get_fdata()
    dx, dy, dz = img.header.get_zooms()[:3]

    z_list, r_list = [], []
    for k in range(mask.shape[2]):
        area_px = np.sum(mask[:, :, k] == lv_label)
        if area_px > 0:
            area_mm2 = area_px * dx * dy
            z_list.append(k * dz)
            r_list.append(np.sqrt(area_mm2 / np.pi))

    z_mm = np.array(z_list, dtype=float)
    r_mm = np.array(r_list, dtype=float)

    if len(z_mm) > 0:
        z_mm -= z_mm[0]

    return z_mm, r_mm

def load_patient_profiles(patient_dir: str | Path) -> dict:
    """
    loads the (z, r) profiles in End of Diastole (ED) and End of Systole (ES)
    """
    patient_dir = Path(patient_dir)
    info = parse_info_cfg(patient_dir)
    pid = patient_dir.name

    ed_frame = f"{info['ED']:02d}"
    es_frame = f"{info['ES']:02d}"

    ed_mask = _find_mask(patient_dir, pid, ed_frame)
    es_mask = _find_mask(patient_dir, pid, es_frame)

    z_ed, r_ed = extract_lv_profile(ed_mask)
    z_es, r_es = extract_lv_profile(es_mask)

    return {
        "patient_id": pid,
        "group": info["Group"],
        "ED": {"z": z_ed, "r": r_ed},
        "ES": {"z": z_es, "r": r_es},
    }

if __name__ == "__main__":
    # quick test from console
    sample_dir = Path("data/raw/patient001")
    data = load_patient_profiles(sample_dir)
    print(f"Patient: {data['patient_id']} | Group: {data['group']}")
    print(f"ED -> {len(data['ED']['z'])} cuts | radio max: {data['ED']['r'].max():.2f} mm")
    print(f"ES -> {len(data['ES']['z'])} cuts | radio max: {data['ES']['r'].max():.2f} mm")
