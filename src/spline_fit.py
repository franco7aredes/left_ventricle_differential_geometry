from pathlib import Path
import numpy as np
from scipy.interpolate import UnivariateSpline

def fit_radial_spline(
    z: np.ndarray,
    r: np.ndarray,
    smoothing: float | None = None,
    n_eval: int = 200,
    ) -> dict:
    """
    Adjusts a cubic soft spline to the radial profile r(z) and evaluates
    r(z), r'(z) and r''(z) in a fine grid
    z: longitudinal coordinates in mm (strictly crec)
    r: equivalent radium in mm
    smoothing: parameter 's' of UnivariateSpline.
     If None, uses a moderate soft proportionate to the number of cuts
     n_eval: # of points to evaluate the soft curve
    """

    if len(z) < 4:
        raise ValueError(f"It's needed at least 4 cuts for a cubic spline")

    if smoothing is None:
        smoothing = len(z) * 1.0

    spline = UnivariateSpline(z, r, k=3, s=smoothing)
    d1 = spline.derivative(n=1)
    d2 = spline.derivative(n=2)

    z_eval = np.linspace(z[0], z[-1], n_eval)
    r_eval = spline(z_eval)
    dr_eval = d1(z_eval)
    d2r_eval = d2(z_eval)

    # avoid Radii <= 0 in extremes for overoscilation of spline
    r_eval = np.clip(r_eval, 1e-3, None)

    return {
        "spline": spline,
        "z_raw": z,
        "r_raw": r,
        "z": z_eval,
        "r": r_eval,
        "dr": dr_eval,
        "d2r": d2r_eval,
    }

if __name__ == "__main__":
    from io_acdc import load_patient_profiles

    for pid in ("patient001", "patient061"):
        p_dir = Path("data/raw") / pid
        if not p_dir.exists():
            continue
        data = load_patient_profiles(p_dir)
        fit_ed = fit_radial_spline(data["ED"]["z"], data["ED"]["r"])
        residual = np.sqrt(np.mean((fit_ed["spline"](data["ED"]["z"]) - data["ED"]["r"]) ** 2))
        print(
            f"{pid} ({data['group']}) ED | RMSE adjustement: {residual:.2f} mm | "
            f"r' range: [{fit_ed['dr'].min():.2f}, {fit_ed['dr'].max():.2f}]"
        )
