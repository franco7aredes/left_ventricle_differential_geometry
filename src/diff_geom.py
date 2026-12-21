from pathlib import Path
import numpy as np


def compute_surface_geometry(
    z: np.ndarray,
    r: np.ndarray,
    dr: np.ndarray,
    d2r: np.ndarray,
) -> dict:
    """
    Calculates the parameters of the revolution surface
    x(z, theta) = (r(z) cos(theta), r(z) sin(theta), z)
    Returns a dict with:
    - profiles point to point (E, F, G, k1, k2, K, H, umbilicity_local)
    - integrated global metrics (Area, volume, K_mean, H_mean, umbilicity_index)
    """
 # first fundamental form
    E = 1.0 + dr**2
    F = np.zeros_like(z)
    G = r**2

    sqrt_E = np.sqrt(E)
    # Element of area integrated in theta (0 a 2*pi): dA/dz = 2 * pi * r * sqrt(1 + r'^2)
    dA_dz = 2.0 * np.pi * r * sqrt_E

    # Main Curvatures (normal pointing towards axis z/ interior of cavity)
    k1 = -d2r / (E**1.5)         
    k2 = 1.0 / (r * sqrt_E)     

    K = k1 * k2
    H = 0.5 * (k1 + k2)

    umb_local = (k1 - k2) ** 2

    # global integrals on surface
    area_mm2 = float(np.trapezoid(dA_dz, z))
    volume_ml = float(np.trapezoid(np.pi * (r**2), z) / 1000.0)  # mm^3 -> mL

    # Average pondered per area
    K_mean = float(np.trapezoid(K * dA_dz, z) / area_mm2)
    H_mean = float(np.trapezoid(H * dA_dz, z) / area_mm2)

    umbilicity_index = float(np.trapezoid(umb_local * dA_dz, z))
    return {
       "z": z,
       "r": r,
       "E": E,
       "F": F,
       "G": G,
       "k1": k1,
       "k2": k2,
       "K": K,
       "H": H,
       "umbilicity_local": umb_local,
       "summary": {
           "area_mm2": area_mm2,
           "volume_ml": volume_ml,
           "K_mean": K_mean,
           "H_mean": H_mean,
           "umbilicity_index": umbilicity_index,
        },
    }

if __name__ == "__main__":
    from io_acdc import load_patient_profiles
    from spline_fit import fit_radial_spline

    for pid in ("patient001", "patient061"):
        p_dir = Path("data/raw") / pid
        if not p_dir.exists():
            continue
        data = load_patient_profiles(p_dir)
        print(f"\n=== {pid} ({data['group']}) ===")
        for phase in ("ED", "ES"):
            fit = fit_radial_spline(data[phase]["z"], data[phase]["r"])
            geom = compute_surface_geometry(fit["z"], fit["r"], fit["dr"], fit["d2r"])
            s = geom["summary"]
            print(
                f"  {phase} | Vol: {s['volume_ml']:6.1f} mL | Area: {s['area_mm2']:7.1f} mm² | "
                f"K_mean: {s['K_mean']:+.5f} | H_mean: {s['H_mean']:.4f} | "
                f"Umbilicity: {s['umbilicity_index']:.2f}"
            )
