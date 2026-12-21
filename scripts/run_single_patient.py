import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from io_acdc import load_patient_profiles
from spline_fit import fit_radial_spline
from diff_geom import compute_surface_geometry
from visualization import plot_patient_profiles, plot_lv_surface_3d


def main() -> None:
    pid = sys.argv[1] if len(sys.argv) > 1 else "patient001"
    patient_dir = ROOT / "data" / "raw" / pid
    out_dir = ROOT / "report" / "figures"
    data = load_patient_profiles(patient_dir)
    fit_ed = fit_radial_spline(data["ED"]["z"], data["ED"]["r"])
    fit_es = fit_radial_spline(data["ES"]["z"], data["ES"]["r"])

    geom_ed = compute_surface_geometry(fit_ed["z"], fit_ed["r"], fit_ed["dr"], fit_ed["d2r"])
    geom_es = compute_surface_geometry(fit_es["z"], fit_es["r"], fit_es["dr"], fit_es["d2r"])

    v_ed = geom_ed["summary"]["volume_ml"]
    v_es = geom_es["summary"]["volume_ml"]
    ef = 100.0 * (v_ed - v_es) / v_ed
    print(f"=== {pid} ({data['group']}) | FE: {ef:.1f}% ===")
    for phase, g in (("ED", geom_ed), ("ES", geom_es)):
        s = g["summary"]
        print(
            f"  {phase} | Vol: {s['volume_ml']:6.1f} mL | Area: {s['area_mm2']:7.1f} mm² | "
            f"K_mean: {s['K_mean']:+.5f} | H_mean: {s['H_mean']:.4f} | "
            f"Umbilicity: {s['umbilicity_index']:.2f}"
        )

    plot_patient_profiles(
        pid, data["group"], fit_ed, geom_ed, fit_es, geom_es,
        save_path=out_dir / f"{pid}_profiles.png",
    )
    plot_lv_surface_3d(
        geom_ed, metric="K",
        title=f"{pid} ({data['group']}) — ED | Gaussian Curvature K",
        save_path=out_dir / f"{pid}_ED_3D_K.png",
    )
    plot_lv_surface_3d(
        geom_es, metric="K",
        title=f"{pid} ({data['group']}) — ES | Gaussian Curvature K",
        save_path=out_dir / f"{pid}_ES_3D_K.png",
    )
    print(f"Graphics saved in {out_dir}/")


if __name__ == "__main__":
    main()
