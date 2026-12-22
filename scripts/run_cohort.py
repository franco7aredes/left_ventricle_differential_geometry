import sys
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from io_acdc import load_patient_profiles
from spline_fit import fit_radial_spline
from diff_geom import compute_surface_geometry

def run_cohort() -> pd.DataFrame:
    raw_dir = ROOT / "data" / "raw"
    patient_dirs = sorted([p for p in raw_dir.glob("patient*") if p.is_dir()])

    rows = []
    for p_dir in patient_dirs:
        try:
            data = load_patient_profiles(p_dir)
            fit_ed = fit_radial_spline(data["ED"]["z"], data["ED"]["r"])
            fit_es = fit_radial_spline(data["ES"]["z"], data["ES"]["r"])

            g_ed = compute_surface_geometry(fit_ed["z"], fit_ed["r"], fit_ed["dr"], fit_ed["d2r"])["summary"]
            g_es = compute_surface_geometry(fit_es["z"], fit_es["r"], fit_es["dr"], fit_es["d2r"])["summary"]

            g_ed = compute_surface_geometry(fit_ed["z"], fit_ed["r"], fit_ed["dr"], fit_ed["d2r"])["summary"]
            g_es = compute_surface_geometry(fit_es["z"], fit_es["r"], fit_es["dr"], fit_es["d2r"])["summary"]

            ef = 100.0 * (g_ed["volume_ml"] - g_es["volume_ml"]) / g_ed["volume_ml"]

            rows.append({
                "patient_id": data["patient_id"],
                "group": data["group"],
                "EF_pct": ef,
                "ED_vol_ml": g_ed["volume_ml"],
                "ES_vol_ml": g_es["volume_ml"],
                "ED_K_mean": g_ed["K_mean"],
                "ES_K_mean": g_es["K_mean"],
                "ED_H_mean": g_ed["H_mean"],
                "ES_H_mean": g_es["H_mean"],
                "ED_umbilicity": g_ed["umbilicity_index"],
               "ES_umbilicity": g_es["umbilicity_index"],
            })
        except Exception as e:
            print(f"[Warning] It has been omitted {p_dir.name}: {e}")

    df = pd.DataFrame(rows)
    out_csv = ROOT / "data" / "processed" / "cohort_metrics.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)
    print(f"Processed {len(df)} pacients. Table saved in {out_csv}\n")
    return df

def plot_cohort_boxplots(df: pd.DataFrame) -> None:
    metrics = [
        ("ED_umbilicity", "Umbilicity index (ED)\n(0 = perfect sphere)"),
        ("ES_umbilicity", "Umbilicity index (ES)\n(0 = perfect sphere)"),
        ("ED_H_mean", "Mean Curvature $H$ in ED ($\\text{mm}^{-1}$)"),
        ("EF_pct", "Eyection Fraction (%)"),
    ]

    fig, axes = plt.subplots(1, 4, figsize=(16, 4.5))
    fig.suptitle("Geometrical Comparation by Clinical Group ", fontsize=13, fontweight="bold")

    for ax, (col, label) in zip(axes, metrics):
        sns.boxplot(data=df, x="group", y=col, hue="group", legend=False, ax=ax, palette="Set2")
        sns.stripplot(data=df, x="group", y=col, ax=ax, color="black", alpha=0.6, size=4)
        ax.set_title(label, fontsize=10)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.grid(True, axis="y", alpha=0.3)

    plt.tight_layout()
    out_fig = ROOT / "report" / "figures" / "cohort_comparison.png"
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_fig, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Comparative graphic saved in {out_fig}")


if __name__ == "__main__":
    from scipy.stats import mannwhitneyu

    pd.set_option("display.max_columns", None)
    pd.set_option("display.width", 120)

    df = run_cohort()
    if not df.empty:
        cols = ["EF_pct", "ED_vol_ml", "ES_vol_ml", "ED_K_mean", "ED_H_mean", "ED_umbilicity", "ES_umbilicity"]
        print("=== Mean by group ===")
        print(df.groupby("group")[cols].mean().round(5))

        print("\n=== Test Mann-Whitney U (DCM vs NOR) ===")
        dcm = df[df["group"] == "DCM"]
        nor = df[df["group"] == "NOR"]
        for c in cols:
            stat, p = mannwhitneyu(dcm[c], nor[c], alternative="two-sided")
            print(f"  {c:15s} | U = {stat:6.1f} | p = {p:.3e}")

        plot_cohort_boxplots(df)
