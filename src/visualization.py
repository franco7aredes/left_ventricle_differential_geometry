from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm, colors


def plot_patient_profiles(
    patient_id: str,
    group: str,
    fit_ed: dict,
    geom_ed: dict,
    fit_es: dict,
    geom_es: dict,
    save_path: str | Path | None = None,
) -> None:
    """
    visualizes r(z), K(z), H(z) comparing ED vs ES for one patient
    """
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    fig.suptitle(f"Perfiles geométricos — {patient_id} ({group})", fontsize=13, fontweight="bold")

    # 1. radial profile r(z)
    ax = axes[0]
    ax.scatter(fit_ed["z_raw"], fit_ed["r_raw"], color="#1f77b4", alpha=0.6, label="ED (data)")
    ax.plot(fit_ed["z"], fit_ed["r"], color="#1f77b4", lw=2, label="ED (spline)")
    ax.scatter(fit_es["z_raw"], fit_es["r_raw"], color="#d62728", alpha=0.6, label="ES (data)")
    ax.plot(fit_es["z"], fit_es["r"], color="#d62728", lw=2, label="ES (spline)")
    ax.set_title("radial profile $r(z)$")
    ax.set_xlabel("axis $z$ (mm)")
    ax.set_ylabel("equivalent radio $r$ (mm)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)


    # 2. Gaussian Curvature K(z)
    ax = axes[1]
    ax.plot(geom_ed["z"], geom_ed["K"], color="#1f77b4", lw=2, label="ED")
    ax.plot(geom_es["z"], geom_es["K"], color="#d62728", lw=2, label="ES")
    ax.axhline(0, color="black", lw=0.8, ls="--")
    ax.set_title("Gaussian Curvature $K(z)$")
    ax.set_xlabel("axis $z$ (mm)")
    ax.set_ylabel("$K$ ($\\text{mm}^{-2}$)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)


    # 3. median curvature H(z)
    ax = axes[2]
    ax.plot(geom_ed["z"], geom_ed["H"], color="#1f77b4", lw=2, label="ED")
    ax.plot(geom_es["z"], geom_es["H"], color="#d62728", lw=2, label="ES")
    ax.set_title("Median Curvature $H(z)$")
    ax.set_xlabel("Axis $z$ (mm)")
    ax.set_ylabel("$H$ ($\\text{mm}^{-1}$)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)


    plt.tight_layout()
    if save_path:
        save_path = Path(save_path)
        save_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
    else:
        plt.show()



def plot_lv_surface_3d(
    geom: dict,
    metric: str = "K",
    title: str = "3D surface of Left Ventricle",
    n_theta: int = 80,
    save_path: str | Path | None = None,
) -> None:
    """
    visualizes the 3D revolution surface by the chosen metric
    """
    z = geom["z"]
    r = geom["r"]
    val = geom[metric]

    theta = np.linspace(0, 2 * np.pi, n_theta)
    Z, THETA = np.meshgrid(z, theta)
    R = np.tile(r, (n_theta, 1))
    C = np.tile(val, (n_theta, 1))

    X = R * np.cos(THETA)
    Y = R * np.sin(THETA)

    fig = plt.figure(figsize=(8, 6.5))
    ax = fig.add_subplot(111, projection="3d")


    if metric == "K":
        vmax = np.max(np.abs(C))
        norm = colors.TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
        cmap = cm.coolwarm
        cbar_label = "Gaussian Curvature $K$ ($\\text{mm}^{-2}$)"
    else:
        norm = colors.Normalize(vmin=np.min(C), vmax=np.max(C))
        cmap = cm.viridis
        cbar_label = "Mean Curvature $H$ ($\\text{mm}^{-1}$)" if metric == "H" else "$(k_1 - k_2)^2$"


    facecolors = cmap(norm(C))
    ax.plot_surface(
        X, Y, Z,
        facecolors=facecolors,
        rstride=1,
        cstride=2,
        linewidth=0,
        antialiased=True,
        shade=False,
    )

    mappable = cm.ScalarMappable(norm=norm, cmap=cmap)
    mappable.set_array(C)
    fig.colorbar(mappable, ax=ax, shrink=0.65, pad=0.1, label=cbar_label)


    # Keeping real proportions in 3 axes
    max_range = max(X.max() - X.min(), Y.max() - Y.min(), Z.max() - Z.min()) / 2.0
    mid_z = (Z.max() + Z.min()) / 2.0
    ax.set_xlim(-max_range, max_range)
    ax.set_ylim(-max_range, max_range)
    ax.set_zlim(mid_z - max_range, mid_z + max_range)

    ax.set_xlabel("X (mm)")
    ax.set_ylabel("Y (mm)")
    ax.set_zlabel("Z (mm)")
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.view_init(elev=20, azim=35)

    if save_path:
        save_path = Path(save_path)
        save_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
    else:
        plt.show()


if __name__ == "__main__":
    from io_acdc import load_patient_profiles
    from spline_fit import fit_radial_spline
    from diff_geom import compute_surface_geometry

    out_dir = Path("report/figures")
    for pid in ("patient001", "patient061"):
        p_dir = Path("data/raw") / pid
        if not p_dir.exists():
            continue
        data = load_patient_profiles(p_dir)
        fit_ed = fit_radial_spline(data["ED"]["z"], data["ED"]["r"])
        fit_es = fit_radial_spline(data["ES"]["z"], data["ES"]["r"])
        geom_ed = compute_surface_geometry(fit_ed["z"], fit_ed["r"], fit_ed["dr"], fit_ed["d2r"])
        geom_es = compute_surface_geometry(fit_es["z"], fit_es["r"], fit_es["dr"], fit_es["d2r"])

        plot_patient_profiles(
            pid, data["group"], fit_ed, geom_ed, fit_es, geom_es,
            save_path=out_dir / f"{pid}_profiles.png",
        )
        plot_lv_surface_3d(
            geom_ed, metric="K",
            title=f"{pid} ({data['group']}) — ED | Gaussian Curvature K",
            save_path=out_dir / f"{pid}_ED_3D_K.png",
        )
        print(f" Graphics saved for {pid} in {out_dir}/")
