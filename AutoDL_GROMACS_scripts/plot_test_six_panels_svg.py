#!/usr/bin/env python3
import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


def read_xvg(path: Path):
    data = []
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('@'):
                continue
            parts = line.split()
            data.append([float(x) for x in parts])
    if not data:
        return np.empty((0, 0))
    return np.array(data, dtype=float)


def make_plot_a_rmsd(time_ns, rmsd_a, out):
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.plot(time_ns, rmsd_a, color='#d9a066', lw=1.4)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('RMSD (Å)')
    ax.set_title('A')
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(out, format='svg')
    plt.close(fig)


def make_plot_b_rmsf(resid, rmsf_a, out):
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.plot(resid, rmsf_a, color='#9f6b3f', lw=1.1)
    ax.set_xlabel('Residue')
    ax.set_ylabel('RMSF (Å)')
    ax.set_title('B')
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(out, format='svg')
    plt.close(fig)


def make_plot_c_rg(time_ns, rg_a, out):
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.plot(time_ns, rg_a, color='#ff5bc4', lw=1.1, alpha=0.8)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('Rg (Å)')
    ax.set_title('C')
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(out, format='svg')
    plt.close(fig)


def make_plot_d_hbond(time_ns, hbond_count, out):
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.plot(time_ns, hbond_count, color='#67c5ff', lw=0.9)
    ax.fill_between(time_ns, 0, hbond_count, color='#67c5ff', alpha=0.35)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('Numbers of H bond')
    ax.set_title('D')
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(out, format='svg')
    plt.close(fig)


def free_energy_from_hist2d(x, y, bins=30):
    h, xedges, yedges = np.histogram2d(x, y, bins=bins)
    p = h / h.sum() if h.sum() > 0 else h
    p[p <= 0] = np.nan
    g = -np.log(p)
    if np.isfinite(g).any():
        g = g - np.nanmin(g)
    return g.T, xedges, yedges


def make_plot_e_fel2d(x_rg, y_rmsd, out):
    g, xedges, yedges = free_energy_from_hist2d(x_rg, y_rmsd, bins=20)
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    im = ax.imshow(
        g,
        origin='lower',
        aspect='auto',
        extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
        cmap='jet'
    )
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label('G (kT, relative)')
    ax.set_xlabel('PC1 (Å)')
    ax.set_ylabel('PC2 (Å)')
    ax.set_title('E  Gibbs Energy Landscape')
    fig.tight_layout()
    fig.savefig(out, format='svg')
    plt.close(fig)


def make_plot_f_fel3d(x_rg, y_rmsd, out):
    g, xedges, yedges = free_energy_from_hist2d(x_rg, y_rmsd, bins=20)
    x = (xedges[:-1] + xedges[1:]) / 2
    y = (yedges[:-1] + yedges[1:]) / 2
    xx, yy = np.meshgrid(x, y)
    zz = np.nan_to_num(g, nan=np.nanmax(g[np.isfinite(g)]) if np.isfinite(g).any() else 0.0)

    fig = plt.figure(figsize=(5.2, 4.0))
    ax = fig.add_subplot(111, projection='3d')
    surf = ax.plot_surface(xx, yy, zz, cmap='jet', linewidth=0, antialiased=True, alpha=0.95)
    cbar = fig.colorbar(surf, ax=ax, shrink=0.6, pad=0.1)
    cbar.set_label('G (kT, relative)')
    ax.set_xlabel('PC1 (Å)')
    ax.set_ylabel('PC2 (Å)')
    ax.set_zlabel('G')
    ax.set_title('F  Gibbs Energy Landscape')
    fig.tight_layout()
    fig.savefig(out, format='svg')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description='Export 6 MD mini-panels as SVG files from short test data.')
    parser.add_argument('--workdir', default='.', help='Directory containing xvg files')
    parser.add_argument('--outdir', default='./analysis_svg', help='Output directory for SVG plots')
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    rmsd = read_xvg(workdir / 'nvt_short_rmsd_backbone.xvg')
    rmsf = read_xvg(workdir / 'nvt_short_rmsf_ca.xvg')
    rg = read_xvg(workdir / 'nvt_short_rg_protein.xvg')
    hb = read_xvg(workdir / 'nvt_short_hbond_protein_pil.xvg')

    if rmsd.shape[1] < 2 or rmsf.shape[1] < 2 or rg.shape[1] < 2 or hb.shape[1] < 2:
        raise RuntimeError('Missing or invalid xvg input files for plotting.')

    t_rmsd_ns = rmsd[:, 0]
    rmsd_a = rmsd[:, 1] * 10.0

    resid = rmsf[:, 0]
    rmsf_a = rmsf[:, 1] * 10.0

    t_rg_ns = rg[:, 0] / 1000.0
    rg_a = rg[:, 1] * 10.0

    t_hb_ns = hb[:, 0] / 1000.0
    hb_count = hb[:, 1]

    n = min(len(rmsd_a), len(rg_a))
    rg_for_fel = rg_a[:n]
    rmsd_for_fel = rmsd_a[:n]

    make_plot_a_rmsd(t_rmsd_ns, rmsd_a, outdir / 'A_RMSD.svg')
    make_plot_b_rmsf(resid, rmsf_a, outdir / 'B_RMSF.svg')
    make_plot_c_rg(t_rg_ns, rg_a, outdir / 'C_Rg.svg')
    make_plot_d_hbond(t_hb_ns, hb_count, outdir / 'D_Hbond.svg')
    make_plot_e_fel2d(rg_for_fel, rmsd_for_fel, outdir / 'E_Gibbs_2D.svg')
    make_plot_f_fel3d(rg_for_fel, rmsd_for_fel, outdir / 'F_Gibbs_3D.svg')

    print('Done. Exported SVG files:')
    for p in sorted(outdir.glob('*.svg')):
        print(p)


if __name__ == '__main__':
    main()
