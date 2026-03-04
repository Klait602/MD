#!/usr/bin/env python3
import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


def read_xvg(path: Path) -> np.ndarray:
    rows = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('@'):
                continue
            rows.append([float(x) for x in line.split()])
    if not rows:
        raise RuntimeError(f'No numeric data in {path}')
    return np.array(rows, dtype=float)


def save_csv(path: Path, header: str, data: np.ndarray):
    np.savetxt(path, data, delimiter=',', header=header, comments='')


def free_energy_surface(x: np.ndarray, y: np.ndarray, bins: int = 40):
    hist, xedges, yedges = np.histogram2d(x, y, bins=bins)
    prob = hist / hist.sum() if hist.sum() > 0 else hist
    prob[prob <= 0] = np.nan
    g = -np.log(prob)
    if np.isfinite(g).any():
        g = g - np.nanmin(g)
    return g.T, xedges, yedges


def main():
    parser = argparse.ArgumentParser(description='Create A-F six-panel MD figures as separate SVG files from GROMACS XVG data.')
    parser.add_argument('--rmsd', required=True, help='Backbone RMSD xvg')
    parser.add_argument('--rmsf', required=True, help='C-alpha RMSF xvg')
    parser.add_argument('--rg', required=True, help='Protein Rg xvg')
    parser.add_argument('--hbond', required=True, help='Protein-ligand hbond count xvg')
    parser.add_argument('--outdir', required=True, help='Output directory')
    parser.add_argument('--prefix', default='md', help='Filename prefix')
    args = parser.parse_args()

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    rmsd = read_xvg(Path(args.rmsd))
    rmsf = read_xvg(Path(args.rmsf))
    rg = read_xvg(Path(args.rg))
    hbond = read_xvg(Path(args.hbond))

    rmsd_t_ns = rmsd[:, 0]
    rmsd_a = rmsd[:, 1] * 10.0

    rmsf_res = rmsf[:, 0]
    rmsf_a = rmsf[:, 1] * 10.0

    rg_t_ns = rg[:, 0] / 1000.0
    rg_a = rg[:, 1] * 10.0

    hb_t_ns = hbond[:, 0] / 1000.0
    hb_count = hbond[:, 1]

    n_common = min(len(rmsd_a), len(rg_a))
    fel_x = rg_a[:n_common]
    fel_y = rmsd_a[:n_common]
    g, xedges, yedges = free_energy_surface(fel_x, fel_y, bins=30)

    save_csv(outdir / f'{args.prefix}_A_rmsd.csv', 'time_ns,rmsd_A', np.column_stack([rmsd_t_ns, rmsd_a]))
    save_csv(outdir / f'{args.prefix}_B_rmsf.csv', 'residue,rmsf_A', np.column_stack([rmsf_res, rmsf_a]))
    save_csv(outdir / f'{args.prefix}_C_rg.csv', 'time_ns,rg_A', np.column_stack([rg_t_ns, rg_a]))
    save_csv(outdir / f'{args.prefix}_D_hbond.csv', 'time_ns,hbond_count', np.column_stack([hb_t_ns, hb_count]))

    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.plot(rmsd_t_ns, rmsd_a, color='#d9a066', lw=1.3)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('RMSD (Å)')
    ax.set_title('A')
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(outdir / f'{args.prefix}_A_RMSD.svg', format='svg')
    fig.savefig(outdir / f'{args.prefix}_A_RMSD.png', dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.plot(rmsf_res, rmsf_a, color='#9f6b3f', lw=1.1)
    ax.set_xlabel('Residue')
    ax.set_ylabel('RMSF (Å)')
    ax.set_title('B')
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(outdir / f'{args.prefix}_B_RMSF.svg', format='svg')
    fig.savefig(outdir / f'{args.prefix}_B_RMSF.png', dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.plot(rg_t_ns, rg_a, color='#ff5bc4', lw=1.1, alpha=0.85)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('Rg (Å)')
    ax.set_title('C')
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(outdir / f'{args.prefix}_C_Rg.svg', format='svg')
    fig.savefig(outdir / f'{args.prefix}_C_Rg.png', dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.plot(hb_t_ns, hb_count, color='#67c5ff', lw=0.9)
    ax.fill_between(hb_t_ns, 0, hb_count, color='#67c5ff', alpha=0.35)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('Numbers of H bond')
    ax.set_title('D')
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(outdir / f'{args.prefix}_D_Hbond.svg', format='svg')
    fig.savefig(outdir / f'{args.prefix}_D_Hbond.png', dpi=300)
    plt.close(fig)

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
    fig.savefig(outdir / f'{args.prefix}_E_Gibbs_2D.svg', format='svg')
    fig.savefig(outdir / f'{args.prefix}_E_Gibbs_2D.png', dpi=300)
    plt.close(fig)

    xmid = (xedges[:-1] + xedges[1:]) / 2
    ymid = (yedges[:-1] + yedges[1:]) / 2
    xx, yy = np.meshgrid(xmid, ymid)
    finite = g[np.isfinite(g)]
    fill_value = float(np.max(finite)) if finite.size else 0.0
    zz = np.nan_to_num(g, nan=fill_value)

    fig = plt.figure(figsize=(5.2, 4.0))
    ax = fig.add_subplot(111, projection='3d')
    surf = ax.plot_surface(xx, yy, zz, cmap='jet', linewidth=0, antialiased=True, alpha=0.95)
    cbar = fig.colorbar(surf, ax=ax, shrink=0.62, pad=0.1)
    cbar.set_label('G (kT, relative)')
    ax.set_xlabel('PC1 (Å)')
    ax.set_ylabel('PC2 (Å)')
    ax.set_zlabel('G')
    ax.set_title('F  Gibbs Energy Landscape')
    fig.tight_layout()
    fig.savefig(outdir / f'{args.prefix}_F_Gibbs_3D.svg', format='svg')
    fig.savefig(outdir / f'{args.prefix}_F_Gibbs_3D.png', dpi=300)
    plt.close(fig)

    print('Exported SVG files to:', outdir)


if __name__ == '__main__':
    main()
