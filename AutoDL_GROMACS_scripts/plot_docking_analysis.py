#!/usr/bin/env python3
import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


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


def save_fig(fig, svg_path: Path, png_path: Path):
    fig.tight_layout()
    fig.savefig(svg_path, format='svg')
    fig.savefig(png_path, dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description='Plot docking-focused analyses from MD trajectory metrics.')
    parser.add_argument('--ligand-rmsd', required=True, help='Ligand RMSD (fit on protein) xvg')
    parser.add_argument('--com-distance', required=True, help='Protein-ligand COM distance xvg')
    parser.add_argument('--min-distance', required=True, help='Protein-ligand minimum distance xvg')
    parser.add_argument('--contacts', required=True, help='Protein-ligand contacts xvg')
    parser.add_argument('--outdir', required=True)
    parser.add_argument('--prefix', default='pose')
    parser.add_argument('--protein-name', default='PDIA6')
    parser.add_argument('--ligand-name', default='Pro-Ile')
    args = parser.parse_args()

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    lr = read_xvg(Path(args.ligand_rmsd))
    cd = read_xvg(Path(args.com_distance))
    md = read_xvg(Path(args.min_distance))
    ct = read_xvg(Path(args.contacts))

    t_lr = lr[:, 0]
    y_lr = lr[:, 1] * 10.0

    t_cd = cd[:, 0] / 1000.0
    y_cd = cd[:, 1] * 10.0

    t_md = md[:, 0] / 1000.0
    y_md = md[:, 1] * 10.0

    t_ct = ct[:, 0] / 1000.0
    y_ct = ct[:, 1]

    np.savetxt(outdir / f'{args.prefix}_D1_ligand_rmsd.csv', np.column_stack([t_lr, y_lr]), delimiter=',', header='time_ns,ligand_rmsd_A', comments='')
    np.savetxt(outdir / f'{args.prefix}_D2_com_distance.csv', np.column_stack([t_cd, y_cd]), delimiter=',', header='time_ns,com_distance_A', comments='')
    np.savetxt(outdir / f'{args.prefix}_D3_min_distance.csv', np.column_stack([t_md, y_md]), delimiter=',', header='time_ns,min_distance_A', comments='')
    np.savetxt(outdir / f'{args.prefix}_D4_contacts.csv', np.column_stack([t_ct, y_ct]), delimiter=',', header='time_ns,contacts_0.4nm', comments='')

    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    ax.plot(t_lr, y_lr, color='#2f5d8a', lw=1.2)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('Ligand RMSD (Å)')
    ax.set_title(f'D1  {args.ligand_name} pose RMSD (fit on {args.protein_name})')
    ax.grid(alpha=0.25)
    save_fig(fig, outdir / f'{args.prefix}_D1_Ligand_RMSD.svg', outdir / f'{args.prefix}_D1_Ligand_RMSD.png')

    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    ax.plot(t_cd, y_cd, color='#8a3f75', lw=1.2)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('COM Distance (Å)')
    ax.set_title(f'D2  {args.protein_name}-{args.ligand_name} COM distance')
    ax.grid(alpha=0.25)
    save_fig(fig, outdir / f'{args.prefix}_D2_COM_Distance.svg', outdir / f'{args.prefix}_D2_COM_Distance.png')

    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    ax.plot(t_md, y_md, color='#1f7a4f', lw=1.2)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('Min Distance (Å)')
    ax.set_title(f'D3  Minimum heavy-atom distance ({args.protein_name}-{args.ligand_name})')
    ax.grid(alpha=0.25)
    save_fig(fig, outdir / f'{args.prefix}_D3_Min_Distance.svg', outdir / f'{args.prefix}_D3_Min_Distance.png')

    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    ax.plot(t_ct, y_ct, color='#c25f2d', lw=1.1)
    ax.fill_between(t_ct, 0, y_ct, color='#c25f2d', alpha=0.25)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('Contacts (<=0.4 nm)')
    ax.set_title(f'D4  Contact number ({args.protein_name}-{args.ligand_name})')
    ax.grid(alpha=0.25)
    save_fig(fig, outdir / f'{args.prefix}_D4_Contacts.svg', outdir / f'{args.prefix}_D4_Contacts.png')

    print('Docking-focused plots exported to:', outdir)


if __name__ == '__main__':
    main()
