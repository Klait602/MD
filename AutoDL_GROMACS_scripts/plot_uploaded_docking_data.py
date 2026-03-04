#!/usr/bin/env python3
import argparse
import csv
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def to_float(text):
    if text is None:
        return np.nan
    s = str(text)
    m = re.search(r'-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?', s)
    return float(m.group(0)) if m else np.nan


def read_csv(path: Path):
    with path.open() as f:
        reader = csv.DictReader(f)
        return list(reader)


def save(fig, svg_path: Path, png_path: Path):
    fig.tight_layout()
    fig.savefig(svg_path, format='svg')
    fig.savefig(png_path, dpi=300)
    plt.close(fig)


def plot_docking_results(data_dir: Path, outdir: Path, prefix: str):
    path = data_dir / 'docking_results.csv'
    if not path.exists():
        return
    rows = read_csv(path)
    ranks, p2, cat = [], [], []
    for r in rows:
        ranks.append(int(to_float(r.get('Rank'))))
        p2.append(to_float(r.get('Pocket2_Affinity_kcal_mol')))
        cat.append(to_float(r.get('CatalyticSite_Affinity_kcal_mol')))

    x = np.arange(len(ranks))
    w = 0.38
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    ax.bar(x - w / 2, p2, width=w, label='Pocket2')
    ax.bar(x + w / 2, cat, width=w, label='Catalytic Site')
    ax.set_xticks(x)
    ax.set_xticklabels([str(i) for i in ranks])
    ax.set_xlabel('Docking Rank')
    ax.set_ylabel('Affinity (kcal/mol)')
    ax.set_title('DK1  Docking affinity comparison by rank')
    ax.legend(frameon=False)
    ax.grid(axis='y', alpha=0.25)
    save(fig, outdir / f'{prefix}_DK1_Docking_Ranks.svg', outdir / f'{prefix}_DK1_Docking_Ranks.png')


def plot_dipeptide_comparison(data_dir: Path, outdir: Path, prefix: str):
    path = data_dir / 'dipeptide_comparison.csv'
    if not path.exists():
        return
    rows = read_csv(path)
    names = [r.get('二肽', '') for r in rows]
    dg = [to_float(r.get('ΔG (kcal/mol)')) for r in rows]

    order = np.argsort(dg)
    names = [names[i] for i in order]
    dg = [dg[i] for i in order]

    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.barh(names, dg, color='#6c8ebf')
    ax.set_xlabel('ΔG (kcal/mol)')
    ax.set_ylabel('Dipeptide')
    ax.set_title('DK2  Dipeptide docking affinity comparison')
    ax.grid(axis='x', alpha=0.25)
    save(fig, outdir / f'{prefix}_DK2_Dipeptide_Comparison.svg', outdir / f'{prefix}_DK2_Dipeptide_Comparison.png')


def plot_hbond_partners(data_dir: Path, outdir: Path, prefix: str):
    path = data_dir / 'hbond_partners.csv'
    if not path.exists():
        return
    rows = read_csv(path)
    residues = [r.get('Residue', '') for r in rows]
    occ = [to_float(r.get('Occupancy_Percent')) for r in rows]

    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.bar(residues, occ, color='#93c47d')
    ax.set_xlabel('Residue')
    ax.set_ylabel('Occupancy (%)')
    ax.set_title('DK3  Docking H-bond partner occupancy')
    ax.set_ylim(0, max(100, np.nanmax(occ) * 1.1))
    ax.tick_params(axis='x', rotation=45)
    ax.grid(axis='y', alpha=0.25)
    save(fig, outdir / f'{prefix}_DK3_Hbond_Partners.svg', outdir / f'{prefix}_DK3_Hbond_Partners.png')


def plot_rmsd_timeseries(data_dir: Path, outdir: Path, prefix: str):
    path = data_dir / 'rmsd_timeseries.csv'
    if not path.exists():
        return
    rows = read_csv(path)
    t = np.array([to_float(r.get('Time(ps)')) for r in rows], dtype=float) / 1000.0
    pr = np.array([to_float(r.get('Protein_RMSD(A)')) for r in rows], dtype=float)
    lr = np.array([to_float(r.get('Ligand_RMSD(A)')) for r in rows], dtype=float)

    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    ax.plot(t, pr, label='Protein RMSD (Å)', color='#7f6000', lw=1.2)
    ax.plot(t, lr, label='Ligand RMSD (Å)', color='#3d85c6', lw=1.2)
    ax.set_xlabel('TIME (ns)')
    ax.set_ylabel('RMSD (Å)')
    ax.set_title('DK4  Docking-run RMSD timeseries')
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    save(fig, outdir / f'{prefix}_DK4_Docking_RMSD.svg', outdir / f'{prefix}_DK4_Docking_RMSD.png')


def main():
    parser = argparse.ArgumentParser(description='Plot uploaded docking CSV data to SVG/PNG figures.')
    parser.add_argument('--data-dir', required=True)
    parser.add_argument('--outdir', required=True)
    parser.add_argument('--prefix', default='pose')
    args = parser.parse_args()

    data_dir = Path(args.data_dir).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    plot_docking_results(data_dir, outdir, args.prefix)
    plot_dipeptide_comparison(data_dir, outdir, args.prefix)
    plot_hbond_partners(data_dir, outdir, args.prefix)
    plot_rmsd_timeseries(data_dir, outdir, args.prefix)

    print('Uploaded docking-data plots exported to:', outdir)


if __name__ == '__main__':
    main()
