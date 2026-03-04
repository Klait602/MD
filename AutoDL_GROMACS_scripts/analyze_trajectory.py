#!/usr/bin/env python3
"""
MD轨迹分析脚本 - 生成6面板分析图
使用方式: python analyze_trajectory.py --traj md.xtc --struct md.gro --output ./analysis
"""

import MDAnalysis as mda
from MDAnalysis.analysis import rms, align
from MDAnalysis.analysis.rms import RMSD, RMSF
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import gridspec
import argparse
import os
import warnings
warnings.filterwarnings('ignore')

def analyze_trajectory(traj_file, struct_file, output_dir, ligand_resname="PIL"):
    """分析MD轨迹并生成图表"""
    
    print(f"加载轨迹: {traj_file}")
    u = mda.Universe(struct_file, traj_file)
    
    print(f"原子数: {len(u.atoms)}")
    print(f"帧数: {len(u.trajectory)}")
    print(f"时间步长: {u.trajectory.dt} ps")
    
    # 选择
    protein = u.select_atoms("protein")
    backbone = u.select_atoms("protein and backbone")
    ca_atoms = u.select_atoms("protein and name CA")
    
    try:
        ligand = u.select_atoms(f"resname {ligand_resname}")
        has_ligand = len(ligand) > 0
        print(f"配体原子: {len(ligand)}")
    except:
        has_ligand = False
        print("未找到配体")
    
    # 1. 计算RMSD
    print("\n[1/5] 计算RMSD...")
    ref = u.copy()
    ref.trajectory[0]
    rmsd_analysis = RMSD(u, ref, select="backbone")
    rmsd_analysis.run(verbose=True)
    time = rmsd_analysis.results.rmsd[:, 1] / 1000  # ps to ns
    rmsd = rmsd_analysis.results.rmsd[:, 2]
    print(f"  RMSD范围: {rmsd.min():.2f} - {rmsd.max():.2f} Å")
    
    # 2. 计算RMSF
    print("\n[2/5] 计算RMSF...")
    align.AlignTraj(u, ref, select="backbone", in_memory=True).run()
    rmsf_analysis = RMSF(ca_atoms).run()
    rmsf = rmsf_analysis.results.rmsf
    residue_ids = [atom.resid for atom in ca_atoms]
    print(f"  RMSF范围: {rmsf.min():.2f} - {rmsf.max():.2f} Å")
    
    # 3. 计算Rg
    print("\n[3/5] 计算Rg...")
    rg_values = []
    for ts in u.trajectory:
        rg_values.append(protein.radius_of_gyration())
    rg_values = np.array(rg_values)
    print(f"  Rg范围: {rg_values.min():.2f} - {rg_values.max():.2f} Å")
    
    # 4. 计算氢键
    hbond_counts = np.zeros(len(u.trajectory))
    if has_ligand:
        print("\n[4/5] 计算氢键...")
        try:
            from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis
            hbonds = HydrogenBondAnalysis(
                universe=u,
                donors_sel="protein",
                hydrogens_sel="protein and name H*",
                acceptors_sel=f"resname {ligand_resname}",
                d_a_cutoff=3.5
            )
            hbonds.run(verbose=True)
            
            for ts_idx in range(len(u.trajectory)):
                count = len([h for h in hbonds.results.hbonds if h[0] == ts_idx])
                hbond_counts[ts_idx] = count
            print(f"  氢键数范围: {hbond_counts.min():.0f} - {hbond_counts.max():.0f}")
        except Exception as e:
            print(f"  氢键计算失败: {e}")
    else:
        print("\n[4/5] 跳过氢键计算 (无配体)")
    
    # 5. 生成图表
    print("\n[5/5] 生成图表...")
    
    fig = plt.figure(figsize=(15, 10))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.3, wspace=0.3)
    
    time_rg = np.linspace(0, time[-1], len(rg_values))
    
    # A: RMSD
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(time, rmsd, color='#E07B39', linewidth=1.2)
    ax1.set_xlabel('TIME (ns)', fontsize=11)
    ax1.set_ylabel('RMSD (Å)', fontsize=11)
    ax1.set_xlim(0, time[-1])
    ax1.set_ylim(0, rmsd.max() * 1.2)
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.text(-0.12, 1.05, 'A', transform=ax1.transAxes, fontsize=14, fontweight='bold')
    
    # B: RMSF
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(residue_ids, rmsf, color='#C67B43', linewidth=1.2)
    ax2.fill_between(residue_ids, 0, rmsf, color='#C67B43', alpha=0.3)
    ax2.set_xlabel('Residue', fontsize=11)
    ax2.set_ylabel('RMSF (Å)', fontsize=11)
    ax2.set_xlim(min(residue_ids), max(residue_ids))
    ax2.set_ylim(0, rmsf.max() * 1.2)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    ax2.text(-0.12, 1.05, 'B', transform=ax2.transAxes, fontsize=14, fontweight='bold')
    
    # C: Rg
    ax3 = fig.add_subplot(gs[0, 2])
    ax3.plot(time_rg, rg_values, color='#E066A3', linewidth=1.2)
    ax3.set_xlabel('TIME (ns)', fontsize=11)
    ax3.set_ylabel('Rg (Å)', fontsize=11)
    ax3.set_xlim(0, time_rg[-1])
    ax3.spines['top'].set_visible(False)
    ax3.spines['right'].set_visible(False)
    ax3.text(-0.12, 1.05, 'C', transform=ax3.transAxes, fontsize=14, fontweight='bold')
    
    # D: 氢键
    ax4 = fig.add_subplot(gs[1, 0])
    if has_ligand and hbond_counts.max() > 0:
        ax4.plot(time_rg, hbond_counts, color='#5DADE2', linewidth=0.8)
        ax4.fill_between(time_rg, 0, hbond_counts, color='#5DADE2', alpha=0.3)
        ax4.set_ylim(0, hbond_counts.max() * 1.2)
    else:
        ax4.text(0.5, 0.5, 'No ligand in trajectory', ha='center', va='center', 
                 transform=ax4.transAxes, fontsize=11, color='gray')
    ax4.set_xlabel('TIME (ns)', fontsize=11)
    ax4.set_ylabel('Number of Hbond', fontsize=11)
    ax4.set_xlim(0, time_rg[-1])
    ax4.spines['top'].set_visible(False)
    ax4.spines['right'].set_visible(False)
    ax4.text(-0.12, 1.05, 'D', transform=ax4.transAxes, fontsize=14, fontweight='bold')
    
    # E: 2D自由能景观
    ax5 = fig.add_subplot(gs[1, 1])
    H, xedges, yedges = np.histogram2d(rg_values, rmsd[:len(rg_values)], bins=30)
    H = H.T
    H_norm = H / H.sum()
    H_norm[H_norm == 0] = 1e-10
    G = -np.log(H_norm)
    G = G - G.min()
    im = ax5.imshow(G, extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]], 
                    origin='lower', aspect='auto', cmap='RdYlBu_r')
    ax5.set_xlabel('Rg (Å)', fontsize=11)
    ax5.set_ylabel('RMSD (Å)', fontsize=11)
    ax5.set_title('Gibbs Energy Landscape', fontsize=11)
    cbar = plt.colorbar(im, ax=ax5)
    cbar.set_label('G (kJ/mol)', fontsize=10)
    ax5.text(-0.12, 1.05, 'E', transform=ax5.transAxes, fontsize=14, fontweight='bold')
    
    # F: 3D自由能景观
    ax6 = fig.add_subplot(gs[1, 2], projection='3d')
    X, Y = np.meshgrid(xedges[:-1], yedges[:-1])
    ax6.plot_surface(X, Y, G, cmap='RdYlBu_r', alpha=0.8)
    ax6.set_xlabel('Rg (Å)', fontsize=9)
    ax6.set_ylabel('RMSD (Å)', fontsize=9)
    ax6.set_zlabel('G (kJ/mol)', fontsize=9)
    ax6.set_title('Gibbs Energy Landscape', fontsize=11)
    ax6.text2D(-0.05, 0.95, 'F', transform=ax6.transAxes, fontsize=14, fontweight='bold')
    
    # 保存
    os.makedirs(output_dir, exist_ok=True)
    plt.savefig(os.path.join(output_dir, 'MD_analysis_6panel.png'), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'MD_analysis_6panel.svg'), bbox_inches='tight')
    plt.close()
    
    # 保存数据
    np.savetxt(os.path.join(output_dir, 'rmsd.csv'), 
               np.column_stack([time, rmsd]), 
               header='time_ns,rmsd_A', delimiter=',', comments='')
    np.savetxt(os.path.join(output_dir, 'rmsf.csv'), 
               np.column_stack([residue_ids, rmsf]), 
               header='residue,rmsf_A', delimiter=',', comments='')
    np.savetxt(os.path.join(output_dir, 'rg.csv'), 
               np.column_stack([time_rg, rg_values]), 
               header='time_ns,rg_A', delimiter=',', comments='')
    if has_ligand:
        np.savetxt(os.path.join(output_dir, 'hbonds.csv'), 
                   np.column_stack([time_rg, hbond_counts]), 
                   header='time_ns,hbond_count', delimiter=',', comments='')
    
    print(f"\n✓ 分析完成!")
    print(f"  图表: {output_dir}/MD_analysis_6panel.png")
    print(f"  数据: {output_dir}/*.csv")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='MD轨迹分析 - 生成6面板图')
    parser.add_argument('--traj', required=True, help='轨迹文件 (.xtc/.trr/.dcd)')
    parser.add_argument('--struct', required=True, help='结构文件 (.gro/.pdb)')
    parser.add_argument('--output', default='./analysis', help='输出目录')
    parser.add_argument('--ligand', default='PIL', help='配体残基名')
    
    args = parser.parse_args()
    analyze_trajectory(args.traj, args.struct, args.output, args.ligand)
