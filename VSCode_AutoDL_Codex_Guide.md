# VSCode + AutoDL + Codex 完整操作方案

## 方案概述

```
本地VSCode ──SSH──> AutoDL服务器 (GPU)
    │                    │
    └── Codex插件 ───────┘
        (代码检查/调试)
```

**工作流程**:
1. VSCode远程连接AutoDL服务器
2. 使用Codex检查代码、修复bug
3. 在服务器上运行短test验证
4. 确认无误后运行正式MD

---

## 第一部分：环境准备

### 1.1 AutoDL服务器配置

```bash
# 1. 登录AutoDL，选择镜像
# 推荐镜像: PyTorch 2.0 + CUDA 11.8 或 Ubuntu 22.04

# 2. 安装GROMACS (如果没有预装)
conda create -n gromacs_env python=3.10 -y
conda activate gromacs_env
conda install -c conda-forge gromacs -y

# 3. 验证安装
gmx --version

# 4. 安装Python依赖
pip install numpy pandas matplotlib MDAnalysis scipy
```

### 1.2 VSCode配置

```
1. 安装扩展:
   - Remote - SSH (Microsoft)
   - GitHub Copilot / Codex (可选)
   - Python
   - Jupyter

2. 配置SSH:
   - 打开命令面板 (Ctrl+Shift+P)
   - 输入 "Remote-SSH: Add New SSH Host"
   - 输入: ssh root@<AutoDL_IP> -p <端口>
   - 保存到 ~/.ssh/config
```

### 1.3 SSH配置文件示例

```
# ~/.ssh/config
Host autodl
    HostName connect.westb.seetacloud.com  # AutoDL提供的地址
    Port 12345                              # AutoDL提供的端口
    User root
    IdentityFile ~/.ssh/id_rsa              # 你的私钥路径
```

---

## 第二部分：文件结构

在AutoDL服务器上创建以下目录结构:

```
/root/PDIA6_MD/
├── inputs/
│   ├── pose1/
│   │   ├── system.gro
│   │   ├── topol.top
│   │   ├── protein.itp
│   │   ├── proile.itp
│   │   ├── amber14_atomtypes.itp
│   │   ├── gaff_atomtypes.itp
│   │   ├── gaff_bonded.itp
│   │   ├── posre_protein.itp
│   │   ├── posre_proile.itp
│   │   ├── index.ndx
│   │   └── mdp/
│   │       ├── em.mdp
│   │       ├── nvt.mdp
│   │       ├── npt.mdp
│   │       ├── md.mdp
│   │       └── ions.mdp
│   ├── pose2/
│   └── pose3/
├── scripts/
│   ├── 01_prepare_system.sh      # 溶剂化+加离子
│   ├── 02_run_em.sh              # 能量最小化
│   ├── 03_run_nvt.sh             # NVT平衡
│   ├── 04_run_npt.sh             # NPT平衡
│   ├── 05_run_md.sh              # 生产MD
│   ├── run_short_test.sh         # 短test (验证用)
│   └── analyze_trajectory.py     # 分析脚本
├── outputs/
│   ├── pose1/
│   ├── pose2/
│   └── pose3/
└── logs/
```

---

## 第三部分：核心脚本

### 3.1 短Test脚本 (run_short_test.sh)

```bash
#!/bin/bash
# 短test脚本 - 用于验证体系是否正确
# 运行时间: 约5-10分钟

set -e  # 遇到错误立即退出

POSE=$1  # 使用方式: ./run_short_test.sh pose1
WORK_DIR="/root/PDIA6_MD"
INPUT_DIR="$WORK_DIR/inputs/$POSE"
OUTPUT_DIR="$WORK_DIR/outputs/$POSE/test"
LOG_DIR="$WORK_DIR/logs"

mkdir -p $OUTPUT_DIR $LOG_DIR
cd $OUTPUT_DIR

echo "=========================================="
echo "开始短Test: $POSE"
echo "时间: $(date)"
echo "=========================================="

# Step 1: 复制输入文件
echo "[Step 1/6] 复制输入文件..."
cp $INPUT_DIR/*.itp .
cp $INPUT_DIR/*.gro .
cp $INPUT_DIR/*.top .
cp $INPUT_DIR/*.ndx .
cp $INPUT_DIR/mdp/*.mdp .

# Step 2: 设置盒子
echo "[Step 2/6] 设置盒子..."
gmx editconf -f system.gro -o box.gro -c -d 1.0 -bt cubic 2>&1 | tee $LOG_DIR/editconf.log

# Step 3: 溶剂化
echo "[Step 3/6] 溶剂化..."
gmx solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top 2>&1 | tee $LOG_DIR/solvate.log

# Step 4: 添加离子
echo "[Step 4/6] 添加离子..."
gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 5 2>&1 | tee $LOG_DIR/grompp_ions.log
echo "SOL" | gmx genion -s ions.tpr -o ions.gro -p topol.top -pname NA -nname CL -neutral 2>&1 | tee $LOG_DIR/genion.log

# Step 5: 能量最小化 (短)
echo "[Step 5/6] 能量最小化..."
gmx grompp -f em.mdp -c ions.gro -p topol.top -o em.tpr -maxwarn 5 2>&1 | tee $LOG_DIR/grompp_em.log
gmx mdrun -v -deffnm em -ntmpi 1 -ntomp 4 2>&1 | tee $LOG_DIR/mdrun_em.log

# Step 6: 短NVT (1ps)
echo "[Step 6/6] 短NVT平衡 (1ps)..."
# 创建短NVT参数
cat > nvt_short.mdp << 'EOF'
integrator  = md
nsteps      = 500       ; 1 ps
dt          = 0.002
nstxout     = 100
nstvout     = 100
nstenergy   = 100
nstlog      = 100
continuation = no
constraint_algorithm = lincs
constraints = h-bonds
cutoff-scheme = Verlet
ns_type     = grid
nstlist     = 10
rcoulomb    = 1.0
rvdw        = 1.0
coulombtype = PME
tcoupl      = V-rescale
tc-grps     = System
tau_t       = 0.1
ref_t       = 300
pcoupl      = no
pbc         = xyz
gen_vel     = yes
gen_temp    = 300
EOF

gmx grompp -f nvt_short.mdp -c em.gro -r em.gro -p topol.top -o nvt_short.tpr -maxwarn 5 2>&1 | tee $LOG_DIR/grompp_nvt.log
gmx mdrun -v -deffnm nvt_short -ntmpi 1 -ntomp 4 2>&1 | tee $LOG_DIR/mdrun_nvt.log

echo "=========================================="
echo "短Test完成!"
echo "时间: $(date)"
echo "=========================================="

# 检查结果
if [ -f "nvt_short.gro" ]; then
    echo "✅ 测试成功! 体系可以正常运行MD"
    echo "输出文件: $OUTPUT_DIR/nvt_short.gro"
else
    echo "❌ 测试失败! 请检查日志文件"
    exit 1
fi
```

### 3.2 完整MD脚本 (run_full_md.sh)

```bash
#!/bin/bash
# 完整MD脚本 - 100ns生产MD
# 运行时间: 约24-48小时 (取决于GPU)

set -e

POSE=$1
WORK_DIR="/root/PDIA6_MD"
INPUT_DIR="$WORK_DIR/inputs/$POSE"
OUTPUT_DIR="$WORK_DIR/outputs/$POSE/production"
LOG_DIR="$WORK_DIR/logs/$POSE"

mkdir -p $OUTPUT_DIR $LOG_DIR
cd $OUTPUT_DIR

echo "=========================================="
echo "开始完整MD: $POSE"
echo "时间: $(date)"
echo "=========================================="

# 复制输入文件
cp $INPUT_DIR/*.itp .
cp $INPUT_DIR/*.gro .
cp $INPUT_DIR/*.top .
cp $INPUT_DIR/*.ndx .
cp $INPUT_DIR/mdp/*.mdp .

# Step 1: 设置盒子
echo "[Step 1/7] 设置盒子..."
gmx editconf -f system.gro -o box.gro -c -d 1.2 -bt dodecahedron

# Step 2: 溶剂化
echo "[Step 2/7] 溶剂化..."
gmx solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top

# Step 3: 添加离子
echo "[Step 3/7] 添加离子..."
gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 5
echo "SOL" | gmx genion -s ions.tpr -o ions.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15

# Step 4: 能量最小化
echo "[Step 4/7] 能量最小化..."
gmx grompp -f em.mdp -c ions.gro -p topol.top -o em.tpr -maxwarn 5
gmx mdrun -v -deffnm em

# Step 5: NVT平衡 (100ps)
echo "[Step 5/7] NVT平衡..."
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 5
gmx mdrun -deffnm nvt

# Step 6: NPT平衡 (100ps)
echo "[Step 6/7] NPT平衡..."
gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 5
gmx mdrun -deffnm npt

# Step 7: 生产MD (100ns)
echo "[Step 7/7] 生产MD (100ns)..."
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr -maxwarn 5
gmx mdrun -deffnm md -nb gpu

echo "=========================================="
echo "MD完成!"
echo "时间: $(date)"
echo "=========================================="
```

### 3.3 分析脚本 (analyze_trajectory.py)

```python
#!/usr/bin/env python3
"""
MD轨迹分析脚本
生成: RMSD, RMSF, Rg, 氢键, 自由能景观
"""

import MDAnalysis as mda
from MDAnalysis.analysis import rms, align
from MDAnalysis.analysis.rms import RMSD, RMSF
from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import gridspec
import argparse
import os

def analyze_trajectory(traj_file, struct_file, output_dir, ligand_resname="PIL"):
    """分析MD轨迹并生成图表"""
    
    print(f"加载轨迹: {traj_file}")
    u = mda.Universe(struct_file, traj_file)
    
    print(f"原子数: {len(u.atoms)}")
    print(f"帧数: {len(u.trajectory)}")
    
    # 选择
    protein = u.select_atoms("protein")
    backbone = u.select_atoms("protein and backbone")
    ca_atoms = u.select_atoms("protein and name CA")
    
    try:
        ligand = u.select_atoms(f"resname {ligand_resname}")
        has_ligand = len(ligand) > 0
    except:
        has_ligand = False
    
    print(f"蛋白质原子: {len(protein)}")
    print(f"配体原子: {len(ligand) if has_ligand else 0}")
    
    # 1. 计算RMSD
    print("计算RMSD...")
    ref = u.copy()
    ref.trajectory[0]
    rmsd_analysis = RMSD(u, ref, select="backbone")
    rmsd_analysis.run()
    time = rmsd_analysis.results.rmsd[:, 1] / 1000  # ps to ns
    rmsd = rmsd_analysis.results.rmsd[:, 2]
    
    # 2. 计算RMSF
    print("计算RMSF...")
    align.AlignTraj(u, ref, select="backbone", in_memory=True).run()
    rmsf_analysis = RMSF(ca_atoms).run()
    rmsf = rmsf_analysis.results.rmsf
    residue_ids = [atom.resid for atom in ca_atoms]
    
    # 3. 计算Rg
    print("计算Rg...")
    rg_values = []
    for ts in u.trajectory:
        rg_values.append(protein.radius_of_gyration())
    rg_values = np.array(rg_values)
    
    # 4. 计算氢键 (如果有配体)
    if has_ligand:
        print("计算氢键...")
        hbonds = HydrogenBondAnalysis(
            universe=u,
            donors_sel="protein",
            hydrogens_sel="protein and name H*",
            acceptors_sel=f"resname {ligand_resname}",
            d_a_cutoff=3.5
        )
        hbonds.run()
        
        hbond_counts = []
        for ts_idx in range(len(u.trajectory)):
            count = len([h for h in hbonds.results.hbonds if h[0] == ts_idx])
            hbond_counts.append(count)
        hbond_counts = np.array(hbond_counts)
    else:
        hbond_counts = np.zeros(len(u.trajectory))
    
    # 5. 生成图表
    print("生成图表...")
    fig = plt.figure(figsize=(15, 10))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.3, wspace=0.3)
    
    # A: RMSD
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(time, rmsd, color='#E07B39', linewidth=1.5)
    ax1.set_xlabel('TIME (ns)')
    ax1.set_ylabel('RMSD (Å)')
    ax1.set_title('A', loc='left', fontweight='bold')
    
    # B: RMSF
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(residue_ids, rmsf, color='#C67B43', linewidth=1.5)
    ax2.fill_between(residue_ids, 0, rmsf, color='#C67B43', alpha=0.3)
    ax2.set_xlabel('Residue')
    ax2.set_ylabel('RMSF (Å)')
    ax2.set_title('B', loc='left', fontweight='bold')
    
    # C: Rg
    ax3 = fig.add_subplot(gs[0, 2])
    time_rg = np.linspace(0, time[-1], len(rg_values))
    ax3.plot(time_rg, rg_values, color='#E066A3', linewidth=1.5)
    ax3.set_xlabel('TIME (ns)')
    ax3.set_ylabel('Rg (Å)')
    ax3.set_title('C', loc='left', fontweight='bold')
    
    # D: 氢键
    ax4 = fig.add_subplot(gs[1, 0])
    if has_ligand and hbond_counts.max() > 0:
        ax4.plot(time_rg, hbond_counts, color='#5DADE2', linewidth=1)
        ax4.fill_between(time_rg, 0, hbond_counts, color='#5DADE2', alpha=0.3)
    else:
        ax4.text(0.5, 0.5, 'No ligand', ha='center', va='center', 
                 transform=ax4.transAxes, fontsize=12, color='gray')
    ax4.set_xlabel('TIME (ns)')
    ax4.set_ylabel('Number of Hbond')
    ax4.set_title('D', loc='left', fontweight='bold')
    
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
    ax5.set_xlabel('Rg (Å)')
    ax5.set_ylabel('RMSD (Å)')
    ax5.set_title('E - Gibbs Energy Landscape', loc='left', fontweight='bold')
    plt.colorbar(im, ax=ax5, label='G (kJ/mol)')
    
    # F: 3D自由能景观
    ax6 = fig.add_subplot(gs[1, 2], projection='3d')
    X, Y = np.meshgrid(xedges[:-1], yedges[:-1])
    ax6.plot_surface(X, Y, G, cmap='RdYlBu_r', alpha=0.8)
    ax6.set_xlabel('Rg (Å)')
    ax6.set_ylabel('RMSD (Å)')
    ax6.set_zlabel('G (kJ/mol)')
    ax6.set_title('F - Gibbs Energy Landscape', loc='left', fontweight='bold')
    
    plt.tight_layout()
    
    # 保存
    os.makedirs(output_dir, exist_ok=True)
    plt.savefig(os.path.join(output_dir, 'MD_analysis_6panel.png'), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'MD_analysis_6panel.svg'), bbox_inches='tight')
    
    print(f"图表已保存到: {output_dir}")
    
    # 保存数据
    np.savetxt(os.path.join(output_dir, 'rmsd.csv'), 
               np.column_stack([time, rmsd]), 
               header='time_ns,rmsd_A', delimiter=',')
    np.savetxt(os.path.join(output_dir, 'rmsf.csv'), 
               np.column_stack([residue_ids, rmsf]), 
               header='residue,rmsf_A', delimiter=',')
    np.savetxt(os.path.join(output_dir, 'rg.csv'), 
               np.column_stack([time_rg, rg_values]), 
               header='time_ns,rg_A', delimiter=',')
    
    print("数据已保存")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='MD轨迹分析')
    parser.add_argument('--traj', required=True, help='轨迹文件 (.xtc/.trr/.dcd)')
    parser.add_argument('--struct', required=True, help='结构文件 (.gro/.pdb)')
    parser.add_argument('--output', default='./analysis', help='输出目录')
    parser.add_argument('--ligand', default='PIL', help='配体残基名')
    
    args = parser.parse_args()
    analyze_trajectory(args.traj, args.struct, args.output, args.ligand)
```

---

## 第四部分：操作步骤

### 4.1 初始设置

```bash
# 1. 在AutoDL上创建目录
ssh autodl
mkdir -p /root/PDIA6_MD/{inputs,scripts,outputs,logs}

# 2. 上传文件 (在本地执行)
scp -P <端口> PDIA6_ProIle_pose1_GROMACS.zip root@<IP>:/root/PDIA6_MD/inputs/

# 3. 解压
ssh autodl
cd /root/PDIA6_MD/inputs
unzip PDIA6_ProIle_pose1_GROMACS.zip -d pose1
```

### 4.2 VSCode远程连接

```
1. 打开VSCode
2. 点击左下角绿色图标 (Remote)
3. 选择 "Connect to Host..."
4. 选择 "autodl"
5. 等待连接完成
6. 打开文件夹: /root/PDIA6_MD
```

### 4.3 使用Codex检查代码

```
1. 打开脚本文件 (如 run_short_test.sh)
2. 选中代码块
3. 右键 -> "Ask Copilot" 或使用快捷键
4. 输入: "检查这段代码是否有bug"
5. 根据建议修改
```

### 4.4 运行短Test

```bash
# 在VSCode终端中
cd /root/PDIA6_MD/scripts
chmod +x run_short_test.sh
./run_short_test.sh pose1

# 查看日志
tail -f /root/PDIA6_MD/logs/mdrun_nvt.log
```

### 4.5 确认无误后运行正式MD

```bash
# 使用nohup后台运行
nohup ./run_full_md.sh pose1 > /root/PDIA6_MD/logs/pose1_full.log 2>&1 &

# 或使用screen
screen -S md_pose1
./run_full_md.sh pose1
# Ctrl+A, D 分离
# screen -r md_pose1 重新连接
```

### 4.6 分析结果

```bash
# MD完成后
cd /root/PDIA6_MD/outputs/pose1/production
python /root/PDIA6_MD/scripts/analyze_trajectory.py \
    --traj md.xtc \
    --struct md.gro \
    --output ./analysis \
    --ligand PIL
```

---

## 第五部分：常见问题排查

### 5.1 grompp错误

```bash
# 查看详细错误
gmx grompp -f em.mdp -c ions.gro -p topol.top -o em.tpr 2>&1 | less

# 常见解决方案
# 1. 原子类型未定义 -> 检查atomtypes.itp
# 2. 键参数缺失 -> 检查gaff_bonded.itp
# 3. 原子数不匹配 -> 检查system.gro和topol.top
```

### 5.2 mdrun错误

```bash
# GPU相关
export GMX_GPU_DD_COMMS=true
export GMX_GPU_PME_PP_COMMS=true

# 内存不足
gmx mdrun -deffnm md -nb gpu -ntmpi 1 -ntomp 8
```

### 5.3 分析脚本错误

```bash
# 安装依赖
pip install MDAnalysis matplotlib numpy scipy

# 检查轨迹文件
gmx check -f md.xtc
```

---

## 第六部分：时间估算

| 步骤 | 时间 (RTX 3090) |
|------|-----------------|
| 短Test | 5-10分钟 |
| 能量最小化 | 5-10分钟 |
| NVT平衡 (100ps) | 10-20分钟 |
| NPT平衡 (100ps) | 10-20分钟 |
| 生产MD (10ns) | 2-4小时 |
| 生产MD (100ns) | 20-40小时 |

---

## 总结

1. **VSCode + SSH**: 远程连接AutoDL，获得完整的IDE体验
2. **Codex/Copilot**: 实时检查代码、修复bug
3. **短Test**: 快速验证体系是否正确 (5-10分钟)
4. **正式MD**: 确认无误后运行长时间模拟
5. **分析脚本**: 自动生成6面板分析图

这个方案让您可以在本地舒适地编辑代码，同时利用AutoDL的GPU资源运行计算密集型任务。
