#!/bin/bash
# 完整MD脚本 - 10ns生产MD (可调整)
# 运行时间: 约2-4小时 (RTX 3090, 10ns)
# 使用方式: ./run_full_md.sh pose1 [ns]

set -e

# 避免GPU运行时线程参数冲突
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}

POSE=${1:-pose1}
MD_NS=${2:-10}  # 默认10ns，可通过第二个参数修改
WORK_DIR="${WORK_DIR:-/root/PDIA6_MD}"
INPUT_DIR="$WORK_DIR/inputs/$POSE"
OUTPUT_DIR="$WORK_DIR/outputs/$POSE/production"
LOG_DIR="$WORK_DIR/logs/$POSE"
PROTEIN_NAME="${PROTEIN_NAME:-PDIA6}"
LIGAND_NAME="${LIGAND_NAME:-Pro-Ile}"
LIGAND_RESNAME="${LIGAND_RESNAME:-PIL}"

# 计算步数 (dt=0.002ps)
MD_STEPS=$((MD_NS * 500000))

mkdir -p $OUTPUT_DIR $LOG_DIR
cd $OUTPUT_DIR

echo "=========================================="
echo "开始完整MD: $POSE"
echo "模拟时长: ${MD_NS} ns (${MD_STEPS} steps)"
echo "时间: $(date)"
echo "=========================================="

# 复制输入文件
cp $INPUT_DIR/*.itp . 2>/dev/null || true
cp $INPUT_DIR/*.gro . 2>/dev/null || true
cp $INPUT_DIR/*.top . 2>/dev/null || true
cp $INPUT_DIR/*.ndx . 2>/dev/null || true
cp $INPUT_DIR/*.mdp . 2>/dev/null || true

# Step 1: 设置盒子
echo "[Step 1/7] 设置盒子..."
gmx editconf -f system.gro -o box.gro -c -d 1.2 -bt dodecahedron

# Step 2: 溶剂化
echo "[Step 2/7] 溶剂化..."
gmx solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top

# Step 3: 添加离子
echo "[Step 3/7] 添加离子..."
cat > ions.mdp << 'MDPEOF'
integrator = steep
emtol = 1000.0
emstep = 0.01
nsteps = 50000
nstlist = 1
cutoff-scheme = Verlet
ns_type = grid
coulombtype = cutoff
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
MDPEOF

gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 10
echo "SOL" | gmx genion -s ions.tpr -o ions.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15

# Step 4: 能量最小化
echo "[Step 4/7] 能量最小化..."
cat > em.mdp << 'MDPEOF'
integrator = steep
emtol = 1000.0
emstep = 0.01
nsteps = 50000
nstlist = 1
cutoff-scheme = Verlet
ns_type = grid
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
MDPEOF

gmx grompp -f em.mdp -c ions.gro -p topol.top -o em.tpr -maxwarn 10
gmx mdrun -v -deffnm em -ntmpi 1 -ntomp $OMP_NUM_THREADS

# Step 5: NVT平衡 (100ps)
echo "[Step 5/7] NVT平衡 (100ps)..."
cat > nvt.mdp << 'MDPEOF'
integrator = md
nsteps = 50000
dt = 0.002
nstxout = 5000
nstvout = 5000
nstenergy = 500
nstlog = 500
continuation = no
constraint_algorithm = lincs
constraints = h-bonds
lincs_iter = 1
lincs_order = 4
cutoff-scheme = Verlet
ns_type = grid
nstlist = 10
rcoulomb = 1.0
rvdw = 1.0
coulombtype = PME
pme_order = 4
fourierspacing = 0.16
tcoupl = V-rescale
tc-grps = Protein Non-Protein
tau_t = 0.1 0.1
ref_t = 300 300
pcoupl = no
pbc = xyz
DispCorr = EnerPres
gen_vel = yes
gen_temp = 300
gen_seed = -1
MDPEOF

gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 10
gmx mdrun -deffnm nvt -nb gpu -ntmpi 1 -ntomp $OMP_NUM_THREADS

# Step 6: NPT平衡 (100ps)
echo "[Step 6/7] NPT平衡 (100ps)..."
cat > npt.mdp << 'MDPEOF'
integrator = md
nsteps = 50000
dt = 0.002
nstxout = 5000
nstvout = 5000
nstenergy = 500
nstlog = 500
continuation = yes
constraint_algorithm = lincs
constraints = h-bonds
lincs_iter = 1
lincs_order = 4
cutoff-scheme = Verlet
ns_type = grid
nstlist = 10
rcoulomb = 1.0
rvdw = 1.0
coulombtype = PME
pme_order = 4
fourierspacing = 0.16
tcoupl = V-rescale
tc-grps = Protein Non-Protein
tau_t = 0.1 0.1
ref_t = 300 300
pcoupl = Parrinello-Rahman
pcoupltype = isotropic
tau_p = 2.0
ref_p = 1.0
compressibility = 4.5e-5
refcoord_scaling = com
pbc = xyz
DispCorr = EnerPres
gen_vel = no
MDPEOF

gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 10
gmx mdrun -deffnm npt -nb gpu -ntmpi 1 -ntomp $OMP_NUM_THREADS

# Step 7: 生产MD
echo "[Step 7/7] 生产MD (${MD_NS}ns)..."
cat > md.mdp << MDPEOF
integrator = md
nsteps = ${MD_STEPS}
dt = 0.002
nstxout = 0
nstvout = 0
nstfout = 0
nstxout-compressed = 5000
nstenergy = 5000
nstlog = 5000
continuation = yes
constraint_algorithm = lincs
constraints = h-bonds
lincs_iter = 1
lincs_order = 4
cutoff-scheme = Verlet
ns_type = grid
nstlist = 10
rcoulomb = 1.0
rvdw = 1.0
coulombtype = PME
pme_order = 4
fourierspacing = 0.16
tcoupl = V-rescale
tc-grps = Protein Non-Protein
tau_t = 0.1 0.1
ref_t = 300 300
pcoupl = Parrinello-Rahman
pcoupltype = isotropic
tau_p = 2.0
ref_p = 1.0
compressibility = 4.5e-5
pbc = xyz
DispCorr = EnerPres
gen_vel = no
MDPEOF

gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr -maxwarn 10
gmx mdrun -deffnm md -nb gpu -ntmpi 1 -ntomp $OMP_NUM_THREADS

# Step 8: 基础分析 + 6图导出
echo "[Step 8/8] 轨迹分析与出图..."
ANALYSIS_DIR="$OUTPUT_DIR/analysis"
mkdir -p $ANALYSIS_DIR

# A: RMSD (Backbone)
printf "4\n4\n" | gmx rms -s md.tpr -f md.xtc -o $ANALYSIS_DIR/rmsd_backbone.xvg -tu ns

# B: RMSF (C-alpha)
printf "3\n" | gmx rmsf -s md.tpr -f md.xtc -o $ANALYSIS_DIR/rmsf_ca.xvg -res

# C: Radius of gyration (Protein)
printf "1\n" | gmx gyrate -s md.tpr -f md.xtc -o $ANALYSIS_DIR/rg_protein.xvg

# D: H-bond count (Protein-Ligand, fallback to group 12 when needed)
if ! printf "1\n13\n" | gmx hbond -s md.tpr -f md.xtc -num $ANALYSIS_DIR/hbond_protein_ligand.xvg; then
		printf "1\n12\n" | gmx hbond -s md.tpr -f md.xtc -num $ANALYSIS_DIR/hbond_protein_ligand.xvg
fi

# Energy summary (Potential, Total-Energy, Temperature)
printf "Potential\nTotal-Energy\nTemperature\n0\n" | gmx energy -f md.edr -o $ANALYSIS_DIR/energy_basic.xvg

# E/F: Gibbs landscape + 全部SVG
python3 "$WORK_DIR/AutoDL_GROMACS_scripts/plot_six_panels_from_xvg.py" \
	--rmsd $ANALYSIS_DIR/rmsd_backbone.xvg \
	--rmsf $ANALYSIS_DIR/rmsf_ca.xvg \
	--rg $ANALYSIS_DIR/rg_protein.xvg \
	--hbond $ANALYSIS_DIR/hbond_protein_ligand.xvg \
	--outdir $ANALYSIS_DIR \
	--prefix ${POSE}_md

# Docking-focused analysis (pose retention + interaction geometry)
printf "4\n13\n" | gmx rms -s md.tpr -f md.xtc -o $ANALYSIS_DIR/docking_ligand_rmsd_fit_protein.xvg -tu ns
gmx distance -s md.tpr -f md.xtc -oall $ANALYSIS_DIR/docking_protein_ligand_com_distance.xvg -select 'com of group "Protein" plus com of group "PIL"'
if ! printf "1\n4\n" | gmx mindist -s md.tpr -f md.xtc -n index.ndx -od $ANALYSIS_DIR/docking_protein_ligand_min_distance.xvg -on $ANALYSIS_DIR/docking_protein_ligand_contacts_04nm.xvg -d 0.4; then
	printf "1\n13\n" | gmx mindist -s md.tpr -f md.xtc -od $ANALYSIS_DIR/docking_protein_ligand_min_distance.xvg -on $ANALYSIS_DIR/docking_protein_ligand_contacts_04nm.xvg -d 0.4
fi

python3 "$WORK_DIR/AutoDL_GROMACS_scripts/plot_docking_analysis.py" \
	--ligand-rmsd $ANALYSIS_DIR/docking_ligand_rmsd_fit_protein.xvg \
	--com-distance $ANALYSIS_DIR/docking_protein_ligand_com_distance.xvg \
	--min-distance $ANALYSIS_DIR/docking_protein_ligand_min_distance.xvg \
	--contacts $ANALYSIS_DIR/docking_protein_ligand_contacts_04nm.xvg \
	--outdir $ANALYSIS_DIR \
	--prefix ${POSE}_md \
	--protein-name "$PROTEIN_NAME" \
	--ligand-name "$LIGAND_NAME"

# Uploaded docking-data analysis (if provided)
if [ -d "$WORK_DIR/docking/data" ]; then
	python3 "$WORK_DIR/AutoDL_GROMACS_scripts/plot_uploaded_docking_data.py" \
		--data-dir "$WORK_DIR/docking/data" \
		--outdir "$ANALYSIS_DIR" \
		--prefix ${POSE}_md
fi

# Detailed manuscript-style report (Word DOCX)
if ! python3 -c "import docx" >/dev/null 2>&1; then
	python3 -m pip install -q python-docx
fi

python3 "$WORK_DIR/AutoDL_GROMACS_scripts/generate_md_report_docx.py" \
	--analysis-dir $ANALYSIS_DIR \
	--output-docx $ANALYSIS_DIR/${POSE}_md_report.docx \
	--pose $POSE \
	--md-ns $MD_NS \
	--work-dir $WORK_DIR \
	--production-dir $OUTPUT_DIR \
	--protein-name "$PROTEIN_NAME" \
	--ligand-name "$LIGAND_NAME" \
	--ligand-resname "$LIGAND_RESNAME"

# Chinese-only report
python3 "$WORK_DIR/AutoDL_GROMACS_scripts/generate_md_report_docx_cn.py" \
	--analysis-dir $ANALYSIS_DIR \
	--output-docx $ANALYSIS_DIR/${POSE}_md_report_cn.docx \
	--pose $POSE \
	--md-ns $MD_NS \
	--work-dir $WORK_DIR \
	--production-dir $OUTPUT_DIR \
	--protein-name "$PROTEIN_NAME" \
	--ligand-name "$LIGAND_NAME" \
	--ligand-resname "$LIGAND_RESNAME"

echo "=========================================="
echo "MD完成!"
echo "时间: $(date)"
echo ""
echo "输出文件:"
ls -lh md.*
echo ""
echo "分析输出目录: $ANALYSIS_DIR"
echo "SVG图文件:"
ls -1 $ANALYSIS_DIR/*.svg
echo "Word报告:"
ls -1 $ANALYSIS_DIR/*.docx
echo "=========================================="
