#!/bin/bash
# 短test脚本 - 用于验证体系是否正确
# 运行时间: 约5-10分钟
# 使用方式: ./run_short_test.sh pose1

set -e  # 遇到错误立即退出

# 避免环境变量和命令行线程数不一致导致 mdrun 退出
export OMP_NUM_THREADS=4

POSE=${1:-pose1}
WORK_DIR="${WORK_DIR:-/root/PDIA6_MD}"
INPUT_DIR="$WORK_DIR/inputs/$POSE"
OUTPUT_DIR="$WORK_DIR/outputs/$POSE/test"
LOG_DIR="$WORK_DIR/logs"

mkdir -p $OUTPUT_DIR $LOG_DIR
cd $OUTPUT_DIR

echo "=========================================="
echo "开始短Test: $POSE"
echo "时间: $(date)"
echo "工作目录: $OUTPUT_DIR"
echo "=========================================="

# Step 1: 复制输入文件
echo "[Step 1/6] 复制输入文件..."
cp $INPUT_DIR/*.itp . 2>/dev/null || true
cp $INPUT_DIR/*.gro . 2>/dev/null || true
cp $INPUT_DIR/*.top . 2>/dev/null || true
cp $INPUT_DIR/*.ndx . 2>/dev/null || true
cp $INPUT_DIR/*.mdp . 2>/dev/null || true

# 检查必要文件
for f in system.gro topol.top; do
    if [ ! -f "$f" ]; then
        echo "❌ 错误: 缺少文件 $f"
        exit 1
    fi
done
echo "✓ 输入文件就绪"

# Step 2: 设置盒子
echo "[Step 2/6] 设置盒子..."
gmx editconf -f system.gro -o box.gro -c -d 1.0 -bt cubic 2>&1 | tee $LOG_DIR/editconf.log
if [ ! -f "box.gro" ]; then echo "❌ editconf失败"; exit 1; fi
echo "✓ 盒子设置完成"

# Step 3: 溶剂化
echo "[Step 3/6] 溶剂化..."
gmx solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top 2>&1 | tee $LOG_DIR/solvate.log
if [ ! -f "solv.gro" ]; then echo "❌ solvate失败"; exit 1; fi
echo "✓ 溶剂化完成"

# Step 4: 添加离子
echo "[Step 4/6] 添加离子..."

# 创建ions.mdp (如果不存在)
if [ ! -f "ions.mdp" ]; then
cat > ions.mdp << 'MDPEOF'
integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 50000
nstlist     = 1
cutoff-scheme = Verlet
ns_type     = grid
coulombtype = cutoff
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
MDPEOF
fi

gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 10 2>&1 | tee $LOG_DIR/grompp_ions.log
if [ ! -f "ions.tpr" ]; then echo "❌ grompp ions失败"; exit 1; fi

echo "SOL" | gmx genion -s ions.tpr -o ions.gro -p topol.top -pname NA -nname CL -neutral 2>&1 | tee $LOG_DIR/genion.log
if [ ! -f "ions.gro" ]; then echo "❌ genion失败"; exit 1; fi
echo "✓ 离子添加完成"

# Step 5: 能量最小化
echo "[Step 5/6] 能量最小化..."

# 创建em.mdp (如果不存在)
if [ ! -f "em.mdp" ]; then
cat > em.mdp << 'MDPEOF'
integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 5000
nstlist     = 1
cutoff-scheme = Verlet
ns_type     = grid
coulombtype = PME
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
MDPEOF
fi

gmx grompp -f em.mdp -c ions.gro -p topol.top -o em.tpr -maxwarn 10 2>&1 | tee $LOG_DIR/grompp_em.log
if [ ! -f "em.tpr" ]; then echo "❌ grompp em失败"; exit 1; fi

gmx mdrun -v -deffnm em -ntmpi 1 -ntomp $OMP_NUM_THREADS 2>&1 | tee $LOG_DIR/mdrun_em.log
if [ ! -f "em.gro" ]; then echo "❌ mdrun em失败"; exit 1; fi
echo "✓ 能量最小化完成"

# Step 6: 短NVT (1ps)
echo "[Step 6/6] 短NVT平衡 (1ps)..."

cat > nvt_short.mdp << 'MDPEOF'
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
MDPEOF

gmx grompp -f nvt_short.mdp -c em.gro -r em.gro -p topol.top -o nvt_short.tpr -maxwarn 10 2>&1 | tee $LOG_DIR/grompp_nvt.log
if [ ! -f "nvt_short.tpr" ]; then echo "❌ grompp nvt失败"; exit 1; fi

gmx mdrun -v -deffnm nvt_short -ntmpi 1 -ntomp $OMP_NUM_THREADS 2>&1 | tee $LOG_DIR/mdrun_nvt.log

echo "=========================================="
if [ -f "nvt_short.gro" ]; then
    echo "✅ 短Test成功!"
    echo "体系可以正常运行MD"
    echo ""
    echo "输出文件:"
    ls -lh *.gro
    echo ""
    echo "下一步: 运行正式MD"
    echo "  ./run_full_md.sh $POSE"
else
    echo "❌ 短Test失败!"
    echo "请检查日志文件: $LOG_DIR/"
    exit 1
fi
echo "时间: $(date)"
echo "=========================================="
