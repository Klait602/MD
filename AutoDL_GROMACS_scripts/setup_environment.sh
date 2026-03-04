#!/bin/bash
# AutoDL环境设置脚本
# 运行一次即可

echo "=========================================="
echo "设置PDIA6 MD环境"
echo "=========================================="

# 创建目录结构
WORK_DIR="/root/PDIA6_MD"
mkdir -p $WORK_DIR/{inputs,scripts,outputs,logs}
mkdir -p $WORK_DIR/inputs/{pose1,pose2,pose3}

echo "✓ 目录结构已创建"

# 检查GROMACS
if command -v gmx &> /dev/null; then
    echo "✓ GROMACS已安装: $(gmx --version 2>&1 | head -1)"
else
    echo "⚠ GROMACS未安装，正在安装..."
    conda install -c conda-forge gromacs -y
fi

# 安装Python依赖
echo "安装Python依赖..."
pip install numpy pandas matplotlib MDAnalysis scipy -q

echo "✓ Python依赖已安装"

# 检查GPU
if command -v nvidia-smi &> /dev/null; then
    echo "✓ GPU信息:"
    nvidia-smi --query-gpu=name,memory.total --format=csv
else
    echo "⚠ 未检测到GPU"
fi

echo ""
echo "=========================================="
echo "设置完成!"
echo ""
echo "下一步:"
echo "1. 上传输入文件到 $WORK_DIR/inputs/pose1/"
echo "2. 运行短test: ./run_short_test.sh pose1"
echo "=========================================="
