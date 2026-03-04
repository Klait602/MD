#!/usr/bin/env python3
import argparse
import csv
import re
from datetime import datetime
from pathlib import Path

import numpy as np


def read_xvg(path: Path) -> np.ndarray:
    rows = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('@'):
                continue
            rows.append([float(x) for x in line.split()])
    if not rows:
        raise RuntimeError(f'文件无有效数值数据: {path}')
    return np.array(rows, dtype=float)


def parse_mdp(path: Path) -> dict:
    params = {}
    if not path.exists():
        return params
    with path.open() as handle:
        for line in handle:
            pure = line.split(';', 1)[0].strip()
            if not pure or '=' not in pure:
                continue
            key, val = [x.strip() for x in pure.split('=', 1)]
            params[key] = val
    return params


def to_float(text):
    if text is None:
        return np.nan
    s = str(text)
    m = re.search(r'-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?', s)
    return float(m.group(0)) if m else np.nan


def read_dict_csv(path: Path):
    with path.open() as f:
        return list(csv.DictReader(f))


def linear_trend(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 2:
        return 0.0
    return float(np.polyfit(x, y, 1)[0])


def top_rmsf_residues(rmsf: np.ndarray, top_n=5):
    resid = rmsf[:, 0].astype(int)
    vals = rmsf[:, 1] * 10.0
    idx = np.argsort(vals)[::-1][:top_n]
    return [(int(resid[i]), float(vals[i])) for i in idx]


def main():
    parser = argparse.ArgumentParser(description='生成纯中文版MD+对接综合Word报告')
    parser.add_argument('--analysis-dir', required=True)
    parser.add_argument('--output-docx', required=True)
    parser.add_argument('--pose', required=True)
    parser.add_argument('--md-ns', required=True, type=float)
    parser.add_argument('--work-dir', required=True)
    parser.add_argument('--production-dir', required=True)
    parser.add_argument('--protein-name', default='PDIA6')
    parser.add_argument('--ligand-name', default='Pro-Ile')
    parser.add_argument('--ligand-resname', default='PIL')
    args = parser.parse_args()

    analysis_dir = Path(args.analysis_dir).resolve()
    production_dir = Path(args.production_dir).resolve()
    work_dir = Path(args.work_dir).resolve()

    rmsd = read_xvg(analysis_dir / 'rmsd_backbone.xvg')
    rmsf = read_xvg(analysis_dir / 'rmsf_ca.xvg')
    rg = read_xvg(analysis_dir / 'rg_protein.xvg')
    hb = read_xvg(analysis_dir / 'hbond_protein_ligand.xvg')

    energy = None
    if (analysis_dir / 'energy_basic.xvg').exists():
        energy = read_xvg(analysis_dir / 'energy_basic.xvg')

    em_mdp = parse_mdp(production_dir / 'em.mdp')
    nvt_mdp = parse_mdp(production_dir / 'nvt.mdp')
    npt_mdp = parse_mdp(production_dir / 'npt.mdp')
    md_mdp = parse_mdp(production_dir / 'md.mdp')

    rmsd_a = rmsd[:, 1] * 10.0
    rg_t = rg[:, 0] / 1000.0
    rg_a = rg[:, 1] * 10.0
    hb_n = hb[:, 1]

    rmsd_mean, rmsd_std, rmsd_last = float(np.mean(rmsd_a)), float(np.std(rmsd_a)), float(rmsd_a[-1])
    rg_mean, rg_std = float(np.mean(rg_a)), float(np.std(rg_a))
    rg_slope = linear_trend(rg_t, rg_a)
    rg_span_ns = float(rg_t[-1] - rg_t[0]) if len(rg_t) > 1 else 0.0
    rg_reliable = rg_span_ns >= 5.0
    hb_mean, hb_max = float(np.mean(hb_n)), float(np.max(hb_n))
    hb_occ = float(np.mean(hb_n > 0) * 100.0)
    top_rmsf = top_rmsf_residues(rmsf, 5)

    # MD中的“对接构象保持性”指标
    docking_md_available = all([
        (analysis_dir / 'docking_ligand_rmsd_fit_protein.xvg').exists(),
        (analysis_dir / 'docking_protein_ligand_com_distance.xvg').exists(),
        (analysis_dir / 'docking_protein_ligand_min_distance.xvg').exists(),
        (analysis_dir / 'docking_protein_ligand_contacts_04nm.xvg').exists(),
    ])

    if docking_md_available:
        d_lr = read_xvg(analysis_dir / 'docking_ligand_rmsd_fit_protein.xvg')
        d_cd = read_xvg(analysis_dir / 'docking_protein_ligand_com_distance.xvg')
        d_md = read_xvg(analysis_dir / 'docking_protein_ligand_min_distance.xvg')
        d_ct = read_xvg(analysis_dir / 'docking_protein_ligand_contacts_04nm.xvg')
        d_lr_mean, d_lr_last = float(np.mean(d_lr[:, 1] * 10.0)), float(d_lr[:, 1][-1] * 10.0)
        d_cd_mean = float(np.mean(d_cd[:, 1] * 10.0))
        d_md_mean = float(np.mean(d_md[:, 1] * 10.0))
        d_ct_mean = float(np.mean(d_ct[:, 1]))
        d_ct_occ = float(np.mean(d_ct[:, 1] > 0) * 100.0)

    # 上传的原始对接CSV
    docking_data_dir = work_dir / 'docking' / 'data'
    uploaded_docking_available = docking_data_dir.exists()
    if uploaded_docking_available:
        bfe_rows = read_dict_csv(docking_data_dir / 'binding_free_energy.csv') if (docking_data_dir / 'binding_free_energy.csv').exists() else []
        dr_rows = read_dict_csv(docking_data_dir / 'docking_results.csv') if (docking_data_dir / 'docking_results.csv').exists() else []
        hp_rows = read_dict_csv(docking_data_dir / 'hbond_partners.csv') if (docking_data_dir / 'hbond_partners.csv').exists() else []
        dc_rows = read_dict_csv(docking_data_dir / 'dipeptide_comparison.csv') if (docking_data_dir / 'dipeptide_comparison.csv').exists() else []

        docking_dg = np.nan
        docking_kd = np.nan
        docking_strength = ''
        for row in bfe_rows:
            if '结合自由能' in str(row.get('参数', '')):
                docking_dg = to_float(row.get('数值'))
            elif '解离常数' in str(row.get('参数', '')):
                docking_kd = to_float(row.get('数值'))
            elif '结合强度分类' in str(row.get('参数', '')):
                docking_strength = str(row.get('数值', ''))

        catalytic_best = np.nan
        pocket2_best = np.nan
        if dr_rows:
            catalytic_best = float(np.nanmin([to_float(r.get('CatalyticSite_Affinity_kcal_mol')) for r in dr_rows]))
            pocket2_best = float(np.nanmin([to_float(r.get('Pocket2_Affinity_kcal_mol')) for r in dr_rows]))

        top_hbond_partner = ''
        top_hbond_occ = np.nan
        if hp_rows:
            pairs = [(str(r.get('Residue', '')), to_float(r.get('Occupancy_Percent'))) for r in hp_rows]
            pairs = [x for x in pairs if x[0]]
            if pairs:
                pairs.sort(key=lambda x: np.nan_to_num(x[1], nan=-1.0), reverse=True)
                top_hbond_partner, top_hbond_occ = pairs[0]

        proile_rank = None
        proile_dg = np.nan
        if dc_rows:
            sorted_rows = sorted(dc_rows, key=lambda x: to_float(x.get('ΔG (kcal/mol)')))
            for i, r in enumerate(sorted_rows, start=1):
                if str(r.get('二肽', '')).strip().lower() == 'pro-ile':
                    proile_rank = i
                    proile_dg = to_float(r.get('ΔG (kcal/mol)'))
                    break

    try:
        from docx import Document
        from docx.shared import Inches
    except Exception as exc:
        raise RuntimeError('缺少python-docx，请先安装: pip install python-docx') from exc

    doc = Document()
    title = doc.add_heading(f'分子动力学与分子对接综合分析报告（纯中文）- {args.pose}', level=0)
    title.alignment = 1

    doc.add_paragraph(f'生成时间：{datetime.now().strftime("%Y-%m-%d %H:%M:%S")}')
    doc.add_paragraph(f'体系：{args.protein_name} - {args.ligand_name}（{args.ligand_resname}）')
    doc.add_paragraph(f'生产期时长：{args.md_ns:.1f} ns')
    doc.add_paragraph(f'工作目录：{work_dir}')
    doc.add_paragraph(f'生产目录：{production_dir}')

    doc.add_heading('1 方法与参数', level=1)
    doc.add_paragraph('流程：溶剂化→加离子→能量最小化（EM）→NVT平衡→NPT平衡→生产期MD→轨迹/对接综合分析。')
    tbl = doc.add_table(rows=1, cols=2)
    tbl.style = 'Light List Accent 1'
    tbl.rows[0].cells[0].text = '参数项'
    tbl.rows[0].cells[1].text = '取值'
    rows = [
        ('积分器', md_mdp.get('integrator', 'md')),
        ('时间步长(ps)', md_mdp.get('dt', '0.002')),
        ('生产步数', md_mdp.get('nsteps', 'N/A')),
        ('温控', md_mdp.get('tcoupl', 'V-rescale')),
        ('压控', md_mdp.get('pcoupl', 'Parrinello-Rahman')),
        ('静电处理', md_mdp.get('coulombtype', 'PME')),
        ('EM收敛阈值', em_mdp.get('emtol', '1000.0')),
        ('NVT步数', nvt_mdp.get('nsteps', '50000')),
        ('NPT步数', npt_mdp.get('nsteps', '50000')),
    ]
    for k, v in rows:
        c = tbl.add_row().cells
        c[0].text = str(k)
        c[1].text = str(v)

    doc.add_heading('2 MD结果', level=1)
    doc.add_paragraph(f'主链RMSD：平均 {rmsd_mean:.2f} Å，标准差 {rmsd_std:.2f} Å，末帧 {rmsd_last:.2f} Å。')
    if rg_reliable:
        doc.add_paragraph(f'回转半径Rg：平均 {rg_mean:.2f} Å，标准差 {rg_std:.2f} Å，趋势斜率 {rg_slope:.4f} Å/ns。')
    else:
        doc.add_paragraph(f'回转半径Rg：平均 {rg_mean:.2f} Å，标准差 {rg_std:.2f} Å。当前轨迹仅 {rg_span_ns:.3f} ns，暂不做长时趋势判定。')
    doc.add_paragraph(f'蛋白-配体氢键：平均 {hb_mean:.2f}，最大 {hb_max:.0f}，占有率 {hb_occ:.1f}%。')
    doc.add_paragraph('高柔性残基（RMSF前5）：' + '，'.join([f'Res{r}({v:.2f}Å)' for r, v in top_rmsf]))

    if energy is not None and energy.shape[1] >= 4:
        pot, tot, temp = energy[:, 1], energy[:, 2], energy[:, 3]
        doc.add_paragraph(f'能量统计：温度均值 {np.mean(temp):.2f} K；势能均值 {np.mean(pot):.2f} kJ/mol；总能均值 {np.mean(tot):.2f} kJ/mol。')

    if docking_md_available:
        doc.add_heading('3 基于MD的对接构象保持性分析', level=1)
        doc.add_paragraph(
            f'对接构象保持指标：配体RMSD（蛋白对齐后）均值 {d_lr_mean:.2f} Å，末帧 {d_lr_last:.2f} Å；'
            f'质心距离均值 {d_cd_mean:.2f} Å；最小原子距离均值 {d_md_mean:.2f} Å；'
            f'0.4 nm接触数均值 {d_ct_mean:.2f}，接触占有率 {d_ct_occ:.1f}%。'
        )

    if uploaded_docking_available:
        doc.add_heading('4 上传原始对接数据总结', level=1)
        if np.isfinite(docking_dg):
            text = f'上传数据给出的结合自由能 ΔG = {docking_dg:.2f} kcal/mol。'
            if np.isfinite(docking_kd):
                text += f' 估算解离常数 Kd ≈ {docking_kd:.2f} μM。'
            if docking_strength:
                text += f' 结合强度分类：{docking_strength}。'
            doc.add_paragraph(text)
        if np.isfinite(catalytic_best) and np.isfinite(pocket2_best):
            better = '催化位点' if catalytic_best < pocket2_best else 'Pocket2位点'
            doc.add_paragraph(f'对接位点评分：催化位点最佳 {catalytic_best:.2f} kcal/mol，Pocket2最佳 {pocket2_best:.2f} kcal/mol，较优位点为：{better}。')
        if top_hbond_partner:
            doc.add_paragraph(f'上传对接数据中，氢键关键伙伴残基为 {top_hbond_partner}（占有率 {top_hbond_occ:.1f}%）。')
        if proile_rank is not None and np.isfinite(proile_dg):
            doc.add_paragraph(f'在二肽比较中，Pro-Ile 的排名为第 {proile_rank}，对应 ΔG = {proile_dg:.2f} kcal/mol。')

    doc.add_heading('5 论文可用结论（中文）', level=1)
    if hb_occ >= 50:
        bind_level = '稳定结合'
    elif hb_occ >= 20:
        bind_level = '中等稳定结合'
    else:
        bind_level = '弱结合/动态结合'
    doc.add_paragraph(
        f'基于当前轨迹，{args.protein_name}-{args.ligand_name} 复合物表现为{bind_level}。'
        f'主要证据为主链构象稳定（RMSD末值 {rmsd_last:.2f} Å）及界面相互作用保持（氢键占有率 {hb_occ:.1f}%）。'
    )

    doc.add_heading('6 图注模板（中文）', level=1)
    legends = [
        'A：蛋白主链RMSD随时间变化。',
        'B：按残基统计的Cα RMSF分布。',
        'C：蛋白回转半径（Rg）随时间变化。',
        'D：蛋白-配体氢键数随时间变化。',
        'E：二维Gibbs自由能景观。',
        'F：三维Gibbs自由能景观。',
        'D1：蛋白对齐后配体RMSD（对接构象保持性）。',
        'D2：蛋白-配体质心距离。',
        'D3：蛋白-配体最小原子距离。',
        'D4：0.4 nm阈值下蛋白-配体接触数。',
        'DK1：不同位点与排序构象的对接打分对比。',
        'DK2：不同二肽候选分子的对接ΔG对比。',
        'DK3：关键氢键伙伴残基占有率统计。',
        'DK4：上传对接阶段RMSD时间序列。',
    ]
    for line in legends:
        doc.add_paragraph(line, style='List Bullet')

    doc.add_heading('7 附件文件清单', level=1)
    for p in sorted(analysis_dir.glob('*.svg')):
        doc.add_paragraph(p.name, style='List Bullet')
    for p in sorted(analysis_dir.glob('*.csv')):
        doc.add_paragraph(p.name, style='List Bullet')

    png_files = sorted(analysis_dir.glob('*.png'))
    if png_files:
        doc.add_heading('8 图件预览（PNG）', level=1)
        for p in png_files:
            doc.add_paragraph(p.name)
            doc.add_picture(str(p), width=Inches(5.8))

    output = Path(args.output_docx).resolve()
    doc.save(output)
    print(f'纯中文版报告已生成: {output}')


if __name__ == '__main__':
    main()
