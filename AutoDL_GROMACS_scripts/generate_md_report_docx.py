#!/usr/bin/env python3
import argparse
import csv
import re
from datetime import datetime
from pathlib import Path

import numpy as np


def to_float(text):
    if text is None:
        return np.nan
    s = str(text)
    m = re.search(r'-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?', s)
    return float(m.group(0)) if m else np.nan


def read_dict_csv(path: Path):
    with path.open() as f:
        return list(csv.DictReader(f))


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


def get_top_rmsf_residues(rmsf_data: np.ndarray, top_n: int = 5):
    resid = rmsf_data[:, 0].astype(int)
    rmsf_a = rmsf_data[:, 1] * 10.0
    order = np.argsort(rmsf_a)[::-1][:top_n]
    return [(int(resid[i]), float(rmsf_a[i])) for i in order]


def linear_trend(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 2:
        return 0.0
    p = np.polyfit(x, y, 1)
    return float(p[0])


def quality_statement(rmsd_last, rmsd_mean, rg_slope, hb_mean, rg_trend_reliable=True):
    comments = []
    if rmsd_last <= 3.5:
        comments.append('体系主链构象偏移处于常见稳定范围。')
    elif rmsd_last <= 5.0:
        comments.append('体系存在中等构象重排，但未见明显失稳迹象。')
    else:
        comments.append('体系构象偏移较大，建议结合轨迹可视化核查稳定性。')

    if not rg_trend_reliable:
        comments.append('当前轨迹时间较短，Rg趋势仅供参考，建议在更长生产段中再判断紧致性演化。')
    elif abs(rg_slope) < 0.02:
        comments.append('回转半径趋势平缓，整体紧致性较稳定。')
    elif rg_slope < 0:
        comments.append('回转半径呈下降趋势，体系可能趋于更紧致构象。')
    else:
        comments.append('回转半径呈上升趋势，提示体系可能逐步松散。')

    if hb_mean >= 1.0:
        comments.append('蛋白-配体氢键平均数量较好，提示结合相互作用持续存在。')
    elif hb_mean > 0:
        comments.append('蛋白-配体氢键间歇出现，结合主要由多种弱相互作用共同维持。')
    else:
        comments.append('未观察到稳定氢键，建议结合接触图/距离分析进一步判断。')

    return ' '.join(comments)


def main():
    parser = argparse.ArgumentParser(description='Generate publication-ready MD analysis report in DOCX format.')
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
    output_docx = Path(args.output_docx).resolve()
    production_dir = Path(args.production_dir).resolve()

    rmsd = read_xvg(analysis_dir / 'rmsd_backbone.xvg')
    rmsf = read_xvg(analysis_dir / 'rmsf_ca.xvg')
    rg = read_xvg(analysis_dir / 'rg_protein.xvg')
    hb = read_xvg(analysis_dir / 'hbond_protein_ligand.xvg')

    energy = None
    energy_file = analysis_dir / 'energy_basic.xvg'
    if energy_file.exists():
        energy = read_xvg(energy_file)

    em_mdp = parse_mdp(production_dir / 'em.mdp')
    nvt_mdp = parse_mdp(production_dir / 'nvt.mdp')
    npt_mdp = parse_mdp(production_dir / 'npt.mdp')
    md_mdp = parse_mdp(production_dir / 'md.mdp')

    rmsd_t, rmsd_a = rmsd[:, 0], rmsd[:, 1] * 10.0
    rmsf_res, rmsf_a = rmsf[:, 0], rmsf[:, 1] * 10.0
    rg_t, rg_a = rg[:, 0] / 1000.0, rg[:, 1] * 10.0
    hb_t, hb_n = hb[:, 0] / 1000.0, hb[:, 1]

    dock_ligand_rmsd_file = analysis_dir / 'docking_ligand_rmsd_fit_protein.xvg'
    dock_comdist_file = analysis_dir / 'docking_protein_ligand_com_distance.xvg'
    dock_mindist_file = analysis_dir / 'docking_protein_ligand_min_distance.xvg'
    dock_contacts_file = analysis_dir / 'docking_protein_ligand_contacts_04nm.xvg'

    docking_available = all([
        dock_ligand_rmsd_file.exists(),
        dock_comdist_file.exists(),
        dock_mindist_file.exists(),
        dock_contacts_file.exists(),
    ])

    if docking_available:
        dock_lr = read_xvg(dock_ligand_rmsd_file)
        dock_cd = read_xvg(dock_comdist_file)
        dock_md = read_xvg(dock_mindist_file)
        dock_ct = read_xvg(dock_contacts_file)

        dock_lr_a = dock_lr[:, 1] * 10.0
        dock_cd_a = dock_cd[:, 1] * 10.0
        dock_md_a = dock_md[:, 1] * 10.0
        dock_ct_n = dock_ct[:, 1]

        dock_lr_mean = float(np.mean(dock_lr_a))
        dock_lr_last = float(dock_lr_a[-1])
        dock_cd_mean = float(np.mean(dock_cd_a))
        dock_md_mean = float(np.mean(dock_md_a))
        dock_ct_mean = float(np.mean(dock_ct_n))
        dock_ct_occ = float(np.mean(dock_ct_n > 0) * 100.0)

    docking_data_dir = Path(args.work_dir).resolve() / 'docking' / 'data'
    uploaded_docking_available = docking_data_dir.exists()
    if uploaded_docking_available:
        bfe_file = docking_data_dir / 'binding_free_energy.csv'
        dr_file = docking_data_dir / 'docking_results.csv'
        hp_file = docking_data_dir / 'hbond_partners.csv'
        dc_file = docking_data_dir / 'dipeptide_comparison.csv'

        bfe_rows = read_dict_csv(bfe_file) if bfe_file.exists() else []
        dr_rows = read_dict_csv(dr_file) if dr_file.exists() else []
        hp_rows = read_dict_csv(hp_file) if hp_file.exists() else []
        dc_rows = read_dict_csv(dc_file) if dc_file.exists() else []

        docking_dg = np.nan
        docking_kd = np.nan
        docking_strength = ''
        for row in bfe_rows:
            key = str(row.get('参数', ''))
            val = str(row.get('数值', ''))
            if '结合自由能' in key:
                docking_dg = to_float(val)
            elif '解离常数' in key:
                docking_kd = to_float(val)
            elif '结合强度分类' in key:
                docking_strength = val

        catalytic_best = np.nan
        pocket2_best = np.nan
        if dr_rows:
            catalytic_vals = [to_float(r.get('CatalyticSite_Affinity_kcal_mol')) for r in dr_rows]
            pocket2_vals = [to_float(r.get('Pocket2_Affinity_kcal_mol')) for r in dr_rows]
            catalytic_best = float(np.nanmin(catalytic_vals)) if len(catalytic_vals) else np.nan
            pocket2_best = float(np.nanmin(pocket2_vals)) if len(pocket2_vals) else np.nan

        top_hbond_partner = ''
        top_hbond_occ = np.nan
        if hp_rows:
            partners = [(r.get('Residue', ''), to_float(r.get('Occupancy_Percent'))) for r in hp_rows]
            partners = [x for x in partners if x[0] != '']
            if partners:
                partners.sort(key=lambda x: (np.nan_to_num(x[1], nan=-1.0)), reverse=True)
                top_hbond_partner, top_hbond_occ = partners[0]

        proile_rank = None
        proile_dg = np.nan
        if dc_rows:
            for i, r in enumerate(sorted(dc_rows, key=lambda x: to_float(x.get('ΔG (kcal/mol)'))), start=1):
                if str(r.get('二肽', '')).strip().lower() == 'pro-ile':
                    proile_rank = i
                    proile_dg = to_float(r.get('ΔG (kcal/mol)'))
                    break

    rmsd_mean, rmsd_std, rmsd_last = float(np.mean(rmsd_a)), float(np.std(rmsd_a)), float(rmsd_a[-1])
    rg_mean, rg_std = float(np.mean(rg_a)), float(np.std(rg_a))
    rg_slope = linear_trend(rg_t, rg_a)
    rg_time_span_ns = float(rg_t[-1] - rg_t[0]) if len(rg_t) > 1 else 0.0
    rg_trend_reliable = rg_time_span_ns >= 5.0
    hb_mean, hb_max = float(np.mean(hb_n)), float(np.max(hb_n))
    hb_occ = float(np.mean(hb_n > 0) * 100.0)
    rmsf_top = get_top_rmsf_residues(rmsf, top_n=5)

    emtol = em_mdp.get('emtol', '1000.0')
    emsteps = em_mdp.get('nsteps', '50000')
    nvt_nsteps = nvt_mdp.get('nsteps', '50000')
    npt_nsteps = npt_mdp.get('nsteps', '50000')
    md_nsteps = md_mdp.get('nsteps', 'N/A')
    dt = md_mdp.get('dt', '0.002')
    tcoupl = md_mdp.get('tcoupl', 'V-rescale')
    pcoupl = md_mdp.get('pcoupl', 'Parrinello-Rahman')
    cutoff = md_mdp.get('cutoff-scheme', 'Verlet')
    coulomb = md_mdp.get('coulombtype', 'PME')

    verdict = quality_statement(rmsd_last, rmsd_mean, rg_slope, hb_mean, rg_trend_reliable=rg_trend_reliable)

    if hb_occ >= 50:
        binding_cn = '稳定结合'
        binding_en = 'stable binding'
    elif hb_occ >= 20:
        binding_cn = '中等稳定结合'
        binding_en = 'moderately stable binding'
    else:
        binding_cn = '弱结合/动态结合'
        binding_en = 'weak or highly dynamic binding'

    try:
        from docx import Document
        from docx.shared import Pt
        from docx.shared import Inches
    except Exception as exc:
        raise RuntimeError('python-docx is not available. Please install via: pip install python-docx') from exc

    doc = Document()
    system_name = f'{args.protein_name} - {args.ligand_name} ({args.ligand_resname})'
    title = doc.add_heading(f'MD Simulation Report - {args.pose}', level=0)
    title.alignment = 1

    doc.add_paragraph(f'Generated time: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}' )
    doc.add_paragraph(f'Work directory: {args.work_dir}')
    doc.add_paragraph(f'Production directory: {production_dir}')
    doc.add_paragraph(f'Simulation length: {args.md_ns:.1f} ns')
    doc.add_paragraph(f'System: {system_name}')

    doc.add_heading('1. Methods', level=1)
    doc.add_paragraph(
        f'Simulation workflow for the {args.protein_name}-{args.ligand_name} binding system followed '
        'GROMACS standard pipeline: solvation, ion neutralization, energy minimization (EM), '
        'NVT equilibration, NPT equilibration, and production MD.'
    )

    method_table = doc.add_table(rows=1, cols=2)
    method_table.style = 'Light List Accent 1'
    hdr = method_table.rows[0].cells
    hdr[0].text = 'Item'
    hdr[1].text = 'Setting'

    rows = [
        ('Protein target', args.protein_name),
        ('Ligand', args.ligand_name),
        ('Ligand residue name', args.ligand_resname),
        ('Integrator (production)', md_mdp.get('integrator', 'md')),
        ('Time step (ps)', dt),
        ('Production nsteps', md_nsteps),
        ('Production length (ns)', f'{args.md_ns:.1f}'),
        ('Thermostat', tcoupl),
        ('Barostat', pcoupl),
        ('Electrostatics', coulomb),
        ('Cutoff scheme', cutoff),
        ('EM emtol', emtol),
        ('EM nsteps', emsteps),
        ('NVT nsteps', nvt_nsteps),
        ('NPT nsteps', npt_nsteps),
    ]
    for k, v in rows:
        cells = method_table.add_row().cells
        cells[0].text = str(k)
        cells[1].text = str(v)

    doc.add_heading('2. Results', level=1)
    doc.add_paragraph(
        f'{args.protein_name} backbone RMSD averaged {rmsd_mean:.2f} Å (SD {rmsd_std:.2f} Å), with final value {rmsd_last:.2f} Å.'
    )
    if rg_trend_reliable:
        doc.add_paragraph(
            f'{args.protein_name} radius of gyration (Rg) averaged {rg_mean:.2f} Å (SD {rg_std:.2f} Å), trend slope {rg_slope:.4f} Å/ns.'
        )
    else:
        doc.add_paragraph(
            f'{args.protein_name} radius of gyration (Rg) averaged {rg_mean:.2f} Å (SD {rg_std:.2f} Å). '
            f'Trajectory span is {rg_time_span_ns:.3f} ns, so long-timescale Rg trend is not interpreted in this run.'
        )
    doc.add_paragraph(
        f'{args.protein_name}-{args.ligand_name} hydrogen bonds averaged {hb_mean:.2f} (max {hb_max:.0f}), occupancy {hb_occ:.1f}% of frames.'
    )

    top_str = ', '.join([f'Res {resid} ({val:.2f} Å)' for resid, val in rmsf_top])
    doc.add_paragraph(f'Top flexible residues by RMSF: {top_str}.')

    if energy is not None and energy.shape[1] >= 4:
        potential = energy[:, 1]
        total_energy = energy[:, 2]
        temperature = energy[:, 3]
        doc.add_paragraph(
            'Energy summary: '
            f'Temperature mean {np.mean(temperature):.2f} K; '
            f'Potential energy mean {np.mean(potential):.2f} kJ/mol; '
            f'Total energy mean {np.mean(total_energy):.2f} kJ/mol.'
        )

    doc.add_heading(f'2.1 Binding-focused Interpretation ({args.protein_name}-{args.ligand_name})', level=2)
    doc.add_paragraph(
        f'This section focuses on whether {args.ligand_name} remains stably associated with {args.protein_name}. '
        f'The primary evidence is hydrogen-bond persistence (occupancy {hb_occ:.1f}%) and its mean count ({hb_mean:.2f}). '
        'A higher occupancy with sustained RMSD/Rg stability supports persistent binding rather than transient encounter.'
    )
    if hb_occ >= 50:
        doc.add_paragraph(
            f'The {args.protein_name}-{args.ligand_name} interface shows strong persistence across the trajectory based on H-bond occupancy.'
        )
    elif hb_occ >= 20:
        doc.add_paragraph(
            f'The {args.protein_name}-{args.ligand_name} interface shows moderate persistence; binding appears intermittent but repeatedly recovered.'
        )
    else:
        doc.add_paragraph(
            f'The {args.protein_name}-{args.ligand_name} interface shows low H-bond persistence, suggesting weak or highly dynamic binding under current conditions.'
        )

    if docking_available:
        doc.add_heading('2.2 Docking-focused Pose Retention Analysis', level=2)
        doc.add_paragraph(
            f'To evaluate docking-pose retention during MD, we tracked ligand RMSD after protein-backbone fitting, '
            f'protein-ligand COM distance, minimum interatomic distance, and <=0.4 nm contact counts.'
        )
        doc.add_paragraph(
            f'Ligand pose RMSD: mean {dock_lr_mean:.2f} Å, final {dock_lr_last:.2f} Å; '
            f'COM distance: mean {dock_cd_mean:.2f} Å; minimum distance: mean {dock_md_mean:.2f} Å; '
            f'contact count: mean {dock_ct_mean:.2f}, occupancy {dock_ct_occ:.1f}%.'
        )
        if not uploaded_docking_available:
            doc.add_paragraph(
                'Original docking score files (e.g., vina output / pdbqt / dlg) are not present in the current workspace; '
                'therefore this section reports docking-pose retention and interfacial geometry consistency from MD trajectories.'
            )

    if uploaded_docking_available:
        doc.add_heading('2.3 Uploaded Docking Dataset Summary', level=2)
        if np.isfinite(docking_dg):
            doc.add_paragraph(
                f'Uploaded docking summary reports binding free energy ΔG = {docking_dg:.2f} kcal/mol '
                + (f'with estimated Kd ≈ {docking_kd:.2f} μM. ' if np.isfinite(docking_kd) else '. ')
                + (f'Binding strength class: {docking_strength}.' if docking_strength else '')
            )
        if np.isfinite(catalytic_best) and np.isfinite(pocket2_best):
            better_site = 'Catalytic Site' if catalytic_best < pocket2_best else 'Pocket2'
            doc.add_paragraph(
                f'Across ranked poses, best catalytic-site affinity is {catalytic_best:.2f} kcal/mol and best Pocket2 affinity is {pocket2_best:.2f} kcal/mol, '
                f'suggesting {better_site} as the stronger docking location in the uploaded dataset.'
            )
        if top_hbond_partner:
            doc.add_paragraph(
                f'Top docking H-bond partner residue is {top_hbond_partner} with occupancy {top_hbond_occ:.1f}%.'
            )
        if proile_rank is not None and np.isfinite(proile_dg):
            doc.add_paragraph(
                f'In uploaded dipeptide comparison, Pro-Ile ranks #{proile_rank} by affinity (ΔG = {proile_dg:.2f} kcal/mol).'
            )

    doc.add_heading('3. Interpretation for Manuscript', level=1)
    doc.add_paragraph(verdict)
    doc.add_paragraph(
        f'For manuscript writing of {args.protein_name}-{args.ligand_name} binding, report both central tendency '
        '(mean ± SD) and final-state values, and discuss convergence over time. For long production runs (e.g., 100 ns), '
        'recommend block-average analysis (0-20, 20-40, 40-60, 60-80, 80-100 ns) and replicate trajectories for robustness.'
    )

    doc.add_heading('4. Figure Files', level=1)
    svg_files = sorted(analysis_dir.glob('*.svg'))
    if svg_files:
        for svg in svg_files:
            doc.add_paragraph(str(svg.name), style='List Bullet')
    else:
        doc.add_paragraph('No SVG files found in analysis directory.')

    doc.add_heading('4.1 Embedded Figures (PNG)', level=2)
    png_files = sorted(analysis_dir.glob('*.png'))
    if png_files:
        for png in png_files:
            doc.add_paragraph(png.name)
            doc.add_picture(str(png), width=Inches(5.8))
    else:
        doc.add_paragraph('No PNG files found for embedding.')

    doc.add_heading('5. Data Files', level=1)
    for xvg_name in [
        'rmsd_backbone.xvg', 'rmsf_ca.xvg', 'rg_protein.xvg', 'hbond_protein_ligand.xvg', 'energy_basic.xvg',
        'docking_ligand_rmsd_fit_protein.xvg', 'docking_protein_ligand_com_distance.xvg',
        'docking_protein_ligand_min_distance.xvg', 'docking_protein_ligand_contacts_04nm.xvg'
    ]:
        p = analysis_dir / xvg_name
        if p.exists():
            doc.add_paragraph(str(p.name), style='List Bullet')
    if uploaded_docking_available:
        for csv_name in [
            'binding_free_energy.csv', 'docking_results.csv', 'energy_decomposition.csv',
            'hbond_partners.csv', 'contact_analysis.csv', 'dipeptide_comparison.csv',
            'md_simulation_summary.csv', 'rmsd_timeseries.csv'
        ]:
            p = docking_data_dir / csv_name
            if p.exists():
                doc.add_paragraph(str(p), style='List Bullet')

    doc.add_heading('6. Manuscript-ready Text Templates', level=1)

    doc.add_heading('6.1 中文模板（可直接修改后贴入论文）', level=2)
    doc.add_paragraph(
        f'在本研究中，我们针对 {args.protein_name} 与二肽配体 {args.ligand_name}（残基名：{args.ligand_resname}）构建复合体系并开展分子动力学模拟。'
        f'生产期总时长为 {args.md_ns:.1f} ns，采用 {md_mdp.get("integrator", "md")} 积分器、时间步长 {dt} ps，'
        f'温控方法为 {tcoupl}，压控方法为 {pcoupl}，静电相互作用采用 {coulomb}。'
    )
    doc.add_paragraph(
        f'轨迹分析显示，{args.protein_name} 主链 RMSD 平均为 {rmsd_mean:.2f} Å（SD {rmsd_std:.2f} Å），末帧为 {rmsd_last:.2f} Å；'
        f'Rg 平均为 {rg_mean:.2f} Å（SD {rg_std:.2f} Å）。'
        f'{args.protein_name}-{args.ligand_name} 氢键平均数量为 {hb_mean:.2f}，最大值为 {hb_max:.0f}，氢键占有率为 {hb_occ:.1f}%。'
    )
    doc.add_paragraph(
        '综合 RMSD、Rg 与氢键信息可见，该复合体系在当前模拟条件下表现出'
        '稳定（或中等稳定/动态波动）的结合特征。建议在更长时间尺度（如 100 ns 及以上）'
        '结合分段统计与重复模拟进一步验证结论稳健性。'
    )

    doc.add_heading('6.2 English Template (for manuscript draft)', level=2)
    doc.add_paragraph(
        f'In this study, molecular dynamics simulations were performed for the {args.protein_name}-{args.ligand_name} complex '
        f'(ligand residue name: {args.ligand_resname}). The production run lasted {args.md_ns:.1f} ns using '
        f'the {md_mdp.get("integrator", "md")} integrator with a time step of {dt} ps, '
        f'{tcoupl} thermostat, {pcoupl} barostat, and {coulomb} electrostatics.'
    )
    doc.add_paragraph(
        f'Trajectory analysis showed that the backbone RMSD of {args.protein_name} was {rmsd_mean:.2f} ± {rmsd_std:.2f} Å '
        f'(final value: {rmsd_last:.2f} Å), while the radius of gyration averaged {rg_mean:.2f} ± {rg_std:.2f} Å. '
        f'The {args.protein_name}-{args.ligand_name} interface exhibited an average of {hb_mean:.2f} hydrogen bonds '
        f'(maximum: {hb_max:.0f}) with a hydrogen-bond occupancy of {hb_occ:.1f}%.'
    )
    doc.add_paragraph(
        'Taken together, RMSD/Rg stability and interfacial hydrogen-bond persistence suggest '
        'a stable (or moderately stable, depending on trajectory length) binding mode under the current conditions. '
        'For publication-grade conclusions, longer simulations and replicate runs are recommended.'
    )

    doc.add_heading('6.3 一句话结论（中英文）', level=2)
    doc.add_paragraph(
        f'中文：基于当前轨迹，{args.protein_name}-{args.ligand_name} 复合物表现为{binding_cn}，'
        f'其主要证据为主链构象稳定（RMSD末值 {rmsd_last:.2f} Å）及界面氢键占有率（{hb_occ:.1f}%）。'
    )
    doc.add_paragraph(
        f'English: Based on the current trajectory, the {args.protein_name}-{args.ligand_name} complex shows '
        f'{binding_en}, supported by backbone conformational stability (final RMSD {rmsd_last:.2f} Å) '
        f'and interfacial hydrogen-bond occupancy ({hb_occ:.1f}%).'
    )

    doc.add_heading('6.4 图注模板（A-F）', level=2)
    cn_captions = [
        'A：蛋白主链RMSD随时间变化，反映体系整体构象稳定性。',
        'B：按残基统计的Cα原子RMSF，表征局部柔性差异。',
        'C：蛋白回转半径（Rg）随时间变化，评估体系紧致性演化。',
        f'D：{args.protein_name}-{args.ligand_name} 氢键数随时间变化，表征界面相互作用持续性。',
        'E：基于关键集体变量构建的二维Gibbs自由能景观，用于识别优势构象盆地。',
        'F：三维Gibbs自由能景观，展示构象空间的能量分布与势阱深度。',
    ]
    en_captions = [
        'A: Time evolution of backbone RMSD, indicating global conformational stability.',
        'B: Residue-wise Cα RMSF profile, characterizing local flexibility.',
        'C: Time evolution of protein radius of gyration (Rg), reflecting compactness changes.',
        f'D: Time evolution of {args.protein_name}-{args.ligand_name} hydrogen bonds, indicating interfacial persistence.',
        'E: Two-dimensional Gibbs free-energy landscape based on selected collective variables, highlighting dominant basins.',
        'F: Three-dimensional Gibbs free-energy landscape showing energetic topology and basin depth.',
    ]
    doc.add_paragraph('中文图注：')
    for line in cn_captions:
        doc.add_paragraph(line, style='List Bullet')
    doc.add_paragraph('English figure legends:')
    for line in en_captions:
        doc.add_paragraph(line, style='List Bullet')

    doc.add_heading('6.5 对接分析图注模板（D1-D4）', level=2)
    dock_cn = [
        f'D1：以{args.protein_name}骨架对齐后，{args.ligand_name} 的RMSD随时间变化，用于评估对接构象保持程度。',
        f'D2：{args.protein_name}-{args.ligand_name} 质心距离（COM）随时间变化，用于表征配体是否远离结合位点。',
        f'D3：{args.protein_name}-{args.ligand_name} 最小原子间距离随时间变化，反映界面几何贴合程度。',
        f'D4：{args.protein_name}-{args.ligand_name} 在0.4 nm截断下的接触数变化，反映结合接触保持性。',
    ]
    dock_en = [
        f'D1: Ligand RMSD over time after fitting each frame on {args.protein_name} backbone, indicating docking-pose retention.',
        f'D2: Time evolution of {args.protein_name}-{args.ligand_name} COM distance, indicating whether the ligand drifts away from the pocket.',
        f'D3: Time evolution of minimum atom-atom distance at the interface, reflecting geometric proximity.',
        f'D4: Number of protein-ligand contacts within 0.4 nm over time, indicating contact persistence.',
    ]
    doc.add_paragraph('中文图注（D1-D4）：')
    for line in dock_cn:
        doc.add_paragraph(line, style='List Bullet')
    doc.add_paragraph('English figure legends (D1-D4):')
    for line in dock_en:
        doc.add_paragraph(line, style='List Bullet')

    if uploaded_docking_available:
        doc.add_heading('6.6 上传对接数据图注模板（DK1-DK4）', level=2)
        dk_cn = [
            'DK1：不同对接位点与排序构象的结合能对比（Pocket2 vs Catalytic site）。',
            'DK2：不同二肽候选分子的对接自由能（ΔG）比较。',
            'DK3：关键氢键伙伴残基占有率统计。',
            'DK4：对接阶段/短程轨迹的蛋白与配体RMSD时间序列。',
        ]
        dk_en = [
            'DK1: Affinity comparison across ranked docking poses and sites (Pocket2 vs Catalytic site).',
            'DK2: Comparison of docking free energies (ΔG) among candidate dipeptides.',
            'DK3: Occupancy statistics of key hydrogen-bond partner residues.',
            'DK4: Protein and ligand RMSD time series from docking-stage trajectory/analysis.',
        ]
        doc.add_paragraph('中文图注（DK1-DK4）：')
        for line in dk_cn:
            doc.add_paragraph(line, style='List Bullet')
        doc.add_paragraph('English figure legends (DK1-DK4):')
        for line in dk_en:
            doc.add_paragraph(line, style='List Bullet')

    doc.save(output_docx)
    print(f'DOCX report saved: {output_docx}')


if __name__ == '__main__':
    main()
