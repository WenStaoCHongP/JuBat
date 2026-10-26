"""Render a source-based PyECN/JuBat comparison; no simulation is performed.

Run with Python >= 3.11, matplotlib and Pillow. Inputs are the captured sources
beside the outputs, so re-rendering does not silently use a changed checkout.
"""
from pathlib import Path
import csv
import hashlib
import json
import re
import tomllib
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Rectangle, FancyBboxPatch
from PIL import Image

OUT = Path(__file__).resolve().parent / 'output' / Path(__file__).stem
SRC = OUT / 'sources'
PY = SRC / 'PyECN' / 'pyecn'
JB = SRC / 'JuBat'
PY_SHA = '32540fe0819bfc4d099bcd601d1ab0625cb524a3'
JB_SHA = 'e204f97aecc4a4b340bf9efef3ad808f08011aa2'
DATE = '2026-10-26'
BLUE, ORANGE, PURPLE = '#12628A', '#985000', '#654A91'
INK, MUTED, LINE = '#192F43', '#526678', '#D2DCE4'
plt.rcParams.update({'font.family': 'Microsoft YaHei', 'font.size': 11,
                     'axes.unicode_minus': False, 'svg.fonttype': 'none',
                     'pdf.fonttype': 42, 'figure.facecolor': 'white'})


def read_toml(path):
    return tomllib.loads(path.read_text(encoding='utf-8'))


def literal(text, key):
    """Read this snapshot's scalar literal or literal/literal; reject other code."""
    pattern = rf'^\s*{re.escape(key)}\s*=\s*([^#\n]+)'
    found = re.findall(pattern, text, re.M)
    if len(found) != 1:
        raise ValueError(f'Expected one scalar assignment: {key}: {found}')
    expression = found[0].strip()
    number = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'
    if not re.fullmatch(rf'{number}(?:\s*/\s*{number})?', expression):
        raise ValueError(f'Unsupported scalar expression: {key} = {expression}')
    parts = [float(v) for v in expression.split('/')]
    return parts[0] if len(parts) == 1 else parts[0] / parts[1]


def first_lut(filename):
    with (PY / 'Input_LUTs' / 'Cylindrical_Cell1' / filename).open(encoding='utf-8', newline='') as f:
        return {key: float(value) for key, value in next(csv.DictReader(f)).items()}


def text(ax, x, y, value, size=11, color=INK, **kwargs):
    return ax.text(x, y, value, fontsize=size, color=color, va='top', **kwargs)


def table(ax, headers, rows, widths, fontsize=11, header_colors=None):
    ax.axis('off')
    t = ax.table(cellText=rows, colLabels=headers, colWidths=widths,
                 cellLoc='left', loc='center', bbox=[0, 0, 1, 1])
    t.auto_set_font_size(False)
    t.set_fontsize(fontsize)
    for (row, col), cell in t.get_celld().items():
        cell.set_edgecolor(LINE)
        cell.set_linewidth(.6)
        cell.PAD = .055
        cell.get_text().set_color(INK)
        if row == 0:
            cell.set_facecolor(INK if header_colors is None else header_colors[col])
            cell.get_text().set_color('white')
            cell.get_text().set_weight('bold')
        else:
            cell.set_facecolor('#F1F5F8' if row % 2 else 'white')
            if col == 0:
                cell.get_text().set_weight('bold')
    return t


def arrow(ax, start, end, color):
    ax.annotate('', xy=end, xytext=start,
                arrowprops={'arrowstyle': '-|>', 'color': color, 'lw': 1.6})


def boundary_panel(fig, rect, title, color, mode):
    ax = fig.add_axes(rect)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis('off')
    ax.add_patch(FancyBboxPatch((.005, .005), .99, .99,
                              boxstyle='round,pad=0,rounding_size=.02',
                              facecolor='#F5F8FA', edgecolor=LINE))
    text(ax, .045, .96, title, 14, color, weight='bold')
    if mode in ('all', 'base'):
        ax.add_patch(Rectangle((.09, .36), .29, .36, fc='#E1E9ED', ec=color, lw=1.4))
        for y in (.36, .72):
            ax.add_patch(Ellipse((.235, y), .29, .10, fc='#E1E9ED', ec=color, lw=1.4))
        ax.add_patch(Ellipse((.235, .72), .05, .023, fc='white', ec=color))
        text(ax, .13, .55, '三维\n卷芯＋壳体', 10, color)
        if mode == 'all':
            for y in (.43, .60):
                arrow(ax, (.38, y), (.45, y), color)
                arrow(ax, (.09, y), (.025, y), color)
            arrow(ax, (.235, .78), (.235, .86), color)
            arrow(ax, (.235, .30), (.235, .24), color)
            text(ax, .49, .78, '壳体侧面、顶面、底面\n全表面对流\nh = 30 W/(m²·K)\nT∞ = 298.15 K', 11)
            text(ax, .045, .19, '核心：SepAir，n_air = 0.5\n显式壳体；常规极耳连接', 10, MUTED)
        else:
            ax.plot([.06, .41], [.29, .29], color=color, lw=4)
            arrow(ax, (.235, .36), (.235, .29), color)
            text(ax, .49, .78, '壳体底面定温\nT底 = 298.15 K\n侧面、顶面绝热\n无极耳连接', 11)
            text(ax, .045, .19, 'BaseCoolCond；不是全表面对流\n核心同为 SepAir；显式壳体', 10, MUTED)
    else:
        # Aspect-correct circle in a dedicated square inset.
        inset = ax.inset_axes([.04, .36, .38, .43])
        inset.set_aspect('equal')
        inset.set(xlim=(-1.3, 1.3), ylim=(-1.3, 1.3))
        inset.axis('off')
        for radius in (1.0, .75, .5, .22):
            inset.add_patch(Circle((0, 0), radius, fill=False, ec=color, lw=1.1))
        arrow(inset, (1, 0), (1.3, 0), color)
        arrow(inset, (-1, 0), (-1.3, 0), color)
        text(ax, .49, .78, '二维横截面\n外圈对流 h = 10\n两端面等效项 2h/H\n无独立轴向温度场', 11)
        text(ax, .045, .31, 'h 单位：W/(m²·K)；T∞ = 298.15 K', 10, color)
        text(ax, .045, .19, '内圈：自然零热流（装配路径推断）\n无显式壳体；cool_method = surface', 10, MUTED)
    return ax


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    a = read_toml(PY / 'cylindrical.toml')
    b = read_toml(PY / 'Examples' / 'cylindrical_tabless_Fig_3.toml')
    jtext = (JB / 'src/parameters/Jellyroll.jl').read_text(encoding='utf-8')
    j = lambda key: literal(jtext, key)
    materials = []
    for label, p, prefix in [('正极 PE', 'ca', 'PE'), ('负极 NE', 'an', 'NE'),
                              ('隔膜 SP', 'sep', 'SP'), ('铝箔 PCC', 'Al', 'PCC'),
                              ('铜箔 NCC', 'Cu', 'NCC')]:
        row = {'material': label, 'pyecn_key': p, 'jubat_key': prefix}
        for key, unit, pyvalue, jvalue in [
            ('thickness', 'µm', a['cell']['geometry'][f'delta_{p}_real'] * 1e6, j(prefix+'.thickness') * 1e6),
            ('conductivity', 'W/(m K)', a['cell']['thermal'][f'Conductivity_{p}'], j(prefix+'.lambda')),
            ('density', 'kg/m³', a['cell']['physical'][f'Density_{p}'], j(prefix+'.rho')),
            ('specific_heat', 'J/(kg K)', a['cell']['thermal'][f'Specific_heat_capacity_{p}'], j(prefix+'.heat_Q'))]:
            row[key] = {'unit': unit, 'PyECN': pyvalue, 'JuBat': jvalue}
        materials.append(row)
    # A common complete-repeat calculation for comparison only; not a run result.
    # Each coating and separator occurs twice, each metal foil once.
    aggregate = {}
    for model in ('PyECN', 'JuBat'):
        weights = [2, 2, 2, 1, 1]
        d = [row['thickness'][model] * w for row, w in zip(materials, weights)]
        k = [row['conductivity'][model] for row in materials]
        rho = [row['density'][model] for row in materials]
        cp = [row['specific_heat'][model] for row in materials]
        aggregate[model] = {
            'repeat_um': sum(d),
            'k_radial_W_mK': sum(d) / sum(di/ki for di, ki in zip(d, k)),
            'k_inplane_W_mK': sum(di*ki for di, ki in zip(d, k))/sum(d),
            'density_kg_m3': sum(di*ri for di, ri in zip(d, rho))/sum(d),
            'cp_J_kgK': sum(di*ri*ci for di, ri, ci in zip(d, rho, cp))/sum(di*ri for di, ri in zip(d, rho)),
        }
    soc_n = (j('NE.cs0')/j('NE.cs_max')-j('NE.theta_0'))/(j('NE.theta_100')-j('NE.theta_0'))
    soc_p = (j('PE.cs0')/j('PE.cs_max')-j('PE.theta_0'))/(j('PE.theta_100')-j('PE.theta_0'))
    rows = [
        ['电模型 / 热维度', '3 RC 等效电路网络 / 三维', '3 RC 等效电路网络 / 三维', '多 SPMe 并联 / 二维横截面 FEM'],
        ['容量；1 C 电流', '18000 C = 5 Ah；5 A', '97452 C = 27.07 Ah；27.07 A', '5 Ah；5 A'],
        ['初态 SOC', '100%', '100%', f'浓度初始化；约 {soc_n*100:.3f}%¹'],
        ['初温 / 环境温度', '298.15 / 298.15 K', '298.15 / 298.15 K', '298.15 / 298.15 K'],
        ['电压窗口（配置）', '2.7–4.2 V', '2.7–4.2 V', '2.5–4.2 V（参数默认上限 4.3）'],
        ['几何', '芯半径 1.92 mm；nstack_real=22', '芯半径 1.92 mm；nstack_real=53', '内半径 1.92 mm；外径 20.3 mm'],
        ['卷芯高度 / 壳体高度', '65 / 70 mm', '75 / 80 mm', '65 mm / 无显式壳体'],
        ['极耳电边界', '局部正、负极耳节点', '顶部 Al / 底部 Cu 全节点', '正 15π / 负 44π 位置'],
        ['集流体 σ：Al / Cu', '3.5×10⁷ / 6.0×10⁷ S/m', '3.5×10⁷ / 6.0×10⁷ S/m', '3.55×10⁷ / 5.96×10⁷ S/m'],
        ['耗散热 / 熵热', 'R0、RC、集流体损耗 / 查表', 'R0、RC、集流体损耗 / 查表', '反应、欧姆等热 / 两极 dU/dT=0'],
        ['时间设置²', 'dt=1 s；名义 3600 s', 'dt=1 s；代码覆盖为 3334 步', '60 s；自适应 dt=0.5–10 s'],
    ]
    material_rows = []
    for row in materials:
        material_rows.append([row['material']] + [
            f"{row[key]['PyECN']:g}  /  {row[key]['JuBat']:g}"
            for key in ('thickness', 'conductivity', 'density', 'specific_heat')])
    fig = plt.figure(figsize=(17, 16.5))
    fig.text(.04, .97, '圆柱电池｜边界条件与电热参数对照', color=INK, fontsize=25, weight='bold', va='top')
    fig.text(.04, .936, '源码配置核对 · PyECN 普通圆柱 / Fig. 3 无极耳示例 / JuBat Jellyroll + testexample.jl', color=MUTED, fontsize=12)
    fig.text(.04, .910, 'A  热边界与建模范围', fontsize=14, color=INK, weight='bold')
    boundary_panel(fig, [.04, .684, .298, .215], 'PyECN · 普通圆柱 [P1]', BLUE, 'all')
    boundary_panel(fig, [.351, .684, .298, .215], 'PyECN · Fig. 3 / 4680 [P2]', PURPLE, 'base')
    boundary_panel(fig, [.662, .684, .298, .215], 'JuBat · Jellyroll [J1–J3]', ORANGE, 'jubat')
    fig.text(.04, .662, 'B  电模型、工况与几何', fontsize=14, color=INK, weight='bold')
    conditions_table = table(fig.add_axes([.04, .367, .92, .282]),
          ['项目', 'PyECN 普通圆柱', 'PyECN Fig. 3', 'JuBat 当前例程'], rows,
          [.18, .26, .26, .30], 10.4, [INK, BLUE, PURPLE, ORANGE])
    fig.text(.04, .344, 'C  层材料参数：每格按 PyECN / JuBat 排列（PyECN 两配置的本表参数相同）', fontsize=13, color=INK, weight='bold')
    material_table = table(fig.add_axes([.04, .193, .92, .137]),
          ['材料', '层厚 / µm', '热导率 / W/(m·K)', '密度 / kg/m³', '比热容 / J/(kg·K)'],
          material_rows, [.14, .19, .23, .22, .22], 11.5)
    fig.text(.04, .170, '先对齐的差异', fontsize=13, color=INK, weight='bold', va='top')
    fig.text(.04, .145,
             '① 三维壳体散热与二维等效端面项不能直接等同。  ② 熵热、初始 SOC、电压窗口和时长尚未统一。\n'
             '③ 负极 k：1.58 → 4.058；铜箔厚度：27 → 12 µm。  ④ ECN 的 R/C 查表参数不等同 SPMe 的扩散与反应参数。',
             fontsize=11.5, color=INK, linespacing=1.7, va='top')
    fig.text(.04, .092,
             '¹ SOC 为 cs0 / cs_max 按各电极 theta_0、theta_100 线性换算；不是运行结果。  ² 时间设置不代表实际完成时长。\n'
             '全部为有量纲输入值；示意图不按比例绘制。本图只核对参数与边界，未运行两库仿真或证明输出一致。',
             fontsize=10, color=MUTED, linespacing=1.6, va='top')
    fig.text(.04, .056,
             f'核对日期 {DATE}  |  PyECN {PY_SHA[:10]}  |  JuBat {JB_SHA[:10]} + 当前工作树快照\n'
             '[P1] cylindrical.toml  [P2] cylindrical_tabless_Fig_3.toml  [J1] Jellyroll.jl  [J2] testexample.jl  [J3] ThermalDistributed.jl\n'
             '逐条源码位置、单位校正、ECN 查表样点和 SPMe 参数：见同目录 comparison_notes.md / comparison_data.json',
             fontsize=9.2, color=MUTED, linespacing=1.65, va='top')
    # Check text/table fit in the rendered canvas; scientific meaning is reviewed separately.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for t in (conditions_table, material_table):
        for position, cell in t.get_celld().items():
            bounds = cell.get_window_extent(renderer)
            label = cell.get_text().get_window_extent(renderer)
            if label.width > bounds.width - 4 or label.height > bounds.height - 3:
                raise RuntimeError(f'Table text does not fit: {position}: {cell.get_text().get_text()}')
    for extension in ('png', 'svg', 'pdf'):
        fig.savefig(OUT / f'comparison.{extension}', dpi=180, facecolor='white')
    plt.close(fig)
    lut = {name: first_lut(name) for name in ('R0-SoC-T25.csv', 'Ri-SoC-T25.csv',
                                           'Ci-SoC-T25.csv', 'OCV-SoC-T25.csv', 'dVdT-SoC.csv')}
    result = {
        'date': DATE, 'scope': 'Source comparison only; no simulation or output-agreement validation.',
        'PyECN_commit': PY_SHA, 'JuBat_HEAD': JB_SHA,
        'JuBat_source_policy': 'Captured current worktree, including dirty files; file SHA256 below.',
        'conditions': rows, 'materials': materials, 'complete_repeat_derived': aggregate,
        'soc_from_concentrations': {'NE': soc_n, 'PE': soc_p},
        'PyECN_LUT_raw_at_SOC_1_T25C': lut,
        'PyECN_Fig3_R_area_scale': 0.116840 / 0.632685,
        'PyECN_Fig3_C_area_scale': 0.632685 / 0.116840,
        'JuBat_SPMe': {key: j(key) for key in ('PE.Ds', 'NE.Ds', 'PE.rs', 'NE.rs',
            'PE.cs_max', 'NE.cs_max', 'PE.cs0', 'NE.cs0', 'PE.eps', 'NE.eps', 'SP.eps',
            'PE.sig', 'NE.sig', 'PE.k', 'NE.k', 'PE.Eac_k', 'NE.Eac_k', 'EL.ce0', 'EL.tplus')},
        'source_sha256': {path.relative_to(SRC).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in sorted(SRC.rglob('*')) if path.is_file()},
    }
    (OUT / 'comparison_data.json').write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    with (OUT / 'material_parameters.csv').open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['material', 'quantity', 'unit', 'PyECN', 'JuBat', 'JuBat/PyECN'])
        for row in materials:
            for key in ('thickness', 'conductivity', 'density', 'specific_heat'):
                v = row[key]
                writer.writerow([row['material'], key, v['unit'], v['PyECN'], v['JuBat'], v['JuBat']/v['PyECN']])
    with Image.open(OUT / 'comparison.png') as im:
        im.load()
        metadata = {'pixels': list(im.size), 'mode': im.mode, 'dpi': im.info['dpi']}
        if im.size != (3060, 2970):
            raise RuntimeError(f'Unexpected PNG dimensions: {im.size}')
    ET.parse(OUT / 'comparison.svg')
    print(json.dumps({'output': str(OUT), 'image': metadata,
                      'derived': aggregate, 'soc': result['soc_from_concentrations'],
                      'material_rows': len(materials), 'source_files': len(result['source_sha256'])}, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
