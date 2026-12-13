# -*- coding: utf-8 -*-
"""Redraw Supplementary Figs 1-5 from files deposited in this repository.

Every path below is repository-relative (root = three levels above this file), so a fresh
clone reproduces the figures without any author-side directory.  Output goes to
``outputs/supplementary/`` unless DINDEX_OUT is set.

Usage:  python figures/scripts/build_supp.py 1 2 3 5
"""
import os, sys
from pathlib import Path

import numpy as np, pandas as pd, matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from Bio import Phylo

HERE = Path(__file__).resolve()
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
import gvstyle as G

EXT = Path(os.environ.get('DINDEX_INPUTS') or (ROOT / 'processed_tables'))
RAW = ROOT / 'raw_tables'
PHY = EXT / 'phylogenies'
SD = EXT / 'figure_source_data'
SUPD = EXT / 'supplementary_data'
SUPT = EXT / 'supplementary_tables'
OUT = Path(os.environ.get('DINDEX_OUT') or (ROOT / 'outputs' / 'supplementary'))
OUT.mkdir(parents=True, exist_ok=True)
DK, MD, LT = G.INK, '#6C7A90', '#C3CAD6'


def lab(ax, s, dx=9, dy=0.008):
    fig = ax.figure
    b = ax.get_position()
    fig.text(max(b.x0 - dx / 1000.0 * 0.55, 0.004), b.y1 + dy, s, fontsize=G.fs(8),
             fontweight='bold', ha='left', va='bottom')


def itol(f):
    lines = Path(f).read_text(encoding='utf-8').split('\n')
    i = [k for k, l in enumerate(lines) if l.strip() == 'DATA'][0]
    return [l.split('\t') for l in lines[i + 1:] if l.strip() and not l.startswith('#')]


def support(c):
    if c.confidence is not None:
        return float(c.confidence)
    if c.name and '/' in str(c.name):
        try:
            return float(str(c.name).split('/')[-1])
        except ValueError:
            return np.nan
    return np.nan


def layout(tr, gap_deg=16, start_deg=90):
    tr.ladderize(); tips = tr.get_terminals(); n = len(tips); span = 360 - gap_deg
    th = {t: np.deg2rad(start_deg - gap_deg / 2 - span * (i + 0.5) / n) for i, t in enumerate(tips)}
    dep = tr.depths()
    for c in tr.get_nonterminals(order='postorder'):
        th[c] = float(np.mean([th[k] for k in c.clades]))
    R = float(np.percentile([dep[t] for t in tips], 97))
    return tips, th, {c: min(d / R, 1.0) for c, d in dep.items()}, R, np.deg2rad(span) / n


def draw_tree(ax, tr, th, r, colour_of, lw=0.25):
    col = {}
    for c in tr.find_clades(order='postorder'):
        col[c] = colour_of(c) if c.is_terminal() else (col[c.clades[0]] if len({col[k] for k in c.clades}) == 1 else MD)
    for c in tr.find_clades(order='level'):
        for k in c.clades:
            ax.plot([th[k], th[k]], [r[c], r[k]], color=col[k], lw=lw, solid_capstyle='butt')
        if c.clades:
            a = [th[k] for k in c.clades]
            m = max(2, int(abs(max(a) - min(a)) / 0.01) + 2)
            ax.plot(np.linspace(min(a), max(a), m), np.full(m, r[c]), color=col[c], lw=lw)


def ring(ax, tips, th, dth, r0, w, colours):
    for t, c in zip(tips, colours):
        if c is not None:
            ax.bar(th[t], w, width=dth * 1.02, bottom=r0, color=c, lw=0)


def polar(fig, rect):
    ax = fig.add_axes(rect, projection='polar'); ax.set_axis_off(); ax.set_ylim(0, 1.62)
    return ax


def s1():
    fig = G.figure(183, 108)
    tr = Phylo.read(str(PHY / 'SPOT_GVDB_1620_marker.concat_trimal_gt0.1.aln.treefile'), 'newick')
    tax = pd.read_excel(SUPT / 'Supplementary_Table_17_phylogeny_metadata.xlsx', 'NCLDV_taxonomy').set_index('MAG')
    pok = [t for t in tr.get_terminals() if tax.Order[t.name] in ('Asfuvirales', 'Chitovirales')]
    og = tr.common_ancestor(pok)
    tr.root_with_outgroup(og, outgroup_branch_length=(og.branch_length or 0) / 2)
    tips, th, r, R, dth = layout(tr)
    OC = {'Imitervirales': G.IMI, 'Algavirales': G.ALG, 'Pimascovirales': '#3D4A63',
          'Pandoravirales': '#7A879B', 'Chitovirales': '#A9B3C2', 'Asfuvirales': '#D0D6DF'}
    ax = polar(fig, [0.035, 0.09, 0.465, 0.86])
    draw_tree(ax, tr, th, r, lambda c: OC[tax.Order[c.name]] if tax.Order[c.name] in ('Imitervirales', 'Algavirales') else '#3D4A63')
    sup = [(th[c], r[c]) for c in tr.get_nonterminals() if support(c) > 95]
    ax.scatter([a for a, _ in sup], [b for _, b in sup], s=0.35, color=DK, lw=0, zorder=3, alpha=0.7)
    hm = pd.DataFrame(itol(PHY / 'SPOT_NCLDV_tree_adding_heatmap.txt'))
    hm.columns = hm.iloc[0]; hm = hm.iloc[1:].set_index('genome').astype(float)
    MK = ['MCP', 'SFII', 'A32', 'VLTF3', 'PolB', 'TFIIB', 'TopoII', 'PNAPS', 'PNAPL']
    MKL = ['MCP', 'SFII', 'A32', 'VLTF3', 'PolB', 'TFIIB', 'TopoII', 'RNAS', 'RNAPL']
    cm = mpl.colors.LinearSegmentedColormap.from_list('cn', ['#FFFFFF', '#C3CAD6', '#6C7A90', G.INK])
    r0 = 1.04; w = 0.03
    for j, mkr in enumerate(MK):
        v = hm[mkr].reindex([t.name for t in tips]).fillna(0).clip(upper=3).values
        ring(ax, tips, th, dth, r0 + j * w, w * 0.92, [cm(x / 3) if x > 0 else None for x in v])
    ro = r0 + len(MK) * w + 0.01
    ring(ax, tips, th, dth, ro, 0.06, [OC[tax.Order[t.name]] for t in tips])
    spot = {x[0] for x in itol(PHY / 'SPOT_NCLDV_tree_adding_triangle_symbol.txt')}
    st = [th[t] for t in tips if t.name in spot]
    ax.scatter(st, np.full(len(st), ro + 0.085), marker='|', s=5, color=DK, lw=0.35)
    od = pd.Series([tax.Order[t.name] for t in tips])
    for o in OC:
        ang = np.array([th[t] for t in tips])[(od == o).values]; a = np.median(ang); x = np.cos(a)
        ax.text(a, ro + 0.13, o, fontsize=6, color=OC[o] if o in ('Imitervirales', 'Algavirales') else DK,
                fontweight='bold' if o in ('Imitervirales', 'Algavirales') else 'normal',
                ha='left' if x > 0.25 else 'right' if x < -0.25 else 'center', va='center')
    ax.plot([np.deg2rad(90), np.deg2rad(90)], [0.5, 0.5 + 1 / R], color=DK, lw=0.8)
    ax.text(np.deg2rad(90), 0.5 + 1 / R + 0.06, '1', fontsize=5.5, ha='center', va='center')
    fig.text(0.012, 0.95, 'a', fontsize=8, fontweight='bold')
    fig.text(0.04, 0.95, 'Nucleocytoviricota, seven-marker phylogeny', fontsize=7, fontweight='bold')
    fig.legend(handles=[Patch(color=cm(k / 3), label=str(k) if k < 3 else '>=3') for k in (1, 2, 3)] +
                       [Line2D([], [], ls='none', marker='|', color=DK, ms=4, mew=0.5, label='This study'),
                        Line2D([], [], ls='none', marker='o', color=DK, ms=1.6, label='Support > 95%')],
               loc='lower left', bbox_to_anchor=(0.012, 0.015), ncol=5, fontsize=5.5,
               title='Marker copies (rings, inner to outer: ' + ', '.join(MKL) + ')', title_fontsize=5.5,
               columnspacing=0.9, handlelength=1, handletextpad=0.3, alignment='left')

    tb = Phylo.read(str(PHY / 'SPOT_GOEV_Endogenous_mirus_MCP_trimal_gt0.1.aln.treefile'), 'newick')
    cl = {x[0]: x[2] for x in itol(PHY / 'SPOT_mirus_MCP_tree_outside_circle_groups.txt')}
    src = {x[0]: x[2] for x in itol(PHY / 'SPOT_mirus_MCP_Source_annotation.txt')}
    mine = {x[0] for x in itol(PHY / 'SPOT_mirus_MCP_tree_triangle_symbol.txt')}
    E = {t.name for t in tb.get_terminals() if cl[t.name].startswith('E_')}; allt = {t.name for t in tb.get_terminals()}
    for c in tb.find_clades():
        s = {t.name for t in c.get_terminals()}
        if (s == E or s == allt - E) and c is not tb.root:
            tb.root_with_outgroup(c, outgroup_branch_length=(c.branch_length or 0) / 2); break
    else:
        tb.root_at_midpoint()
    tips, th, r, R, dth = layout(tb)
    ax = polar(fig, [0.505, 0.09, 0.48, 0.86])
    draw_tree(ax, tb, th, r, lambda c: DK, lw=0.35)
    sup = [(th[c], r[c]) for c in tb.get_nonterminals() if support(c) > 95]
    ax.scatter([a for a, _ in sup], [b for _, b in sup], s=1.6, color=DK, lw=0, zorder=3, alpha=0.7)
    cls = sorted(set(cl.values()))
    tone = {c: ('#3D4A63', '#A9B3C2')[i % 2] if c.startswith('MR') else ('#7A879B', '#D0D6DF')[i % 2] for i, c in enumerate(cls)}
    ring(ax, tips, th, dth, 1.05, 0.09, [tone[cl[t.name]] for t in tips])
    SC = {'SPOT': DK, 'Marine': '#A9B3C2', 'Endogenous': '#E4E8EE'}
    ring(ax, tips, th, dth, 1.16, 0.05,
         [SC['SPOT'] if t.name in mine else SC[src[t.name]] if src.get(t.name, 'Marine') != 'SPOT' else SC['Marine'] for t in tips])
    cd = pd.Series([cl[t.name] for t in tips]); ang = np.array([th[t] for t in tips])
    prev = None; bump = 0
    for a, c in sorted((float(np.median(ang[(cd == c).values])), c) for c in cls):
        bump = (bump + 1) % 3 if prev is not None and abs(a - prev) < np.deg2rad(11) else 0
        prev = a; x = np.cos(a); rr = 1.27 + 0.085 * bump
        if bump and int((cd == c).sum()) == 1:
            ax.text(a, 0.97, c.replace('_', ' '), fontsize=5.5, color=DK,
                    ha='right' if x > 0.25 else 'left' if x < -0.25 else 'center', va='center'); bump = 0; continue
        if bump:
            ax.plot([a, a], [1.215, rr - 0.06], color=MD, lw=0.3)
        ax.text(a, rr, c.replace('_', ' '), fontsize=5.5, color=DK,
                ha='left' if x > 0.25 else 'right' if x < -0.25 else 'center', va='center')
    ax.plot([np.deg2rad(90), np.deg2rad(90)], [0.5, 0.5 + 1 / R], color=DK, lw=0.8)
    ax.text(np.deg2rad(90), 0.5 + 1 / R + 0.06, '1', fontsize=5.5, ha='center', va='center')
    fig.text(0.505, 0.95, 'b', fontsize=8, fontweight='bold')
    fig.text(0.533, 0.95, 'Mirusviricota, major capsid protein', fontsize=7, fontweight='bold')
    fig.legend(handles=[Patch(color=SC[k], label={'SPOT': 'SPOT (this study)'}.get(k, k)) for k in SC] +
                       [Line2D([], [], ls='none', marker='o', color=DK, ms=2.2, label='Support > 95%')],
               loc='lower left', bbox_to_anchor=(0.62, 0.015), ncol=4, fontsize=5.5,
               title='Sequence source (outer ring)', title_fontsize=5.5, columnspacing=0.9, handlelength=1, handletextpad=0.3)
    G.save(fig, str(OUT / 'SupplementaryFig1_phylogenies'))


PW = ['Glycolysis', 'Gluconeogenesis', 'TCA cycle', 'Glyoxylate shunt', 'Amino acid metabolism', 'Lipid metabolism',
      'Light harvesting', 'Cytoskeleton', 'Oxidative stress regulation', 'DNA repair', 'Ribosomal protein',
      'Ubiquitin system', 'Apoptosis', 'Cold shock proteins', 'Heat shock proteins']


def s2():
    g = pd.read_csv(EXT / 'genomes_and_microdiversity' / 'instrain_focus_on_special_pathway' / 'inStrain_pNpS_gene_summary.csv')
    d = pd.read_csv(SUPD / 'Supplementary_Data_7_GVMAG_functional_traits.csv')
    g['Gene'] = g.Gene.replace({'AGL': 'MGLL', 'GPI': 'GNPDA'})
    assert set(g.Pathway) <= set(PW)
    genes = g.groupby('Gene').Pathway.first().reset_index(); genes['k'] = genes.Pathway.map(PW.index)
    genes = genes.sort_values(['k', 'Gene']).reset_index(drop=True)
    ORD = ['Algavirales', 'Imitervirales', 'Pimascovirales', 'Pandoravirales', 'MR_01', 'MR_02', 'MR_03', 'MR_07', 'E_01']
    d['ok'] = d.order.map(ORD.index); d = d.sort_values(['ok', 'family', 'genome_id']).reset_index(drop=True)
    GAP = 4; xs = np.arange(len(d)) + GAP * d.ok.values.astype(float)
    kk = d.genome_id_in_gene_file.fillna(d.genome_id) if 'genome_id_in_gene_file' in d else d.genome_id
    col = {gid: i for i, gid in enumerate(kk)}; col.update({gid: i for i, gid in enumerate(d.genome_id)})
    row = {x: i for i, x in enumerate(genes.Gene)}
    M = np.zeros((len(genes), len(d)))
    for r_ in g.itertuples():
        M[row[r_.Gene], col[r_.genome_id]] = 1
    PWC = {'Glycolysis': 'pw_glycolysis', 'Gluconeogenesis': 'pw_gluconeogenesis', 'TCA cycle': 'pw_TCA',
           'Glyoxylate shunt': 'pw_glyoxylate_shunt', 'Amino acid metabolism': 'pw_amino_acid_metabolism',
           'Lipid metabolism': 'pw_lipid_metabolism', 'Light harvesting': 'pw_light_harvesting',
           'Cytoskeleton': 'pw_cytoskeleton', 'Oxidative stress regulation': 'pw_oxidative_stress_regulation',
           'DNA repair': 'pw_DNA_repair', 'Ribosomal protein': 'pw_ribosomal_protein',
           'Ubiquitin system': 'pw_ubiquitin_system', 'Apoptosis': 'pw_apoptosis',
           'Cold shock proteins': 'pw_cold_shock_proteins', 'Heat shock proteins': 'pw_heat_shock_proteins'}
    tabn = g.groupby(['genome_id', 'Pathway']).Protein_id.nunique()
    U = np.zeros_like(M)
    for j_ in range(len(d)):
        for pw, c in PWC.items():
            have = int(tabn.get((kk[j_], pw), tabn.get((d.genome_id[j_], pw), 0))); want = int(d[c + '_copies'][j_])
            if want > have:
                U[(genes.Pathway == pw).values, j_] = 1
    cc = lambda o: G.IMI if o == 'Imitervirales' else G.ALG if o == 'Algavirales' else '#3D4A63'
    fig = G.figure(183, 168); ax = fig.add_axes([0.185, 0.085, 0.8, 0.805]); n, m = M.shape
    for k, p in enumerate(PW):
        rr = np.where(genes.Pathway == p)[0]
        if k % 2 == 0:
            ax.axhspan(rr.min() - 0.5, rr.max() + 0.5, color='#F2F4F7', lw=0, zorder=0)
        fig.text(0.008, ax.get_position().y1 - (rr.mean() + 0.5) / n * ax.get_position().height,
                 p.replace('Oxidative stress regulation', 'Oxidative stress').replace('Amino acid metabolism', 'Amino acids')
                  .replace('Lipid metabolism', 'Lipids').replace('Cold shock proteins', 'Cold shock')
                  .replace('Heat shock proteins', 'Heat shock'),
                 fontsize=5.5, va='center', ha='left', fontweight='bold', color=DK)
    for j in range(m):
        c = cc(d.order[j]); ys = np.where(M[:, j] > 0)[0]
        if len(ys):
            ax.vlines(np.full(len(ys), xs[j]), ys - 0.42, ys + 0.42, color=c, lw=0.6)
        yu = np.where(U[:, j] > 0)[0]
        if len(yu):
            ax.vlines(np.full(len(yu), xs[j]), yu - 0.5, yu + 0.5, color=c, lw=0.6, alpha=0.22, zorder=1)
    for o in ORD:
        sel = (d.order == o).values; x0, x1 = xs[sel].min(), xs[sel].max()
        nm = o.replace('_', ' '); big = o in ('Imitervirales', 'Algavirales')
        ax.plot([x0 - 0.5, x1 + 0.5], [-0.9, -0.9], color=cc(o), lw=1.2, clip_on=False)
        ax.text((x0 + x1) / 2, -1.5, nm, ha='center', va='bottom', fontsize=6 if big else 5.2,
                color=cc(o) if big else DK, fontweight='bold' if big else 'normal', rotation=0 if big else 90)
        for f_, sub in d[d.order == o].groupby('family', sort=False):
            if len(sub) >= 4 and o in ('Imitervirales', 'Algavirales'):
                ax.plot([xs[sub.index.min()] - 0.3, xs[sub.index.max()] + 0.3], [n + 0.3, n + 0.3], color=DK, lw=0.5, clip_on=False)
                ax.text(xs[sub.index.to_numpy()].mean(), n + 0.9,
                        f_.replace('_incertae_sedis', ' i.s.').replace('_', ' '), fontsize=5, ha='center',
                        va='top', rotation=90 if len(sub) < 12 else 0)
    ax.set_yticks(range(n)); ax.set_yticklabels(genes.Gene, fontsize=5); ax.tick_params(axis='y', length=0, pad=1)
    ax.set_xticks([]); ax.set_xlim(-0.5, xs.max() + 0.5); ax.set_ylim(n - 0.5, -0.5)
    for s_ in ('left', 'bottom'):
        ax.spines[s_].set_visible(False)
    fig.text(0.185, 0.012, f'{m} genomes; {n} genes', fontsize=5.5, color=MD)
    fig.legend(handles=[Line2D([], [], color=DK, lw=1.6, label='Gene present'),
                        Line2D([], [], color=DK, lw=1.6, alpha=0.28, label='Further hits in this pathway, gene not named')],
               loc='lower right', bbox_to_anchor=(0.985, 0.0), ncol=2, fontsize=5.5, handlelength=1.2)
    G.save(fig, str(OUT / 'SupplementaryFig2_gene_heatmap'))


DECS = [f'{y}-{y + 9}' for y in range(2000, 2100, 10)]


def s3():
    G.use(1.10)
    import cartopy.crs as ccrs, cartopy.feature as cf
    z = np.load(SD / 'SupplementaryFig3_model_maps.npz')
    ESMS = [str(x) for x in z['esms']]; DECS = [str(x) for x in z['decs']]
    ORDERS = [str(x) for x in z['orders']]; maps = z['maps']
    lon2 = z['lon']; lat2 = z['lat']; LON, LAT = np.meshgrid(lon2, lat2)
    prof = pd.read_excel(SD / 'SupplementaryFig3_source_data.xlsx', 'g_latitudinal')
    traj = pd.read_excel(SD / 'SupplementaryFig3_source_data.xlsx', 'h_i_bands_decadal')
    BAND = ['(-90, -75]', '(-75, -60]', '(-60, -45]', '(-45, -30]', '(-30, -15]', '(-15, 0]',
            '(0, 15]', '(15, 30]', '(30, 45]', '(45, 60]', '(60, 75]', '(75, 90]']
    traj['band_i'] = traj.band.map({b: i for i, b in enumerate(BAND)})
    with np.errstate(invalid='ignore'):
        M = {(o, d): np.nanmean(np.stack([maps[i, j, k] for i in range(len(ESMS))]), 0)
             for k, o in enumerate(ORDERS) for j, d in enumerate(DECS)}
    st = {o: np.stack([maps[i, 1, k] - maps[i, 0, k] for i in range(len(ESMS))]) for k, o in enumerate(ORDERS)}
    fin = {o: np.all(np.isfinite(x), 0) for o, x in st.items()}
    agree = {o: fin[o] & (np.all(st[o] > 0, 0) | np.all(st[o] < 0, 0)) for o in ORDERS}
    DL = {o: M[(o, DECS[1])] - M[(o, DECS[0])] for o in ORDERS}
    lim = float(np.nanpercentile(np.abs(np.concatenate([DL[o][np.isfinite(DL[o])] for o in DL])), 99))
    vmax = max(np.nanmax(m) for m in M.values())
    seq = {'Imitervirales': mpl.colors.LinearSegmentedColormap.from_list('i', ['#FFFFFF', G.IMI]),
           'Algavirales': mpl.colors.LinearSegmentedColormap.from_list('a', ['#FFFFFF', G.ALG])}
    div = {'Imitervirales': mpl.colors.LinearSegmentedColormap.from_list('di', ['#5F6B7A', '#F7F7F7', G.IMI]),
           'Algavirales': mpl.colors.LinearSegmentedColormap.from_list('da', ['#5F6B7A', '#F7F7F7', G.ALG])}
    fig = G.figure(183, 146); pc = ccrs.PlateCarree(); let = iter('abcdefghi'); axes = []
    for r, o in enumerate(ORDERS):
        y0 = 0.745 - r * 0.325
        for k, ttl in enumerate(('2000s', '2090s', 'change, 2000s to 2090s')):
            ax = fig.add_axes([0.02 + k * 0.33, y0, 0.3, 0.224], projection=ccrs.Robinson(central_longitude=-160))
            ax.set_global(); ax.spines['geo'].set_linewidth(0.5)
            if k < 2:
                pm = ax.pcolormesh(lon2, lat2, M[(o, DECS[k])], cmap=seq[o], vmin=0, vmax=vmax,
                                   transform=pc, rasterized=True, shading='nearest')
            else:
                pm = ax.pcolormesh(lon2, lat2, DL[o], cmap=div[o], vmin=-lim, vmax=lim,
                                   transform=pc, rasterized=True, shading='nearest')
                dis = fin[o] & ~agree[o]
                ax.scatter(LON[dis][::2], LAT[dis][::2], s=0.18, color=DK, lw=0, transform=pc, zorder=3)
            ax.add_feature(cf.LAND, facecolor='#CFCFCF', lw=0, zorder=4)
            fig.text(0.02 + k * 0.33, y0 + 0.238, next(let), fontsize=8, fontweight='bold')
            fig.text(0.05 + k * 0.33, y0 + 0.238, f'{o}, {ttl}', fontsize=7, fontweight='bold')
            if k in (1, 2):
                cax = fig.add_axes([0.72, y0 - 0.022, 0.2, 0.008]) if k == 2 else fig.add_axes([0.245, y0 - 0.022, 0.18, 0.008])
                cb = fig.colorbar(pm, cax=cax, orientation='horizontal', ticks=[0, 0.4, 0.8] if k == 1 else [-0.1, 0, 0.1])
                cb.outline.set_linewidth(0.4); cax.tick_params(length=1.5, width=0.4, labelsize=5.5, pad=1)
                cb.set_label('Predicted relative abundance' if k == 1 else 'Change in relative abundance', fontsize=5.5, labelpad=1)
    ag = fig.add_axes([0.075, 0.075, 0.24, 0.257]); ag.axhline(0, color=LT, lw=0.5)
    for o, c in (('Imitervirales', G.IMI), ('Algavirales', G.ALG)):
        for dec, ls in (('2000-2009', '-'), ('2090-2099', (0, (3, 1.5)))):
            g_ = prof[(prof.order == o) & (prof.decade == dec)].groupby('latitude_deg').v.mean()
            ag.plot(g_.values, g_.index, color=c, ls=ls, lw=0.9)
    ag.set_xlabel('Predicted relative abundance'); ag.set_ylabel('Latitude (\u00b0)'); ag.set_yticks(range(-90, 91, 30))
    ag.set_title('Zonal means', loc='left', x=0.10); ag.set_xlim(0.1, 1.0); ag.set_xticks([0.2, 0.4, 0.6])
    ag.legend(handles=[Line2D([], [], color=DK, label='2000s'), Line2D([], [], color=DK, ls=(0, (3, 1.5)), label='2090s')],
              loc='upper right', fontsize=5.5, handlelength=2.2, borderaxespad=0)
    ah = fig.add_axes([0.435, 0.075, 0.22, 0.257]); ah.axvline(0, color=DK, lw=0.4)
    bl = [f'{abs(lo)}-{abs(lo + 15)}° ' + ('S' if lo < 0 else 'N') for lo in range(-90, 90, 15)]
    for j, (o, c) in enumerate((('Imitervirales', G.IMI), ('Algavirales', G.ALG))):
        d0 = traj[(traj.order == o) & (traj.decade == '2000-2009')].groupby('band_i').v.mean()
        d1 = traj[(traj.order == o) & (traj.decade == '2090-2099')].groupby('band_i').v.mean()
        ah.barh(np.arange(12) + (0.19 if j == 0 else -0.19), (d1 - d0).reindex(range(12)).values, 0.38, color=c, lw=0)
    ah.set_yticks(range(12)); ah.set_yticklabels(bl, fontsize=5.5)
    ah.set_xlabel('Change in relative abundance'); ah.set_title('Change by latitude band', loc='left', x=0.10)
    ai = fig.add_axes([0.75, 0.075, 0.235, 0.257])
    for o, c in (('Imitervirales', G.IMI), ('Algavirales', G.ALG)):
        for e in ESMS:
            g_ = traj[(traj.order == o) & (traj.ESM == e) & (traj.band_i == 9)].sort_values('year')
            ai.plot(g_.year, g_.v, color=c, lw=0.6, marker=G.ESM[e]['marker'], ms=2.6, mfc='white', mew=0.6)
    ai.set_xlabel('Decade (mid-year)'); ai.set_ylabel('Predicted relative abundance')
    ai.set_title('Trajectories, 45-60 N', loc='left', x=0.10)
    ai.legend(handles=[Line2D([], [], ls='none', marker=G.ESM[e]['marker'], mfc='white', mec=DK, ms=2.8, mew=0.6, label=e) for e in ESMS],
              loc='center left', bbox_to_anchor=(0, 0.47), fontsize=5.3, handletextpad=0.1, labelspacing=0.2)
    for _a, _s in ((ag, 'g'), (ah, 'h'), (ai, 'i')):
        _b = _a.get_position()
        fig.text(_b.x0 - 0.014, _b.y1 + 0.008, _s, fontsize=8, fontweight='bold', va='center')
    G.save(fig, str(OUT / 'SupplementaryFig3_projected_components'))


def s5():
    e = pd.read_csv(RAW / 'SPOT_18S_GV_network_edges.csv'); n = pd.read_csv(RAW / 'SPOT_18S_GV_network_nodes.csv')
    ren = {}
    for a, b in (('taxon1', 'source'), ('taxon2', 'target'), ('node1', 'source'), ('node2', 'target'), ('from', 'source'), ('to', 'target'), ('eukaryote_class', 'source')):
        if a in e.columns and b not in e.columns:
            ren[a] = b
    e = e.rename(columns=ren)
    euk = n[n.node_class == 'Eukaryote_18S'].sort_values(['weighted_degree', 'id'], ascending=[False, True])
    vir = n[n.node_class == 'GV_order'].sort_values(['weighted_degree', 'id'], ascending=[False, True])
    pos = {k: (0.0, 1 - (i + 0.5) / len(euk)) for i, k in enumerate(euk.id)}
    pos.update({k: (1.0, 1 - (i + 0.5) / len(vir)) for i, k in enumerate(vir.id)})
    HOSTS = {'Mamiellophyceae', 'Prymnesiophyceae'}
    vc = lambda k: G.IMI if k == 'Imitervirales' else G.ALG if k == 'Algavirales' else MD
    fig = G.figure(112, 116); ax = fig.add_axes([0.285, 0.135, 0.45, 0.815])
    for r in e.itertuples():
        (x1, y1), (x2, y2) = pos[r.source], pos[r.target]
        c = vc(r.target if pos.get(r.target, (0,))[0] == 1 else r.source)
        ax.plot([x1, x2], [y1, y2], color=c if c != MD else LT, alpha=0.45 if c != MD else 0.8,
                lw=0.3 + 0.38 * np.sqrt(r.weight), zorder=1, solid_capstyle='round')
    for fr, mk in ((euk, 'o'), (vir, 'D')):
        cols = [G.HOST if k in HOSTS else MD for k in fr.id] if mk == 'o' else [vc(k) for k in fr.id]
        ax.scatter([pos[k][0] for k in fr.id], [pos[k][1] for k in fr.id], s=6 + 4.2 * np.sqrt(fr.weighted_degree),
                   c=cols, marker=mk, edgecolors='white', linewidths=0.5, zorder=3)
    for k in euk.id:
        ax.text(-0.075, pos[k][1], k.replace('_', ' '), ha='right', va='center', fontsize=6,
                color=G.HOST if k in HOSTS else DK, fontweight='bold' if k in HOSTS else 'normal')
    for k in vir.id:
        ax.text(1.085, pos[k][1], k.replace('_', ' '), ha='left', va='center', fontsize=6.5,
                color=vc(k) if vc(k) != MD else DK, fontweight='bold' if vc(k) != MD else 'normal')
    ax.text(0, 1.02, 'Eukaryotic 18S classes', ha='center', va='bottom', fontsize=7, fontweight='bold')
    ax.text(1, 1.02, 'Giant-virus orders', ha='center', va='bottom', fontsize=7, fontweight='bold')
    h = [Line2D([], [], color=LT, lw=0.3 + 0.38 * np.sqrt(w), label=f'{w} association' + ('s' if w > 1 else '')) for w in (1, 10, 41)] + \
        [Line2D([], [], ls='none', marker='o', color=MD, ms=np.sqrt(6 + 4.2 * np.sqrt(w)), label=f'Weighted degree {w}') for w in (10, 100)]
    ax.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, -0.035), ncol=2, fontsize=5.5, columnspacing=1.5)
    ax.set_xlim(-0.05, 1.05); ax.set_ylim(-0.01, 1.01); ax.axis('off')
    G.save(fig, str(OUT / 'SupplementaryFig5_association_network'))



# ============================================================== S4: pN/pS
def _col(d, *names):
    for n in names:
        if n in d.columns:
            return n
    raise KeyError('none of %s in %s' % (names, list(d.columns)))


def _let(ax, s, x_ax=0.10):
    b = ax.get_position()
    ax.figure.text(b.x0 - 0.014, b.y1 + 0.015, s, fontsize=G.fs(8), fontweight='bold', ha='left', va='center')


def s4():
    G.use(1.10)
    a = pd.read_excel(SUPT / 'Supplementary_Table_14_pNpS.xlsx', 'A_order_tests')
    b = pd.read_excel(SUPT / 'Supplementary_Table_14_pNpS.xlsx', 'B_curated_pathway_tests')
    if 'filter' in a.columns:
        a = a[~a['filter'].astype(str).str.contains('pooled')]
    a['u'] = np.where(a['unit'].astype(str).str.startswith('genome'), 'genome', 'gene')
    tiers = [t for t in list('ABCDE') if t in set(a['tier'])]
    fig = G.figure(183, 78)
    gs = None  # explicit positions below give panel b its own space

    ax = fig.add_axes([0.065, 0.165, 0.230, 0.690])
    for u, ls, mk in (('genome', '-', 's'), ('gene', (0, (3, 1.5)), 'o')):
        d = a[a['u'] == u].drop_duplicates('tier').set_index('tier').loc[tiers]
        ax.plot(range(len(tiers)), d['median_I'], ls=ls, marker=mk, color=G.IMI, ms=2.8,
                label='Imitervirales, ' + u)
        ax.plot(range(len(tiers)), d['median_A'], ls=ls, marker=mk, color=G.ALG, ms=2.8,
                label='Algavirales, ' + u)
    ax.set_xticks(range(len(tiers))); ax.set_xticklabels(tiers)
    ax.set_xlabel('Reporting tier'); ax.set_ylabel('Median pN/pS')
    ax.set_title('Order medians', loc='left', x=0.14)
    ax.set_ylim(0.095, 0.185)
    ax.legend(loc='upper right', fontsize=G.fs(4.3), labelspacing=0.15, handlelength=1.7,
              frameon=False, borderaxespad=0.1)
    _let(ax, 'a')

    ax = fig.add_axes([0.355, 0.165, 0.250, 0.690]); ax.axvline(0, color=LT, lw=0.5)
    for u, off, kw in (('genome', -0.14, dict(marker='s', mfc=DK, mec=DK)),
                       ('gene', 0.14, dict(marker='o', mfc='white', mec=DK))):
        d = a[a['u'] == u].drop_duplicates('tier').set_index('tier').loc[tiers]
        for i, r in enumerate(d.itertuples()):
            ax.plot([r.CI_low, r.CI_high], [i + off, i + off], color=DK, lw=0.8)
            ax.plot(r.cliffs_delta, i + off, ms=3.0, mew=0.7, ls='none', **kw)
        ax.plot([], [], ls='none', ms=3.0, mew=0.7,
                label='Genome' if u == 'genome' else 'Gene', **kw)
    ax.set_yticks(range(len(tiers))); ax.set_yticklabels(tiers); ax.invert_yaxis()
    ax.set_xlabel("Cliff's delta (I - A)")
    ax.set_title('Order effect', loc='left', x=0.16)
    ax.legend(loc='center left', bbox_to_anchor=(0.50, 0.30), fontsize=G.fs(5.4),
              handletextpad=0.15, borderaxespad=0.0, frameon=False)
    _let(ax, 'b')

    ax = fig.add_axes([0.775, 0.165, 0.205, 0.690]); ax.axvline(0, color=LT, lw=0.5)
    bp = _col(b, 'BH_P', 'BH_P_value', 'P_BH')
    d = b[(b['tier'] == 'D') & b[bp].notna()].copy().sort_values('cliffs_delta')
    for i, r in enumerate(d.itertuples()):
        sig = getattr(r, bp) < 0.05
        ax.plot([r.cliffs_delta_CI_low, r.cliffs_delta_CI_high], [i, i], color=DK if sig else MD, lw=0.8)
        ax.plot(r.cliffs_delta, i, 'o', ms=3.2, mew=0.7,
                mfc=DK if sig else 'white', mec=DK if sig else MD)
    ax.set_yticks(range(len(d))); ax.set_yticklabels(d['Pathway'], fontsize=G.fs(5.6))
    ax.set_xlabel("Cliff's delta vs the rest")
    ax.set_title('Curated pathways (D)', loc='left', x=0.06)
    ax.plot([], [], 'o', ms=3.2, mfc=DK, mec=DK, label='Adjusted P < 0.05')
    ax.plot([], [], 'o', ms=3.2, mew=0.7, mfc='white', mec=MD, label='Not significant')
    ax.legend(loc='upper left', bbox_to_anchor=(0.02, 0.99), fontsize=G.fs(4.3),
              handletextpad=0.2, frameon=False, borderaxespad=0.0)
    _let(ax, 'c')
    G.save(fig, str(OUT / 'SupplementaryFig4_pNpS'))
F = {'1': s1, '2': s2, '3': s3, '4': s4, '5': s5}
if __name__ == '__main__':
    for k in (sys.argv[1:] or sorted(F)):
        F[k](); print('built Supplementary Fig.', k, flush=True)