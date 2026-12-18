"""Rebuild Table S5 (Paper 1) from the per-sequence in-silico outputs.

Input: insilico_allele_<ref>.tsv from hla_tools.py sim-summary (one row per distinct
full-length mRNA sequence; fraction of its 60 simulated reads per outcome, written
to 3 decimals). Each fraction is converted back to an exact read count (k = x * 60),
so group means are exact. Sequences without reads in a category count as zero.
Percentages are rounded half up to one decimal.

Usage: python make_s5.py e93=insilico_allele_e93.tsv e98=insilico_allele_e98.tsv
"""
import sys
from decimal import Decimal, ROUND_HALF_UP
import pandas as pd

READS = 60
GENES = ('same_gene', 'DQA2', 'DQB2', 'DRB1', 'DRB5')
ORDER = ['DRA', 'DRB1', 'DRB3', 'DRB4', 'DRB5', 'DQA1', 'DQA2', 'DQB1', 'DQB2', 'DPA1', 'DPB1']


def pct(num, den):
    """100 * num / den, rounded half up to one decimal (exact integer arithmetic)."""
    return float((Decimal(100 * int(num)) / Decimal(int(den))).quantize(Decimal('0.1'), rounding=ROUND_HALF_UP))


def summarise(path, tag):
    a = pd.read_csv(path, sep='\t')
    cols = [c for c in a.columns if c not in ('locus', 'lineage', 'allele')]
    k = (a[cols].fillna(0) * READS).round().astype(int)
    if not (k.sum(axis=1) == READS).all():
        raise ValueError(f'{path}: some sequences do not have {READS} reads')
    for g in GENES:
        if g not in k:
            k[g] = 0
    k[['locus', 'lineage']] = a[['locus', 'lineage']]
    grp = k.groupby(['locus', 'lineage'])
    tot = grp[list(GENES)].sum()
    n = grp.size()
    rows = []
    for (loc, lin), r in tot.iterrows():
        den = READS * n[(loc, lin)]
        row = {'Locus': loc, 'Allele group': lin, 'Sequences (n)': int(n[(loc, lin)])}
        names = {'same_gene': 'same gene', 'DQA2': 'HLA-DQA2', 'DQB2': 'HLA-DQB2', 'DRB1': 'HLA-DRB1', 'DRB5': 'HLA-DRB5'}
        for g in GENES:
            row[f'{tag}: assigned to {names[g]} (%)'] = pct(r[g], den)
        share = None
        if loc == 'DQA1' and (r['same_gene'] + r['DQA2']) > 0:
            share = pct(r['DQA2'], r['same_gene'] + r['DQA2'])
        row[f'{tag}: HLA-DQA2 read share (%)'] = share
        rows.append(row)
    return pd.DataFrame(rows)


def build(paths):
    out = None
    for tag, p in paths.items():
        t = summarise(p, tag)
        out = t if out is None else out.merge(t, on=['Locus', 'Allele group', 'Sequences (n)'], how='outer')
    out['_o'] = out['Locus'].map(ORDER.index)
    out['_g'] = out['Allele group'].str.extract(r'\*(\d+)$')[0].astype(int)
    return out.sort_values(['_o', '_g']).drop(columns=['_o', '_g']).reset_index(drop=True)


if __name__ == '__main__':
    paths = dict(arg.split('=', 1) for arg in sys.argv[1:])
    full = build(paths)
    full.to_csv('S5_all_groups.tsv', sep='\t', index=False)
    shown = full[full['Sequences (n)'] >= 3]
    shown.to_csv('S5_table.tsv', sep='\t', index=False)
    print(f'groups {len(full)}; shown {len(shown)} groups, {shown["Sequences (n)"].sum()} of {full["Sequences (n)"].sum()} sequences')
