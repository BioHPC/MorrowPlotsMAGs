#!/usr/bin/env python3
"""Export Figure 3 lineage strip with a recorded provisional override."""
import argparse
import csv
from collections import Counter
from pathlib import Path

# Reviewed automated assignments from placement_20261122T201140538681Z.
# This exports annotations; it does not rerun phylogenetic assignment.
ASSIGNMENTS = '''COA_IF.bin.68 NS-Epsilon
REF_GCA_025924135.1_TH1177 NS-Epsilon
CCC_Control.bin.23_sub NS-Delta
COA_Control.bin.52 NS-Delta
CS_Control.bin.64_sub NS-Delta
SG_CCC.025 Unassigned
REF_GCA_021324715.1_TA-21 NS-Delta
CCC_OF.bin.16 NS-Delta
SG_CCC.bin.29 NS-Delta
CS_IF.011 NS-Gamma
REF_GCA_035643635.1_DASQQB01 NS-Gamma
CCC_IF.003_sub NS-Beta
COA_IF.bin.91 NS-Beta
CS_IF.003_sub NS-Beta
SG_COA.001 NS-Beta
CS_Control.bin.9_sub Unassigned
COA_Control.bin.73 NS-Beta
CCC_Control.bin.25_sub NS-Beta
REF_GCA_025449515.1_JARBAU01 NS-Beta
CCC_IF.bin.28 Conflicting
COA_IF.007_sub Unassigned
CCC_Control.bin.47 Unassigned
SG_COA.019 NS-Gamma
COA_IF.bin.70_sub NS-Gamma
CS_Control.bin.78 NS-Gamma
CCC_IF.bin.124 Unassigned
REF_GCA_041156085.1_JAFAQB01 NS-Gamma
CCC_Control.001_sub NS-Gamma
CS_IF.bin.83_sub NS-Gamma
CS_Control.001 NS-Gamma
REF_GCA_036522495.1_JAFAQB01 NS-Gamma'''

COLORS = {
    'NS-Beta': '#009E73',
    'NS-Gamma': '#0072B2',
    'NS-Delta': '#E69F00',
    'NS-Epsilon': '#CC79A7',
    'Unassigned': '#BDBDBD',
}
LABELS = {
    'NS-Beta': 'NS-β',
    'NS-Gamma': 'NS-γ',
    'NS-Delta': 'NS-δ',
    'NS-Epsilon': 'NS-ε',
    'Unassigned': 'Unassigned',
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--out', type=Path,
        default=Path(
            'results/fixed252_cgt70_conlt10/figure3_aoa_lineage'
        )
    )
    args = parser.parse_args()

    rows = []
    for line in ASSIGNMENTS.splitlines():
        tip, automated = line.split()
        override = tip == 'CCC_IF.bin.28'
        displayed = 'NS-Gamma' if override else automated

        if displayed not in COLORS:
            raise ValueError(f'Unknown displayed lineage: {displayed}')

        rows.append({
            'tree_tip': tip,
            'automated_assignment': automated,
            'displayed_assignment': displayed,
            'provisional_override': 'YES' if override else 'NO',
            'note': (
                'User-selected provisional NS-Gamma display; '
                'Q00005 supports NS-Gamma and Q00006 supports NS-Delta. '
                'Automated evidence is unchanged.'
                if override else ''
            ),
        })

    if len(rows) != 31 or len({r['tree_tip'] for r in rows}) != 31:
        raise ValueError('Expected exactly 31 unique tree tips')

    args.out.mkdir(parents=True, exist_ok=True)
    strip = args.out / 'Figure3_AOA_lineage_31tips.txt'

    with strip.open('w', encoding='utf-8', newline='\n') as f:
        f.write('DATASET_COLORSTRIP\nSEPARATOR TAB\n')
        f.write('DATASET_LABEL\tAOA lineage\nCOLOR\t#000000\n')
        f.write('COLOR_BRANCHES\t0\nSTRIP_WIDTH\t25\n')
        f.write('LEGEND_TITLE\tAOA lineage\n')
        f.write(
            'LEGEND_SHAPES\t'
            + '\t'.join('1' for _ in COLORS) + '\n'
        )
        f.write(
            'LEGEND_COLORS\t'
            + '\t'.join(COLORS.values()) + '\n'
        )
        f.write(
            'LEGEND_LABELS\t'
            + '\t'.join(LABELS[x] for x in COLORS) + '\n'
        )
        f.write('DATA\n')
        for row in rows:
            lineage = row['displayed_assignment']
            f.write(
                f"{row['tree_tip']}\t"
                f"{COLORS[lineage]}\t{LABELS[lineage]}\n"
            )

    audit = args.out / 'Figure3_lineage_display_audit.tsv'
    with audit.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter='\t'
        )
        writer.writeheader()
        writer.writerows(rows)

    counts = Counter(r['displayed_assignment'] for r in rows)
    print('TREE_TIPS=31')
    for lineage in COLORS:
        print(f'LINEAGE={LABELS[lineage]} TIPS={counts[lineage]}')
    print('CCC_IF.bin.28=NS-Gamma PROVISIONAL_OVERRIDE=YES')
    print(f'ITOL_FILE={strip.resolve()}')
    print(f'AUDIT_FILE={audit.resolve()}')
    print('STATUS=SUCCESS')


if __name__ == '__main__':
    main()
