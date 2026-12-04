#!/usr/bin/env python3
"""
Compare folded and unfolded MCCE runs by their pKa shifts.

Each folded run is a direct child of the folded directory. The matching
run is a direct child of the unfolded directory with an _unfolded suffix.
Both runs need pK.out, and the folded run supplies head3.lst.

Usage:
    python analyze_mcce4_folding-energy.py --folded_dir . --unfolded_dir unfolded
"""

import os
import sys
import logging
import argparse
import csv
from statistics import mean
from typing import Dict, List, Tuple

log = logging.getLogger(__name__)
SUMMARY_FILENAME = 'folding_energies.csv'
REPORT_FILENAME = '{run}_folded_vs_unfolded.txt'
LOG_FILENAME = 'analyze_mcce4_folding-energy.log'


def parse_pka_value(pka_str: str) -> float:
    pka_str = pka_str.strip().lstrip('<>')
    return float(pka_str)


def parse_pk_out(filepath: str) -> Dict[str, float]:
    residue_pka = {}
    try:
        with open(filepath, 'r') as f:
            for line in f.readlines()[1:]:
                if line.strip() and len(line) > 20:
                    try:
                        residue = line[0:14].strip()
                        pka_str = line[18:24].strip()
                        if residue and pka_str:
                            residue_pka[residue] = parse_pka_value(pka_str)
                    except (ValueError, IndexError):
                        continue
    except FileNotFoundError:
        pass
    return residue_pka


def parse_head3_lst(filepath: str) -> Dict[str, float]:
    residue_pka = {}
    try:
        with open(filepath, 'r') as f:
            for line in f.readlines()[1:]:
                if line.strip() and len(line) > 50:
                    try:
                        conformer = line[6:21].strip()
                        pka0_str = line[40:46].strip()
                        if pka0_str and pka0_str != "0.000":
                            pka0 = float(pka0_str)
                            if len(conformer) >= 6:
                                modified = conformer[:4] + conformer[5:]
                                residue_key = modified.split('_')[0] + '_'
                                residue_pka[residue_key] = pka0
                    except (ValueError, IndexError):
                        continue
    except FileNotFoundError:
        pass
    return residue_pka


def count_pka_residues(filepath: str) -> int:
    count = 0
    try:
        with open(filepath, 'r') as f:
            for line in f.readlines()[1:]:
                if line.strip() and len(line) > 20:
                    try:
                        residue = line[0:14].strip()
                        pka_str = line[18:24].strip()
                        if residue and pka_str:
                            parse_pka_value(pka_str)
                            count += 1
                    except (ValueError, IndexError):
                        continue
    except FileNotFoundError:
        pass
    return count


def discover_pairs(folded_dir: str, unfolded_dir: str) -> List[Tuple[str, str, str]]:
    pairs = []
    for name in sorted(os.listdir(folded_dir)):
        folded_path = os.path.join(folded_dir, name)
        unfolded_path = os.path.join(unfolded_dir, f"{name}_unfolded")
        folded_pk = os.path.join(folded_path, 'pK.out')
        unfolded_pk = os.path.join(unfolded_path, 'pK.out')
        if not os.path.isfile(folded_pk) or not os.path.isfile(unfolded_pk):
            continue

        folded_count = count_pka_residues(folded_pk)
        unfolded_count = count_pka_residues(unfolded_pk)
        if folded_count != unfolded_count:
            log.warning("%s has %d folded and %d unfolded pKa entries",
                        name, folded_count, unfolded_count)
        pairs.append((name, folded_path, unfolded_path))
    return pairs


def compare_pair(folded_path: str, unfolded_path: str) -> List[Dict]:
    folded_pkas = parse_pk_out(os.path.join(folded_path, 'pK.out'))
    unfolded_pkas = parse_pk_out(os.path.join(unfolded_path, 'pK.out'))
    solution_pkas = parse_head3_lst(os.path.join(folded_path, 'head3.lst'))

    common = sorted(set(folded_pkas.keys()) & set(unfolded_pkas.keys()))
    results = []
    for residue in common:
        f_pka = folded_pkas[residue]
        u_pka = unfolded_pkas[residue]
        delta_pka = f_pka - u_pka

        if '+' in residue:
            delta_energy = delta_pka * -1.364
        elif '-' in residue:
            delta_energy = delta_pka * 1.364
        else:
            delta_energy = 0.0

        results.append({
            'residue': residue,
            'solution_pka': solution_pkas.get(residue),
            'folded_pka': f_pka,
            'unfolded_pka': u_pka,
            'delta_pka': delta_pka,
            'delta_energy': delta_energy,
        })
    return results


def calculate_free_energies(comparison_data: List[Dict]) -> Dict[str, float]:
    g_folded = 0.0
    g_unfolded = 0.0
    skipped = 0
    for d in comparison_data:
        if '+' in d['residue']:
            coeff = -1.364
        elif '-' in d['residue']:
            coeff = 1.364
        else:
            continue
        sol_pka = d.get('solution_pka')
        if sol_pka is None:
            skipped += 1
            continue
        g_folded += coeff * (d['folded_pka'] - sol_pka)
        g_unfolded += coeff * (d['unfolded_pka'] - sol_pka)

    if skipped:
        log.info(f"    Warning: {skipped} residues skipped (no solution pKa in head3.lst)")

    return {
        'g_folded': g_folded,
        'g_unfolded': g_unfolded,
        'ddg': g_folded - g_unfolded,
    }


def write_comparison_file(mutation: str, comparison_data: List[Dict],
                          free_energies: Dict[str, float], output_file: str,
                          *, unfolded_name: str):
    with open(output_file, 'w') as f:
        f.write(f"Folded vs Unfolded Comparison: {mutation} vs {unfolded_name}\n")
        f.write(f"{'=' * 100}\n\n")

        header = (f"{'Residue Name':<15} {'Solution pKa':>15} {'Folded pKa':>15} "
                  f"{'Unfolded pKa':>15} {'ΔpKa':>12} {'ΔEnergy (kcal/mol)':>20}")
        f.write(header + '\n')
        f.write('-' * 100 + '\n')

        for d in comparison_data:
            sol = f"{d['solution_pka']:>15.3f}" if d['solution_pka'] is not None else f"{'N/A':>15}"
            f.write(f"{d['residue']:<15} {sol} {d['folded_pka']:>15.3f} "
                    f"{d['unfolded_pka']:>15.3f} {d['delta_pka']:>12.3f} "
                    f"{d['delta_energy']:>20.3f}\n")

        dpkas = [d['delta_pka'] for d in comparison_data]
        denergies = [d['delta_energy'] for d in comparison_data]
        f.write(f"\nSummary:\n")
        f.write(f"  Number of residues: {len(comparison_data)}\n")
        f.write(f"  Mean ΔpKa: {mean(dpkas):.3f}\n")
        f.write(f"  Min ΔpKa: {min(dpkas):.3f}\n")
        f.write(f"  Max ΔpKa: {max(dpkas):.3f}\n")
        f.write(f"  Mean ΔEnergy: {mean(denergies):.3f} kcal/mol\n")

        f.write(f"\nThermodynamic Analysis:\n")
        f.write(f"{'=' * 60}\n")
        f.write(f"  ΔG(state) = Σ coefficient_i × (pKa_i - pKa_sol_i)\n")
        f.write(f"  ΔΔG       = ΔG_folded - ΔG_unfolded\n")
        f.write(f"  coefficient = +1.364 for acids, -1.364 for bases\n\n")
        f.write(f"  ΔG_folded:   {free_energies['g_folded']:>10.3f} kcal/mol\n")
        f.write(f"  ΔG_unfolded: {free_energies['g_unfolded']:>10.3f} kcal/mol\n")
        f.write(f"  ΔΔG:         {free_energies['ddg']:>10.3f} kcal/mol\n")


def main():
    parser = argparse.ArgumentParser(
        description='Compare folded and unfolded MCCE runs.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(f'Default output filenames:\n'
                f'  {SUMMARY_FILENAME}           Energy summary for all matched runs\n'
                f'  {REPORT_FILENAME}   One comparison report per run\n'
                f'  {LOG_FILENAME}   Analysis log'),
    )
    parser.add_argument('--folded_dir', default='.',
                        help='Directory containing folded runs (default: %(default)s)')
    parser.add_argument('--unfolded_dir', default='unfolded',
                        help='Directory containing <run>_unfolded runs (default: %(default)s)')
    parser.add_argument('--output_dir', default='energies_pKashift',
                        help='Directory for the summary, reports, and log (default: %(default)s)')
    args = parser.parse_args()

    for directory in (args.folded_dir, args.unfolded_dir):
        if not os.path.isdir(directory):
            parser.error(f"Run directory not found: {directory}")

    os.makedirs(args.output_dir, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format='%(message)s',
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(os.path.join(args.output_dir, LOG_FILENAME), mode='w'),
        ],
    )

    pairs = discover_pairs(args.folded_dir, args.unfolded_dir)
    if not pairs:
        log.error("No matching folded and unfolded runs with pK.out were found.")
        return 1

    summary_path = os.path.join(args.output_dir, SUMMARY_FILENAME)
    with open(summary_path, 'w', newline='') as summary:
        writer = csv.writer(summary)
        writer.writerow(['run', 'matched_residues', 'dG_folded_kcal_mol',
                         'dG_unfolded_kcal_mol', 'ddG_kcal_mol'])
        completed = 0
        for name, folded_path, unfolded_path in pairs:
            comparison = compare_pair(folded_path, unfolded_path)
            if not comparison:
                log.warning("%s has no matching residues", name)
                continue

            energies = calculate_free_energies(comparison)
            report_path = os.path.join(args.output_dir, REPORT_FILENAME.format(run=name))
            write_comparison_file(name, comparison, energies, report_path,
                                  unfolded_name=os.path.basename(unfolded_path))
            writer.writerow([name, len(comparison), f"{energies['g_folded']:.3f}",
                             f"{energies['g_unfolded']:.3f}", f"{energies['ddg']:.3f}"])
            completed += 1
            log.info("%s  ΔΔG = %.3f kcal/mol", name, energies['ddg'])

    log.info("Wrote %d comparison reports and %s", completed, summary_path)
    return 0 if completed else 1


if __name__ == "__main__":
    sys.exit(main())
