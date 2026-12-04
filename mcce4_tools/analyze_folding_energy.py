#!/usr/bin/env python3
"""
Created on May 15 2026
@author: Gehan Ranepura

Name: analyze_folding_energy.py
Compares pKa values between folded and unfolded MCCE runs across salt
concentrations and plots folding energies per mutant.

Directory structure expected:
    folded_runs/<salt>/<mutant>/pK.out
    unfolded_runs/<salt>/<mutant>_EXTENDED/pK.out

Usage:
    python analyze_folding_energy.py
    python analyze_folding_energy.py --folded_dir folded_runs --unfolded_dir unfolded_runs
    python analyze_folding_energy.py --output_dir my_results
"""

import os
import sys
import logging
import argparse
import matplotlib.pyplot as plt
import numpy as np
from typing import Dict, List, Tuple

log = logging.getLogger('analyze_folding_energy')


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


def discover_pairs(folded_dir: str, unfolded_dir: str) -> Dict[str, List[Tuple[str, str, str]]]:
    """
    Auto-discover all salt/mutant pairs that have pK.out in both folded and unfolded.
    Returns {salt: [(mutant, folded_path, unfolded_path), ...]}
    """
    pairs_by_salt = {}

    if not os.path.isdir(folded_dir) or not os.path.isdir(unfolded_dir):
        log.error(f"{folded_dir} or {unfolded_dir} not found")
        return pairs_by_salt

    for salt in sorted(os.listdir(folded_dir)):
        folded_salt = os.path.join(folded_dir, salt)
        unfolded_salt = os.path.join(unfolded_dir, salt)
        if not os.path.isdir(folded_salt) or not os.path.isdir(unfolded_salt):
            continue

        pairs = []
        rows = []
        for mutant in sorted(os.listdir(folded_salt)):
            folded_path = os.path.join(folded_salt, mutant)
            unfolded_path = os.path.join(unfolded_salt, f"{mutant}_EXTENDED")
            if not os.path.isdir(folded_path) or not os.path.isdir(unfolded_path):
                continue

            folded_pk = os.path.join(folded_path, 'pK.out')
            unfolded_pk = os.path.join(unfolded_path, 'pK.out')
            if os.path.isfile(folded_pk) and os.path.isfile(unfolded_pk):
                f_count = count_pka_residues(folded_pk)
                u_count = count_pka_residues(unfolded_pk)
                status = "OK" if f_count == u_count else "MISMATCH"
                rows.append((salt, mutant, f_count, u_count, status))
                pairs.append((mutant, folded_path, unfolded_path))

        if pairs:
            if not pairs_by_salt:
                log.info(f"  {'Salt':<10s} {'Mutant':<35s} {'Folded':>6s} {'Unfolded':>8s}  {'Status'}")
                log.info(f"  {'------':<10s} {'------':<35s} {'------':>6s} {'--------':>8s}  {'------'}")
            for salt_name, mutant, fc, uc, st in rows:
                log.info(f"  {salt_name:<10s} {mutant:<35s} {fc:>6d} {uc:>8d}  {st}")
            pairs_by_salt[salt] = pairs

    return pairs_by_salt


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
                          free_energies: Dict[str, float], output_file: str):
    with open(output_file, 'w') as f:
        f.write(f"Folded vs Unfolded Comparison: {mutation} vs {mutation}_EXTENDED\n")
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
        f.write(f"  Mean ΔpKa: {np.mean(dpkas):.3f}\n")
        f.write(f"  Min ΔpKa: {min(dpkas):.3f}\n")
        f.write(f"  Max ΔpKa: {max(dpkas):.3f}\n")
        f.write(f"  Mean ΔEnergy: {np.mean(denergies):.3f} kcal/mol\n")

        f.write(f"\nThermodynamic Analysis:\n")
        f.write(f"{'=' * 60}\n")
        f.write(f"  ΔG(state) = Σ coefficient_i × (pKa_i - pKa_sol_i)\n")
        f.write(f"  ΔΔG       = ΔG_folded - ΔG_unfolded\n")
        f.write(f"  coefficient = +1.364 for acids, -1.364 for bases\n\n")
        f.write(f"  ΔG_folded:   {free_energies['g_folded']:>10.3f} kcal/mol\n")
        f.write(f"  ΔG_unfolded: {free_energies['g_unfolded']:>10.3f} kcal/mol\n")
        f.write(f"  ΔΔG:         {free_energies['ddg']:>10.3f} kcal/mol\n")


def extract_salt_mM(salt_name: str) -> float:
    digits = ''.join(c for c in salt_name if c.isdigit())
    return float(digits) if digits else 0.0


def plot_energies(energy_table: Dict[str, Dict[str, Dict[str, float]]],
                  salts: List[str], output_dir: str):
    """
    energy_table[salt][mutant] = {'g_folded': ..., 'g_unfolded': ..., 'ddg': ...}
    """
    all_mutants = sorted({m for s in salts for m in energy_table.get(s, {})})
    if not all_mutants:
        log.info("No data to plot.")
        return

    salt_mM = [extract_salt_mM(s) for s in salts]

    distinct_colors = [
        '#e6194b', '#3cb44b', '#4363d8', '#f58231', '#911eb4',
        '#42d4f4', '#f032e6', '#bfef45', '#fabed4', '#469990',
        '#dcbeff', '#9A6324', '#800000', '#aaffc3', '#808000',
        '#000075', '#a9a9a9', '#000000', '#ffe119', '#ffd8b1',
    ]
    markers = ['o', 's', '^', 'D', 'v', 'P', 'X', 'p', '*', 'h',
               '8', '<', '>', 'd', 'H', '+', 'x', '1', '2', '3']
    styles = {m: {'color': distinct_colors[i % len(distinct_colors)],
                  'marker': markers[i % len(markers)]}
              for i, m in enumerate(all_mutants)}

    plot_configs = [
        ('g_folded',   'ΔG_folded vs Salt Concentration',   'ΔG_folded (kcal/mol)',   'dG_folded_vs_salt'),
        ('g_unfolded', 'ΔG_unfolded vs Salt Concentration', 'ΔG_unfolded (kcal/mol)', 'dG_unfolded_vs_salt'),
        ('ddg',        'ΔΔG vs Salt Concentration',         'ΔΔG (kcal/mol)',         'ddG_vs_salt'),
    ]

    for key, title, ylabel, basename in plot_configs:
        # CSV
        csv_path = os.path.join(output_dir, f"{basename}.csv")
        with open(csv_path, 'w') as f:
            f.write('Salt_mM,' + ','.join(all_mutants) + '\n')
            for salt, mM in zip(salts, salt_mM):
                row = [str(int(mM))]
                for m in all_mutants:
                    val = energy_table.get(salt, {}).get(m, {}).get(key)
                    row.append(f"{val:.3f}" if val is not None else '')
                f.write(','.join(row) + '\n')
        log.info(f"  Saved {csv_path}")

        # Plot
        plt.figure(figsize=(12, 7))
        for mutant in all_mutants:
            xs, ys = [], []
            for salt, mM in zip(salts, salt_mM):
                val = energy_table.get(salt, {}).get(mutant, {}).get(key)
                if val is not None:
                    xs.append(mM)
                    ys.append(val)
            if xs:
                plt.plot(xs, ys, marker=styles[mutant]['marker'],
                         linewidth=2, markersize=8,
                         label=mutant, color=styles[mutant]['color'])

        plt.xlabel('Salt Concentration (mM)', fontsize=12, fontweight='bold')
        plt.ylabel(ylabel, fontsize=12, fontweight='bold')
        plt.title(title, fontsize=14, fontweight='bold')
        plt.legend(loc='best', frameon=True, fontsize=10, ncol=2)
        plt.grid(True, alpha=0.3, linestyle='--')
        plt.tight_layout()

        png_path = os.path.join(output_dir, f"{basename}.png")
        plt.savefig(png_path, dpi=300, bbox_inches='tight')
        plt.close()
        log.info(f"  Saved {png_path}")


def main():
    global log

    parser = argparse.ArgumentParser(
        description='Compare folded vs unfolded MCCE runs across salt concentrations')
    parser.add_argument('--folded_dir', default='folded_runs')
    parser.add_argument('--unfolded_dir', default='unfolded_runs')
    parser.add_argument('--output_dir', default='energies_pKashift')
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    log = logging.getLogger('analyze_folding_energy')
    log.setLevel(logging.INFO)
    fmt = logging.Formatter('%(message)s')
    console = logging.StreamHandler(sys.stdout)
    console.setFormatter(fmt)
    log.addHandler(console)
    logfile = logging.FileHandler(os.path.join(args.output_dir, 'analyze_folding_energy.log'), mode='w')
    logfile.setFormatter(fmt)
    log.addHandler(logfile)

    log.info("Discovering folded/unfolded pairs...")
    log.info(f"  Folded directory:   {os.path.abspath(args.folded_dir)}")
    log.info(f"  Unfolded directory: {os.path.abspath(args.unfolded_dir)}")
    pairs_by_salt = discover_pairs(args.folded_dir, args.unfolded_dir)

    if not pairs_by_salt:
        log.info("No matching pairs found!")
        return

    salts = sorted(pairs_by_salt.keys(), key=extract_salt_mM)
    log.info(f"Found {len(salts)} salt concentrations: {', '.join(salts)}")
    for salt in salts:
        log.info(f"  {salt}: {len(pairs_by_salt[salt])} mutant pairs")

    # Process each salt/mutant pair
    energy_table = {}  # energy_table[salt][mutant] = free_energies dict

    log.info(f"\n{'='*95}")
    log.info("Energy Calculations")
    log.info(f"{'='*95}")
    log.info("  For each titratable residue i:")
    log.info("    pKa_shift_i = pKa_i(state) - pKa_sol_i")
    log.info("    where pKa_sol_i is the solution (model) pKa from head3.lst (pKa0 column)")
    log.info("")
    log.info("  Coefficient per residue type:")
    log.info("    Acids  (GLU-, ASP-, TYR-, CTR-): coefficient = +1.364 kcal/mol  (= RT*ln10 at 298 K)")
    log.info("    Bases  (HIS+, LYS+, ARG+, NTG+): coefficient = -1.364 kcal/mol")
    log.info("")
    log.info("  Free energies:")
    log.info("    dG_folded   = SUM_i [ coefficient_i * (pKa_i,folded   - pKa_sol_i) ]")
    log.info("    dG_unfolded = SUM_i [ coefficient_i * (pKa_i,unfolded - pKa_sol_i) ]")
    log.info("    ddG         = dG_folded - dG_unfolded")
    log.info("                = SUM_i [ coefficient_i * (pKa_i,folded - pKa_i,unfolded) ]")
    log.info("")
    log.info("  Interpretation:")
    log.info("    ddG < 0: electrostatics favor folding")
    log.info("    ddG > 0: electrostatics favor unfolding")
    log.info(f"\n{'='*95}")
    log.info("Energy Results")
    log.info(f"{'='*95}")
    log.info(f"  {'Salt':<10s} {'Mutant':<35s} {'Res':>4s} {'dG_folded':>12s} {'dG_unfolded':>12s} {'ddG':>12s}")
    log.info(f"  {'------':<10s} {'------':<35s} {'---':>4s} {'----------':>12s} {'----------':>12s} {'----------':>12s}")

    for salt in salts:
        salt_out = os.path.join(args.output_dir, salt)
        os.makedirs(salt_out, exist_ok=True)
        energy_table[salt] = {}

        for mutant, folded_path, unfolded_path in pairs_by_salt[salt]:
            comparison = compare_pair(folded_path, unfolded_path)
            if not comparison:
                log.info(f"  {salt:<10s} {mutant:<35s} {'no matching residues'}")
                continue

            energies = calculate_free_energies(comparison)
            energy_table[salt][mutant] = energies

            txt_path = os.path.join(salt_out, f"{mutant}_folded_vs_unfolded.txt")
            write_comparison_file(mutant, comparison, energies, txt_path)
            log.info(f"  {salt:<10s} {mutant:<35s} {len(comparison):>4d} "
                     f"{energies['g_folded']:>12.3f} {energies['g_unfolded']:>12.3f} "
                     f"{energies['ddg']:>12.3f}")

    # Plot
    log.info("\nGenerating plots...")
    plot_energies(energy_table, salts, args.output_dir)

    log.info(f"\nDone. All outputs in {args.output_dir}/")


if __name__ == "__main__":
    main()
