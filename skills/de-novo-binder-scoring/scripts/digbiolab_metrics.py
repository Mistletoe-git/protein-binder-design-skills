"""Retrospective interchain confidence measurements for two existing protein chains.

Adapted from DigBioLab's ipsae_w_ipae.py and its embedded MIT-licensed
ipSAE implementation (Roland Dunbrack, Fox Chase Cancer Center). See
../third_party/NOTICE.md for the upstream header and original license.
"""
from math import fsum


def protein_d0(residue_count):
    """Dunbrack's length scale in angstroms for a protein pair."""
    length = max(27, residue_count)
    return max(1.0, 1.24 * (length - 15) ** (1 / 3) - 1.8)


def measure_direction(matrix, rows, columns, ipsae_cutoff=None):
    """Rows are alignment-frame tokens; columns contain the scored tokens."""
    row_totals = []
    lis_total = 0.0
    lis_count = 0
    best_ipsae = 0.0
    for i in rows:
        directed = [matrix[i][j] for j in columns]
        row_totals.append(fsum(directed))
        low_error = [value for value in directed if value <= 12]
        lis_total += fsum((12 - value) / 12 for value in low_error)
        lis_count += len(low_error)
        if ipsae_cutoff is not None:
            accepted = [value for value in directed if value < ipsae_cutoff]
            if accepted:
                d0 = protein_d0(len(accepted))
                row_score = fsum(1 / (1 + (value / d0) ** 2) for value in accepted)
                best_ipsae = max(best_ipsae, row_score / len(accepted))
    return {
        "mean_pae": fsum(row_totals) / (len(rows) * len(columns)),
        "lis": lis_total / lis_count if lis_count else 0.0,
        "lis_pairs": lis_count,
        "ipsae": None if ipsae_cutoff is None else best_ipsae,
    }

