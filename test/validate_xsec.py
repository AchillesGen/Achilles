#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2018-2026 Achilles Developers
# SPDX-License-Identifier: GPL-3.0-or-later


import sys
import math
import re
from typing import Tuple, Optional
import argparse


EXPECTED = {
    "run_electron_12C_SF_500":  [1.75967e5, 7.88041e1],
    "run_electron_12C_SF_1000": [3.68880e4, 1.80475e1],
    "run_electron_12C_SF_2000": [5.61866e3, 2.45236e0],
    "run_electron_1H_SF_500": [2.89251e4, 9.17917e0],
    "run_electron_1H_SF_1000": [5.72817e3, 1.88776e0],
    "run_electron_1H_SF_2000": [7.88968e2, 2.38633e-1],
    "run_electron_1N_SF_500": [6.76242e2, 2.61392e-1],
    "run_electron_1N_SF_1000": [3.61335e2, 1.20081e-1],
    "run_electron_1N_SF_2000": [1.20173e2, 3.64268e-2],
    "run_nue_12C_SF_500":  [4.05979e-5, 1.90439e-8],
    "run_nue_12C_SF_1000": [5.72067e-5, 2.40873e-8],
    "run_nue_12C_SF_2000": [6.10140e-5, 2.73874e-8],
    "run_nue_1N_SF_500": [8.22109e-6, 2.24035e-10],
    "run_nue_1N_SF_1000": [1.02528e-5, 3.39532e-10],
    "run_nue_1N_SF_2000": [1.00604e-5, 5.60216e-10],
    "run_nuebar_12C_SF_500":  [1.06739e-5, 5.26641e-9],
    "run_nuebar_12C_SF_1000": [2.13327e-5, 1.00923e-8],
    "run_nuebar_12C_SF_2000": [3.47148e-5, 1.69763e-8],
    "run_nuebar_1H_SF_500": [2.23931e-6, 2.82752e-10],
    "run_nuebar_1H_SF_1000": [3.86819e-6, 3.16304e-10],
    "run_nuebar_1H_SF_2000": [5.64040e-6, 6.70323e-10],
}


def extract_xsec(filename: str) -> Optional[Tuple[float, float]]:
    """
    Extract the cross section and error from the summary table in the log file:
    the Total row when there are several process groups, otherwise the only row.
    """
    number = r"[-+]?\d\.\d+[eE][-+]?\d+"
    try:
        with open(filename, 'r') as f:
            lines = f.read().splitlines()
    except OSError as e:
        print(f"Error: Could not read {filename}: {e}")
        return None

    header = next((i for i, line in enumerate(lines) if "Process group" in line), None)
    if header is None:
        print("Error: Could not find the cross section table in the log file")
        return None

    rows = []
    for line in lines[header + 1:]:
        # The table ends at the first line without a border
        if not re.search(r"[│|─\-]", line):
            break
        values = re.findall(number, line)
        if len(values) >= 2:
            rows.append((line, float(values[0]), float(values[1])))
    total = [row for row in rows if re.search(r"\bTotal\b", row[0])]
    if total:
        return total[0][1:]
    if len(rows) == 1:
        return rows[0][1:]
    print("Error: Could not find the total cross section in the log file")
    return None


def calculate_significance(measured: float, measured_err: float,
                           expected: float, expected_err: float) -> float:
    """
    Calculate the statistical significance between measured and expected values.

    Args:
        measured: Measured value
        measured_err: Error on measured value
        expected: Expected value
        expected_err: Error on expected value

    Returns:
        Number of standard deviations between the measurements
    """
    diff = abs(measured - expected)
    combined_err = math.sqrt(measured_err**2 + expected_err**2)
    return diff / combined_err


def main():
    # Set up argument parser
    parser = argparse.ArgumentParser(description='Validate cross section measurements.')
    parser.add_argument('logfile', help='Path to the log file')
    parser.add_argument('name', type=str,
                        help='Name of the example ran')
    parser.add_argument('--threshold', type=float, default=3.0,
                        help='Significance threshold in sigma (default: 3.0)')

    # Parse arguments
    args = parser.parse_args()

    # Extract values from log file
    result = extract_xsec(args.logfile)
    if result is None:
        sys.exit(1)

    measured_value, measured_error = result
    expected_value, expected_error = EXPECTED[args.name]

    # Calculate significance
    n_sigma = calculate_significance(measured_value, measured_error,
                                     expected_value, expected_error)

    # Print results
    print(f"\nMeasured Cross Section: {measured_value:.6e} ± {measured_error:.6e}")
    print(f"Expected Cross Section: {expected_value:.6e} ± {expected_error:.6e}")
    print(f"Statistical Significance: {n_sigma:.3f} sigma")

    # Evaluate compatibility
    if n_sigma < args.threshold:
        print(f"\nPASS: Values are compatible (less than {args.threshold} sigma difference)")
        sys.exit(0)
    else:
        print(f"\nFAIL: Values differ by {n_sigma:.3f} sigma (threshold: {args.threshold} sigma)")
        sys.exit(1)


if __name__ == "__main__":
    main()
