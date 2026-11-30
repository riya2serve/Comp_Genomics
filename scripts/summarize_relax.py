"""
summarize_relax.py
Read HyPhy RELAX output (.json) for each gene group and write a result table with:
    - k
    - likelihood-ratio statistics
    - p-value 
    - Bonferroni-corrected p-value

    k < 1 -> selection RELAXED on Psitt branches
    k > 1 -> selection INTENSIFIED on Psitt branches 

Usage:
    python3 summarize_relax.py output.csv core.json other.json control.json
"""

import sys
import os
import json
import csv

alpha = 0.05 #standard value; compare against p-value

def omega(fit, branch_set):
    """Return 'w1 (p1%), w2 (p2%), w3 (p3%) for one branch set, if present."""
    try:
        classes = fit["Rate Distributions"][branch_set]
        parts = [f"{c['omega']:.3f} ({100 * c['proportion']:.1f}%)"
                for c in classes.values()]
        return ", ".join(parts)
    except (KeyError, TypeError, AttributeError):
        return "n/a"

def main():
    out_file = sys.argv[1]
    json_files = sys.argv[2:]
    n_tests = len(json_files) #for Bonferroni test correction

    rows = []
    for path in json_files:
        group = os.path.basename(path).replace(".json", "")
        data = json.load(open(path))

        test = data["test results"]
        k = test["relaxation or itensification parameter"]
        lrt = test["LRT"]
        p = test["p-value"]
        p_adj = min(1.0, p * n_tests)

        if p_adj >= alpha:
            result = "no significant change"
        elif k < 1:
            result = "RELAXED"
        else:
            result = "INTENSIFIED"


        alt = data.get("fits", {}).get("RELAX alternative", {})
        rows.append({
            "group": group,
            "k": round(k, 3),
            "LR": round(lrt, 3),
            "p": f"{p:.4g}",
            "p_bonferroni": f"{p_adj:.4g}",
            "result": result,
            "omega_test": omega_classes(alt, "Test"),
            "omega_reference": omega_classes(alt, "Reference"),
        })

    with open(out_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    #Print readable table
    print(f"{'group':<10}{'k':>8}{'LR':>10}{'p':>12}{'p_bonf':>12}   result")
    for r in rows:
        print(f"{r['group']:<10}{r['k']:>8}{r['LR']:>10}{r['p']:>12}"
              f"{r['p_bonferroni']:>12}   {r['result']}")
    print(f"\nWritten to {out_file}")


if __name__ == "__main__":
    main()

