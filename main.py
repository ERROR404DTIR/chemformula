#!/usr/bin/env python3
"""Offline parser and molar-mass calculator for common neutral formulas."""
import argparse, json, re, sys

WEIGHTS = {"H":1.008,"He":4.0026,"Li":6.94,"Be":9.0122,"B":10.81,"C":12.011,"N":14.007,"O":15.999,"F":18.998,"Ne":20.180,"Na":22.990,"Mg":24.305,"Al":26.982,"Si":28.085,"P":30.974,"S":32.06,"Cl":35.45,"Ar":39.948,"K":39.098,"Ca":40.078,"Sc":44.956,"Ti":47.867,"V":50.942,"Cr":51.996,"Mn":54.938,"Fe":55.845,"Co":58.933,"Ni":58.693,"Cu":63.546,"Zn":65.38,"Ga":69.723,"Ge":72.630,"As":74.922,"Se":78.971,"Br":79.904,"Kr":83.798,"Ag":107.868,"Cd":112.414,"Sn":118.710,"I":126.904,"Ba":137.327,"Pt":195.084,"Au":196.967,"Hg":200.592,"Pb":207.2}

def parse_segment(text):
    def group(index, nested=False):
        counts = {}
        while index < len(text):
            char = text[index]
            if char == ")":
                if not nested:
                    raise ValueError("unexpected closing parenthesis")
                return counts, index + 1
            if char == "(":
                inner, index = group(index + 1, True)
                start = index
                while index < len(text) and text[index].isdigit():
                    index += 1
                multiplier = int(text[start:index] or "1")
                for element, count in inner.items():
                    counts[element] = counts.get(element, 0) + count * multiplier
                continue
            if not char.isupper():
                raise ValueError(f"unexpected character {char!r} at position {index + 1}")
            element = char
            index += 1
            if index < len(text) and text[index].islower():
                element += text[index]
                index += 1
            if element not in WEIGHTS:
                raise ValueError(f"unsupported element: {element}")
            start = index
            while index < len(text) and text[index].isdigit():
                index += 1
            count = int(text[start:index] or "1")
            if count < 1:
                raise ValueError("atom counts must be positive")
            counts[element] = counts.get(element, 0) + count
        if nested:
            raise ValueError("unclosed parenthesis")
        return counts, index
    result, end = group(0)
    if end != len(text) or not result:
        raise ValueError("empty or incomplete formula")
    return result

def parse_formula(formula):
    formula = formula.replace("·", ".")
    if not formula or formula.startswith(".") or formula.endswith("."):
        raise ValueError("invalid hydrate separator")
    total = {}
    for segment in formula.split("."):
        match = re.match(r"^(\d+)(.+)$", segment)
        coefficient = int(match.group(1)) if match else 1
        body = match.group(2) if match else segment
        counts = parse_segment(body)
        for element, count in counts.items():
            total[element] = total.get(element, 0) + count * coefficient
    return total

def analyze(formula):
    atoms = parse_formula(formula)
    mass = sum(WEIGHTS[element] * count for element, count in atoms.items())
    composition = {element: round(WEIGHTS[element] * count / mass * 100, 4) for element, count in sorted(atoms.items())}
    return {"formula": formula, "atoms": dict(sorted(atoms.items())), "molar_mass_g_mol": round(mass, 5), "mass_percent": composition}

def self_test():
    assert abs(analyze("H2O")["molar_mass_g_mol"] - 18.015) < 0.001
    assert parse_formula("Ca(OH)2") == {"Ca":1,"O":2,"H":2}
    assert parse_formula("CuSO4·5H2O")["H"] == 10
    print("ChemFormula self-test: OK")

def main():
    ap = argparse.ArgumentParser(description="Calculate molar mass from a neutral chemical formula.")
    ap.add_argument("formula", nargs="?")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return 0
    if not args.formula:
        ap.error("formula is required")
    try:
        result = analyze(args.formula)
    except ValueError as exc:
        print(f"formula error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(f"{result['formula']}: {result['molar_mass_g_mol']:.5f} g/mol")
        print("Atoms: " + ", ".join(f"{e}={n}" for e,n in result["atoms"].items()))
        print("Mass %: " + ", ".join(f"{e}={v:.2f}" for e,v in result["mass_percent"].items()))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
