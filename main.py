#!/usr/bin/env python3
"""Offline parser and molar-mass calculator for common neutral formulas."""
import argparse, json, re, sys

WEIGHTS={"H":1.008,"He":4.0026,"Li":6.94,"Be":9.0122,"B":10.81,"C":12.011,"N":14.007,"O":15.999,"F":18.998,"Ne":20.180,"Na":22.990,"Mg":24.305,"Al":26.982,"Si":28.085,"P":30.974,"S":32.06,"Cl":35.45,"Ar":39.948,"K":39.098,"Ca":40.078,"Sc":44.956,"Ti":47.867,"V":50.942,"Cr":51.996,"Mn":54.938,"Fe":55.845,"Co":58.933,"Ni":58.693,"Cu":63.546,"Zn":65.38,"Ga":69.723,"Ge":72.630,"As":74.922,"Se":78.971,"Br":79.904,"Kr":83.798,"Ag":107.868,"Cd":112.414,"Sn":118.710,"I":126.904,"Ba":137.327,"Pt":195.084,"Au":196.967,"Hg":200.592,"Pb":207.2}

def parse_segment(text):
    def group(i, nested=False):
        counts={}
        while i<len(text):
            ch=text[i]
            if ch==")":
                if not nested: raise ValueError("unexpected closing parenthesis")
                return counts,i+1
            if ch=="(":
                inner,i=group(i+1,True)
                start=i
                while i<len(text) and text[i].isdigit(): i+=1
                multiplier=int(text[start:i] or "1")
                for el,n in inner.items(): counts[el]=counts.get(el,0)+n*multiplier
                continue
            if not ch.isupper(): raise ValueError(f"unexpected character {ch!r} at position {i+1}")
            el=ch; i+=1
            if i<len(text) and text[i].islower(): el+=text[i]; i+=1
            if el not in WEIGHTS: raise ValueError(f"unsupported element: {el}")
            start=i
            while i<len(text) and text[i].isdigit(): i+=1
            count=int(text[start:i] or "1")
            if count<1: raise ValueError("atom counts must be positive")
            counts[el]=counts.get(el,0)+count
        if nested: raise ValueError("unclosed parenthesis")
        return counts,i
    result,end=group(0)
    if end!=len(text) or not result: raise ValueError("empty or incomplete formula")
    return result

def parse_formula(formula):
    formula=formula.replace("·",".")
    if not formula or formula.startswith(".") or formula.endswith("."): raise ValueError("invalid hydrate separator")
    total={}
    for segment in formula.split("."):
        match=re.match(r"^(\\d+)(.+)$",segment)
        coefficient=int(match.group(1)) if match else 1
        body=match.group(2) if match else segment
        counts=parse_segment(body)
        for el,n in counts.items(): total[el]=total.get(el,0)+n*coefficient
    return total

def analyze(formula):
    atoms=parse_formula(formula)
    mass=sum(WEIGHTS[e]*n for e,n in atoms.items())
    composition={e:round(WEIGHTS[e]*n/mass*100,4) for e,n in sorted(atoms.items())}
    return {"formula":formula,"atoms":dict(sorted(atoms.items())),"molar_mass_g_mol":round(mass,5),"mass_percent":composition}

def self_test():
    assert abs(analyze("H2O")["molar_mass_g_mol"]-18.015)<0.001
    assert parse_formula("Ca(OH)2")=={"Ca":1,"O":2,"H":2}
    assert parse_formula("CuSO4·5H2O")["H"]==10
    print("ChemFormula self-test: OK")

def main():
    ap=argparse.ArgumentParser(description="Calculate molar mass from a neutral chemical formula.")
    ap.add_argument("formula",nargs="?"); ap.add_argument("--json",action="store_true"); ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args()
    if a.self_test: self_test(); return 0
    if not a.formula: ap.error("formula is required")
    try: result=analyze(a.formula)
    except ValueError as exc: print(f"formula error: {exc}",file=sys.stderr); return 2
    if a.json: print(json.dumps(result,indent=2))
    else:
        print(f"{result['formula']}: {result['molar_mass_g_mol']:.5f} g/mol")
        print("Atoms: "+", ".join(f"{e}={n}" for e,n in result["atoms"].items()))
        print("Mass %: "+", ".join(f"{e}={v:.2f}" for e,v in result["mass_percent"].items()))
    return 0
if __name__=="__main__": raise SystemExit(main())
