import unittest
from main import analyze, parse_formula

class ChemFormulaTests(unittest.TestCase):
    def test_water_mass(self):
        self.assertAlmostEqual(analyze("H2O")["molar_mass_g_mol"], 18.015, places=3)
    def test_nested_group(self):
        self.assertEqual(parse_formula("Ca(OH)2"), {"Ca":1,"O":2,"H":2})
    def test_hydrate(self):
        self.assertEqual(parse_formula("CuSO4.5H2O")["H"], 10)
    def test_unknown_element(self):
        with self.assertRaises(ValueError):
            parse_formula("Xx2")

if __name__ == "__main__":
    unittest.main()
