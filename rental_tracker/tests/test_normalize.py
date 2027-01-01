"""Unit tests for address normalization, property types, and Bay Area subregion mapping."""

import unittest

from rental_tracker.normalize import (
    build_canonical_address_key,
    classify_bay_area_subregion,
    compute_payload_hash,
    extract_and_normalize_address,
    normalize_property_type,
)


class TestNormalize(unittest.TestCase):
    def test_suffix_and_directional_equivalence(self) -> None:
        k1 = build_canonical_address_key("123 North Main Street", None, "San Mateo", "CA", "94401-1234")
        k2 = build_canonical_address_key("123 N Main St.", "", "san mateo", "ca", "94401")
        self.assertEqual(k1, k2)

    def test_unit_preservation_prevents_collapse(self) -> None:
        k_a = build_canonical_address_key("845 Cuesta Drive Unit A", None, "Mountain View", "CA", "94040")
        k_b = build_canonical_address_key("845 Cuesta Dr", "#B", "Mountain View", "CA", "94040")
        k_a2 = build_canonical_address_key("845 Cuesta Dr", "Apt A", "Mountain View", "CA", "94040")
        self.assertNotEqual(k_a, k_b)
        self.assertEqual(k_a, k_a2)
        line1, unit = extract_and_normalize_address("845 Cuesta Drive #4B", None)
        self.assertEqual(line1, "845 CUESTA DR")
        self.assertEqual(unit, "UNIT 4B")

    def test_property_type_mapping(self) -> None:
        self.assertEqual(normalize_property_type("SFR"), "Single Family")
        self.assertEqual(normalize_property_type("single-family"), "Single Family")
        self.assertEqual(normalize_property_type("Townhome"), "Townhouse")
        self.assertEqual(normalize_property_type("Condominium"), "Condo")
        self.assertEqual(normalize_property_type("duplex"), "Multi-Family")

    def test_subregion_classification(self) -> None:
        self.assertEqual(classify_bay_area_subregion("Palo Alto", "Santa Clara", "94301"), "Peninsula")
        self.assertEqual(classify_bay_area_subregion("San Mateo", "San Mateo", "94403"), "Peninsula")
        self.assertEqual(classify_bay_area_subregion("Mountain View", "Santa Clara", "94040"), "South Bay")
        self.assertEqual(classify_bay_area_subregion("San Jose", "Santa Clara", "95125"), "South Bay")
        self.assertEqual(classify_bay_area_subregion("San Francisco", "San Francisco", "94110"), "San Francisco")
        self.assertEqual(classify_bay_area_subregion("Tucson", "Pima", "85701"), "Other")

    def test_payload_hash_order_independent(self) -> None:
        h1 = compute_payload_hash({"b": 2, "a": 1})
        h2 = compute_payload_hash({"a": 1, "b": 2})
        self.assertEqual(h1, h2)


if __name__ == "__main__":
    unittest.main()
