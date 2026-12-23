"""Check provenance and scope of the authors' provisional calendar."""
import csv
import hashlib
import json
import unittest
from collections import Counter
from datetime import date
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "figures"


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class StudyCalendar(unittest.TestCase):
    def test_single_bottle(self):
        calendar = records(FIGURES / "Fig1/provenance/Study_dates.csv")
        revised = {
            row["recorded_date"]: row["author_timeline"]
            for row in calendar if row["series"].startswith("E1–E12")
        }
        self.assertEqual(revised["2025-01-12"], "2026-04-02")
        archive = json.loads((ROOT / "manifest.json").read_text())["tree"]["files"]
        hashes = {entry["path"]: entry["sha256"] for entry in archive}
        for figure in ("Fig1", "FigS1", "FigS2"):
            data = FIGURES / figure / "raw_data"
            counts = Counter()
            water_only = Counter()
            for entry in records(data / "RAW_DATA_MANIFEST.csv"):
                name = entry["destination_relative_path"]
                path = FIGURES / figure / name
                payload = path.read_bytes()
                self.assertEqual(hashlib.sha256(payload).hexdigest(), entry["destination_sha256"])
                self.assertEqual(len(payload), int(entry["size_bytes"]))
                self.assertEqual(entry["source_sha256"], hashes[figure + "/" + name])
                self.assertEqual(payload, (FIGURES / "Fig1" / name).read_bytes())
                # Reverse just the two added fields and the calendar mapping.
                # Preserve whitespace and the original decimal precision.
                original = bytearray()
                for number, line in enumerate(payload.splitlines(keepends=True)):
                    if not line.strip():
                        original.extend(line)
                        continue
                    body = line.rstrip(b"\r\n")
                    if number == 0:
                        source = body.removesuffix(b",RecordedDate,DateBasis")
                    else:
                        fields = body.split(b",", 8)
                        self.assertEqual(len(fields), 9)
                        column = 5 if name.endswith("weights.csv") else 4
                        fields[column] = fields[7]
                        source = b",".join(fields[:7])
                    original.extend(source + line[len(body):])
                self.assertEqual(hashlib.sha256(original).hexdigest(), entry["source_sha256"])
                for row in records(path):
                    if not row["E"].strip():
                        continue
                    old, new = row["RecordedDate"], row["Date"]
                    if row["E"] in {"E13", "E14"}:
                        self.assertEqual(old, new)
                        water_only[new] += 1
                    else:
                        self.assertIn(row["E"], {f"E{i}" for i in range(1, 13)})
                        self.assertEqual(revised[old], new)
                        self.assertIn("pending", row["DateBasis"])
                        self.assertEqual(date.fromisoformat(new) - date(2026, 4, 2),
                                         date.fromisoformat(old) - date(2025, 1, 12))
                        counts[new] += 1
            self.assertEqual(counts, {f"2026-04-{n:02d}": 49 for n in (3, 5, 7, 10, 12)})
            self.assertEqual(water_only, {f"2025-08-{n}": 8 for n in (18, 21, 24)})

    def test_series_start_only(self):
        folder = FIGURES / "Fig2/source_data"
        sources = {r["animal"]: r for r in records(folder / "panel_C_field_manifest.csv")}
        dates = records(folder / "panel_C_image_dates.csv")
        self.assertEqual({r["animal"] for r in dates}, set(sources))
        self.assertEqual(len(dates), 3)
        for row in dates:
            self.assertEqual(row["source_sha256"], sources[row["animal"]]["source_sha256"])
            self.assertEqual(row["author_reported_series_start"], "2026-04-15")
            self.assertTrue(row["recorded_acquisition_utc"].endswith("Z"))
            self.assertEqual(row["verified_individual_acquisition_date"], "")
            self.assertEqual(row["verified_individual_collection_date"], "")
