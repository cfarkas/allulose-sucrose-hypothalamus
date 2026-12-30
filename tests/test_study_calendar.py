"""Check provenance and scope of the authors' confirmed calendar."""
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
        self.assertEqual(revised["2025-01-12"], "2025-04-02")
        original_by_date = {updated: source for source, updated in revised.items()}
        self.assertEqual(len(original_by_date), len(revised))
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
                # Recover dates and source labels before checking the archived SHA-256.
                # Preserve whitespace and the original decimal precision.
                original = bytearray()
                for number, line in enumerate(payload.splitlines(keepends=True)):
                    if not line.strip():
                        original.extend(line)
                        continue
                    body = line.rstrip(b"\r\n")
                    if number == 0:
                        source = body.removesuffix(b",ArchivedTreatment").removesuffix(b",RecordedDate,DateBasis")
                    else:
                        if name.endswith("weights.csv"):
                            row_data, archived = body.rsplit(b",", 1)
                        else:
                            row_data = body
                        fields = row_data.split(b",", 8)
                        if name.endswith("weights.csv"):
                            if fields[0] == b"E10":
                                self.assertEqual(fields[1], b"Water")
                            else:
                                self.assertEqual(fields[1], archived)
                            fields[1] = archived
                        self.assertEqual(len(fields), 9)
                        column = 5 if name.endswith("weights.csv") else 4
                        self.assertEqual(fields[column], fields[7])
                        working = fields[column].decode()
                        fields[column] = original_by_date.get(working, working).encode()
                        source = b",".join(fields[:7])
                    original.extend(source + line[len(body):])
                self.assertEqual(hashlib.sha256(original).hexdigest(), entry["source_sha256"])
                for row in records(path):
                    if not row["E"].strip():
                        continue
                    new = row["Date"]
                    self.assertEqual(row["RecordedDate"], new)
                    old = original_by_date.get(new, new)
                    if row["E"] in {"E13", "E14"}:
                        self.assertEqual(old, new)
                        water_only[new] += 1
                    else:
                        self.assertIn(row["E"], {f"E{i}" for i in range(1, 13)})
                        self.assertEqual(revised[old], new)
                        self.assertIn("Author-confirmed", row["DateBasis"])
                        self.assertEqual(date.fromisoformat(new) - date(2025, 4, 2),
                                         date.fromisoformat(old) - date(2025, 1, 12))
                        counts[new] += 1
            self.assertEqual(counts, {f"2025-04-{n:02d}": 49 for n in (3, 5, 7, 10, 12)})
            self.assertEqual(water_only, {f"2025-08-{n}": 8 for n in (18, 21, 24)})

    def test_transfer(self):
        rows = records(FIGURES / "Fig1/raw_data/weights.csv")
        water = [r for r in rows if r["E"] == "E10" and r["AnimalID"] == "FR5-4"]
        initial = [r for r in rows if r["E"] == "E2" and r["AnimalID"] == "FR5-4"]
        self.assertEqual(len(water), 5)
        self.assertEqual(len(initial), 5)
        self.assertEqual({r["Treatment"] for r in water}, {"Water"})
        self.assertEqual({r["Treatment"] for r in initial}, {"Allulose"})
        self.assertEqual([r["Date"] for r in water if float(r["BodyWeight"]) > 0], ["2025-04-12"])
        self.assertEqual([r["Date"] for r in initial if float(r["BodyWeight"]) > 0],
                         ["2025-04-03", "2025-04-05", "2025-04-07"])

    def test_series_start_only(self):
        folder = FIGURES / "Fig2/source_data"
        sources = {r["animal"]: r for r in records(folder / "panel_C_field_manifest.csv")}
        dates = records(folder / "panel_C_image_dates.csv")
        self.assertEqual({r["animal"] for r in dates}, set(sources))
        self.assertEqual(len(dates), 3)
        for row in dates:
            self.assertEqual(row["source_sha256"], sources[row["animal"]]["source_sha256"])
            self.assertEqual(row["author_reported_series_start"], "2025-04-15")
            self.assertTrue(row["recorded_acquisition_utc"].endswith("Z"))
            acquired = row["recorded_acquisition_utc"][:10]
            self.assertEqual(row["verified_individual_acquisition_date"], acquired)
            self.assertEqual(acquired, {"Water": "2025-06-17", "Sucrose": "2025-08-04",
                                       "Allulose": "2025-08-06"}[row["condition"]])
            self.assertLess(row["author_reported_series_start"], acquired)
            self.assertEqual(row["verified_individual_collection_date"], "")

    def test_water_only_weight_cells(self):
        source = {(r["E"], r["AnimalID"], r["Date"]): float(r["BodyWeight"])
                  for r in records(FIGURES / "Fig1/raw_data/weights.csv")
                  if r["E"] in ("E13", "E14")}
        self.assertEqual(len(source), 18)
        fixed = records(FIGURES / "FigS4/source_data/Hoja_2_weight_corrections.csv")
        self.assertEqual(len(fixed), 16)
        self.assertEqual(len({r["cell"] for r in fixed}), 16)
        for row in fixed:
            self.assertEqual(row["sheet"], "Hoja 2")
            key = (row["cage"], row["animal"], row["reading_date"])
            self.assertEqual(source[key], float(row["corrected_weight_g"]))

    def test_npy_m_date_and_key(self):
        folder = FIGURES / "FigS5"
        mapped, = records(folder / "source_data/NPY_M_acquisition_date.csv")
        samples = records(folder / "provenance/inclusion_NPY_M_20260908/sample_manifest.csv")
        target, = [r for r in samples if r["sample_id"] == "NPY-M"]
        self.assertEqual(len(samples), 9)
        self.assertEqual(target["date"], "2026-07-06")
        self.assertEqual(target["date"], mapped["acquisition_date"])
        self.assertEqual(target["acquisition_id"], mapped["acquisition_id"])
        self.assertEqual(target["acquisition_id"], "2026-07-10_NPY-M_Water")
        self.assertEqual(Counter(r["date"] for r in samples),
                         {"2026-07-06": 1, "2026-07-09": 5, "2026-07-10": 3})
