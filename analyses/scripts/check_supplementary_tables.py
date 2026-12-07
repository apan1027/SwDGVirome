"""Compare the ordered analysis sheets and their typed values with submission files."""
import argparse
from itertools import zip_longest
from pathlib import Path

from openpyxl import load_workbook
from openpyxl.utils import get_column_letter


def data_rows(sheet):
    # Ignore cells that have only formatting, including trailing empty rows.
    sheet.reset_dimensions()
    pending_empty = 0
    for row in sheet.iter_rows():
        values = [(c.data_type, c.value) if c.value is not None else None for c in row]
        while values and values[-1] is None:
            values.pop()
        if values:
            for _ in range(pending_empty):
                yield []
            pending_empty = 0
            yield values
        else:
            pending_empty += 1


def compare(generated, reference):
    a = load_workbook(generated, read_only=True)
    b = load_workbook(reference, read_only=True)
    try:
        expected = [s for s in b.sheetnames if s.casefold() != "notes"]
        if a.sheetnames != expected:
            raise ValueError(f"{generated.name}: expected sheets {expected}, found {a.sheetnames}")
        count = 0
        for sheet in expected:
            rows = zip_longest(data_rows(a[sheet]), data_rows(b[sheet]))
            for i, (left, right) in enumerate(rows, 1):
                # Submission copies can append column definitions after the generated README.
                if sheet.casefold() == "readme" and left is None:
                    break
                if left != right:
                    for j, pair in enumerate(zip_longest(left or [], right or []), 1):
                        if pair[0] != pair[1]:
                            raise ValueError(f"{generated.name}/{sheet}/{get_column_letter(j)}{i}: {pair}")
                    raise ValueError(f"{generated.name}/{sheet}: different row count")
                count += sum(value is not None for value in left)
        return count
    finally:
        a.close()
        b.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("generated", type=Path)
    parser.add_argument("reference", type=Path)
    args = parser.parse_args()
    for n in range(4, 11):
        filename = f"Supplemental Table S{n}.xlsx"
        count = compare(args.generated / filename, args.reference / filename)
        print(f"S{n}: sheet order and {count:,} populated data/README cells match")
