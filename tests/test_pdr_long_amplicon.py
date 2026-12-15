import random
import subprocess
import sys
import tempfile
from pathlib import Path

binary = Path(sys.argv[1]).resolve()
rng = random.Random(42)
sequence = "".join(rng.choice("ACGT") for _ in range(1140))

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    fasta = root / "target.fa"
    rates = root / "risk.txt"
    output = root / "result"
    fasta.write_text(f">target\n{sequence}\n")
    rates.write_text("0\n" * len(sequence))
    result = subprocess.run(
        [str(binary), "--experimental", "-i", str(fasta), "-o", str(output), "-a", str(rates),
         "--pdr-objective", "site", "--pdr-search", "midpoint",
         "--amplicon-min-length", "1100", "--amplicon-max-length", "1140",
         "--pdr-min-candidates", "1"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    left, right = map(int, output.with_suffix(".pdr").read_text().split())
    assert 1100 <= right - left + 40 <= 1140
    assert 0 <= left < right <= len(sequence) - 40

print("PASS: midpoint traceback for a long amplicon beyond the old table bounds")
