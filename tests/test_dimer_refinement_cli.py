from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as tmp:
    prefix = Path(tmp) / "panel"
    base = [binary, "--experimental", "-i", str(Path(tmp) / "missing.fa"), "-o", str(prefix)]
    for flags in [
        ["--dimer-landscape-points", "1"],
        ["--dimer-landscape-points", "101"],
        ["--dimer-landscape-min-cutoff", "-1000"],
        ["--dimer-landscape-max-cutoff", "nan"],
        ["--dimer-landscape-adaptive"],
        ["--dimer-landscape-restarts", "0"],
        ["--dimer-landscape-iterations", "0"],
    ]:
        result = subprocess.run(base + flags, capture_output=True, text=True)
        assert result.returncode and ("dimer" in result.stderr or "Landscape" in result.stderr), result
    result = subprocess.run(base + [
        "--dimer-landscape-points", "10", "--dimer-landscape-adaptive",
        "--dimer-landscape-restarts", "5", "--dimer-landscape-iterations", "20",
        "--dimer-landscape-min-cutoff", "-4500", "--dimer-landscape-max-cutoff", "-2500",
        "--dimer-start-prefix", "previous",
    ], capture_output=True, text=True)
    saved = Path(str(prefix) + ".args").read_text()
    assert "dimer_rounds" not in saved, saved
    for entry in ["dimer_landscape_points = 10", "dimer_landscape_adaptive = 1",
                  "dimer_landscape_min_cutoff = -4500", "dimer_landscape_max_cutoff = -2500",
                  "dimer_start_prefix = previous"]:
        assert entry in saved, saved
    result = subprocess.run(base + ["--args", str(prefix) + ".args"],
                            capture_output=True, text=True)
    assert "10 points [-4500, -2500]" in result.stdout
    assert "Landscape budget: 5 restarts x 20 proposals" in result.stdout
    Path(str(prefix) + ".args").write_text("dimer_rounds = 3\n")
    result = subprocess.run(base + ["--args", str(prefix) + ".args"],
                            capture_output=True, text=True)
    assert "dimer_rounds is ignored" in result.stderr, result.stderr
    result = subprocess.run(base + ["--dimer-rounds", "2"], capture_output=True, text=True)
    assert "--dimer-rounds is retired and ignored" in result.stderr, result.stderr
print("PASS: retired dimer rounds ignored; landscape validation and saved options")
