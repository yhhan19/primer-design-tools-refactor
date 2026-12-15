"""Removed experimental repair controls must not be silently accepted."""
from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
help_result = subprocess.run([binary, "--help"], capture_output=True, text=True)
assert help_result.returncode == 0
assert "--panel-repair" not in help_result.stdout + help_result.stderr
with tempfile.TemporaryDirectory() as tmp:
    output = Path(tmp) / "panel"
    base = [binary, "-i", str(Path(tmp) / "missing.fa"), "-o", str(output)]
    for flag in ("--panel-repair", "--panel-repair-python"):
        result = subprocess.run(base + [flag, "python3"], capture_output=True, text=True)
        assert result.returncode == 2 and flag in result.stderr
    args = Path(tmp) / "obsolete.args"
    for key, value in (("panel_repair", "0"), ("panel_repair", "1"),
                       ("panel_repair_python", "python3")):
        args.write_text(f"{key} = {value}\n")
        result = subprocess.run(base + ["--args", str(args)], capture_output=True, text=True)
        assert result.returncode == 2 and "Unknown key" in result.stderr and key in result.stderr
    subprocess.run(base, capture_output=True)
    saved = Path(str(output) + ".args").read_text()
    assert "panel_repair" not in saved
print("PASS: removed repair options/config keys rejected and absent from help/saved settings")
