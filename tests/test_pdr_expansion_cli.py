"""Native expansion integration: acceptance, clipping, incumbent, reports and reference scan."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

binary = str(Path(sys.argv[1]).resolve())
root = Path(__file__).resolve().parents[1]
source = root / "scripts/aligned_sequences/segment_10.aligned.fasta"


def rows(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def bed(path):
    result = {}
    for line in Path(path).read_text().splitlines():
        row = line.split("\t")
        result[row[3]] = tuple(row[:7])
    return result


with tempfile.TemporaryDirectory(prefix="dpro expansion ") as tmp:
    tmp = Path(tmp)
    # Dimer repair only: binding moves (on by default) are covered by test_binding_search_cli.
    base = [binary, "--experimental", "--separate-svgs", "-i", str(source), "--dimer-iterations", "5", "--dimer-objectives", "min-affected-primers",
            "--pdr-expansion-binding-rounds", "0"]

    def run(prefix, extra=()):
        result = subprocess.run(base + ["-o", str(prefix)] + list(extra),
                                cwd=root, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr[-2000:] + result.stdout[-2000:]
        return result

    disabled = tmp / "disabled"
    run(disabled, ["--no-pdr-expansion"])
    assert not Path(str(disabled) + ".expansion.tsv").exists()
    assert "pdr_expansion = 0" in Path(str(disabled) + ".args").read_text()

    no_affected = tmp / "no affected"
    run(no_affected, ["--dimer-dg-cutoff", "-10000"])
    # A clean panel has no blockers: the loop stops without widening anything.
    rounds_footer = Path(str(no_affected) + ".expansion-rounds.tsv").read_text()
    assert "# stop_reason\tno_affected_primers" in rounds_footer
    assert "# completed_rounds\t0" in rounds_footer
    assert bed(str(no_affected) + ".bed") == bed(str(no_affected) + ".before-expansion.bed")

    # A small background still exercises both initial and expansion-specific screening.
    reference = tmp / "background.fa"
    reference.write_text(">background\n" + "A" * 2000 + "\n")
    accepted = tmp / "expanded"
    result = run(accepted, ["--pdr-expansion", "--dimer-dg-cutoff", "-1500",
                            "--dimer-landscape-points", "2", "--dimer-landscape-restarts", "2",
                            "--dimer-landscape-iterations", "5",
                            "-r", str(reference), "-C", "1000", "-B", "1000", "-t", "1"])
    assert result.stdout.count("Running: Phase 1: optimization") == 1
    assert "# status\taccepted" in Path(str(accepted) + ".expansion.tsv").read_text()
    audit_lines = [line for line in Path(str(accepted) + ".expansion.tsv").read_text().splitlines()
                   if not line.startswith("#")]
    audit = list(csv.DictReader(audit_lines, delimiter="\t"))
    assert sum(int(r["new_pairs_before_screening"]) for r in audit) > 0
    assert Path(str(accepted) + ".expanded.offtarget-amplicons.tsv").exists()
    before = rows(str(accepted) + ".before-expansion.dimer-summary.tsv")
    after = rows(str(accepted) + ".dimer-summary.tsv")
    assert sum(int(r["affected_primers"]) for r in after) < sum(int(r["affected_primers"]) for r in before)
    assert len(bed(str(accepted) + ".bed")) == len(bed(str(accepted) + ".before-expansion.bed"))
    for pool in (1, 2):
        old_nodes = rows(str(accepted) + f".before-expansion.pool{pool}.kpartite.nodes.tsv")
        new_nodes = rows(str(accepted) + f".pool{pool}.kpartite.nodes.tsv")
        identity = lambda r: (r["partition_id"], r["candidate_1based"], r["sequence"], r["start"], r["length"])
        assert set(map(identity, old_nodes)) <= set(map(identity, new_nodes))
    cores = set()
    for pool in (1, 2):
        for row in rows(str(accepted) + f".before-expansion.pool{pool}.kpartite.nodes.tsv"):
            cores.update((int(row["pdr_left"]), int(row["pdr_right"])))
    windows = rows(str(accepted) + ".pdr-windows.tsv")
    for row in audit:
        for side in ("left", "right"):
            lo, hi = int(row[side + "_start"]), int(row[side + "_end"])
            assert any(lo <= start and hi >= start + 40 and start - lo <= 20 and hi - start - 40 <= 20
                       for start in cores)
    for previous, current in zip(windows, windows[1:]):
        ls, le, rs, re = (int(current[k]) for k in ("left_start", "left_end", "right_start", "right_end"))
        pls, ple, prs, pre = (int(previous[k]) for k in ("left_start", "left_end", "right_start", "right_end"))
        assert le <= prs
    for previous, current in zip(windows, windows[2:]):
        assert int(previous['right_end']) <= int(current['left_start'])
    final_bed = bed(str(accepted) + ".bed")
    for name, left in final_bed.items():
        if left[5] != "+":
            continue
        right = final_bed[name.replace("_LEFT_1", "_RIGHT_1")]
        assert 252 <= int(right[2]) - int(left[1]) <= 420
    # Previously accepted choices remain available. Every new alternative obeys
    # expansion-specific terminal coverage and product constraints.
    for pool in (1, 2):
        nodes = {r['node_id']: r for r in rows(str(accepted) + f'.pool{pool}.kpartite.nodes.tsv')}
        allowed = rows(str(accepted) + f'.pool{pool}.kpartite.allowed_pairs.tsv')
        old_nodes = {r['node_id']: r for r in rows(str(accepted) + f'.before-expansion.pool{pool}.kpartite.nodes.tsv')}
        old_allowed = rows(str(accepted) + f'.before-expansion.pool{pool}.kpartite.allowed_pairs.tsv')
        def signature(pair, nodes):
            return tuple((nodes[pair[k]]['partition_id'], nodes[pair[k]]['candidate_1based'],
                          nodes[pair[k]]['sequence'], nodes[pair[k]]['start'], nodes[pair[k]]['length'])
                         for k in ('left_node_id', 'right_node_id'))
        old_choices = {signature(pair, old_nodes) for pair in old_allowed}
        assert old_choices <= {signature(pair, nodes) for pair in allowed}
        original_bed = bed(str(accepted) + '.before-expansion.bed')
        covered_start = min(int(r[1]) for r in original_bed.values() if r[5]=='+')
        covered_end = max(int(r[2]) for r in original_bed.values() if r[5]=='-')
        for pair in allowed:
            left = nodes[pair['left_node_id']]
            right = nodes[pair['right_node_id']]
            assert 252 <= int(right['start']) + int(right['length']) - int(left['start']) <= 420
            if signature(pair, nodes) not in old_choices:
                if pool == 1:
                    assert int(left['start']) <= covered_start+20
                else:
                    assert int(right['start']) + int(right['length']) >= covered_end-20
        # Whichever old/new pairs win, the final panel preserves coverage.
        assert min(int(r[1]) for r in final_bed.values() if r[5]=='+') <= covered_start+20
        assert max(int(r[2]) for r in final_bed.values() if r[5]=='-') >= covered_end-20
    assert Path(str(accepted) + '.expanded.bed').exists()
    assert Path(str(accepted) + '.expanded.coverage.svg').exists()
    assert Path(str(accepted) + '.expanded.pdr-windows.tsv').exists()
    assert Path(str(accepted) + '.before-expansion.landscape.svg').exists()
    assert Path(str(accepted) + '.landscape.svg').read_text() == Path(str(accepted) + '.expanded.landscape.svg').read_text()
    svg_path = tmp / 'comparison.svg'
    subprocess.run([sys.executable, str(root / 'scripts/plot_pdr_expansion.py'),
                    str(accepted), '-o', str(svg_path)], cwd=root, check=True,
                   capture_output=True, text=True)
    svg = ET.parse(svg_path).getroot()
    underlines = [n for n in svg.iter() if n.get('class') == 'affected-underline']
    assert not underlines
    assert all(n.get('data-worst-dg') is not None for n in svg.iter() if n.get('data-primer-id'))
    assert len([n for n in svg.iter() if n.get('class') == 'pdr-original']) == 8
    no_links_path = tmp / 'comparison-no-links.svg'
    subprocess.run([sys.executable, str(root / 'scripts/plot_pdr_expansion.py'),
                    str(accepted), '--no-links', '-o', str(no_links_path)], cwd=root, check=True,
                   capture_output=True, text=True)
    no_links = ET.parse(no_links_path).getroot()
    assert not any(n.get('class') in ('shift', 'dimer-connection', 'dimer-links', 'toggle') for n in no_links.iter())
    assert len([n for n in no_links.iter() if n.get('class') == 'affected-underline']) == len(underlines)
    assert len([n for n in no_links.iter() if n.get('class') == 'pdr-original']) == 8
    # Final MSA reports must contain each selected pair, including new candidates.
    for index in range(2):
        options = rows(str(accepted) + f".segment0.pdr{index}.pair-msa.tsv")
        name = f"segment_10.aligned_{index + 1}"
        left, right = final_bed[name + "_LEFT_1"], final_bed[name + "_RIGHT_1"]
        assert any(r["left_reference_sequence"] == left[6] and
                   r["right_reference_sequence"] == right[6] for r in options)
    roundtrip = tmp / "roundtrip"
    run(roundtrip, ["--args", str(accepted) + ".args", "-o", str(roundtrip)])
    assert "# status\taccepted" in Path(str(roundtrip) + ".expansion.tsv").read_text()

    no_improvement = tmp / "no improvement"
    run(no_improvement, ["--pdr-expansion", "--dimer-dg-cutoff", "1000000"])
    assert "# status\tretained_original_objective" in Path(str(no_improvement) + ".expansion.tsv").read_text()
    assert bed(str(no_improvement) + ".bed") == bed(str(no_improvement) + ".before-expansion.bed")

    for extra in (["--pdr-expansion-bases", "0"], ["--pdr-expansion-bases", "-1"],
                  ["--pdr-expansion", "--pdr-search", "fixed"]):
        result = subprocess.run(base + ["-o", str(tmp / "invalid")] + extra,
                                cwd=root, capture_output=True, text=True)
        assert result.returncode == 2 and ("expansion" in result.stderr or "expand-" in result.stderr)
print("PASS: optional native expansion, new pairs, reference filtering, stable old indices, final reports and saved settings")
