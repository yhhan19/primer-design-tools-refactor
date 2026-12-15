"""Recover above-cutoff energies from saved graphs; keep SVG severity independent of cutoff."""
from pathlib import Path
import sys
import tempfile
import xml.etree.ElementTree as E

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
from svg_dimer import NS, dimer_color, load_energies, read_bed, recolor_coverage

assert dimer_color(0) == dimer_color(-2000) == 'rgb(228,228,231)'
assert dimer_color(-2500) == 'rgb(184,160,239)'
assert dimer_color(-3000) == 'rgb(139,92,246)'
assert dimer_color(-4000) == dimer_color(-12000) == 'rgb(30,27,75)'
assert dimer_color(None) == '#9ca3af'

with tempfile.TemporaryDirectory() as directory:
    prefix = str(Path(directory)/'panel')
    names = ['target_1_LEFT_1', 'target_1_RIGHT_1', 'target_2_LEFT_1', 'target_2_RIGHT_1']
    rows = []
    root = E.Element(NS+'svg')
    E.SubElement(root, NS+'text', {'class': 'label'}).text = 'target'
    for index, name in enumerate(names):
        rows.append('\t'.join(map(str, ['target', index*10, index*10+4, name, 1,
                    '+' if index % 2 == 0 else '-', 'ACGT', 'NONE_BELOW_CUTOFF', 0, '.', -10000, '.'])))
        E.SubElement(root, NS+'polygon', {'data-primer-id': name, 'class': 'primer bad-dimer'})
        E.SubElement(root, NS+'text', {'class': 'primer-label bad-dimer-label'}).text = 'L1*'
    E.SubElement(root, NS+'g', id='dimer-connections')
    E.ElementTree(root).write(prefix+'.coverage.svg')
    Path(prefix+'.bed').write_text('\n'.join(rows)+'\n')
    Path(prefix+'.pool1.kpartite.nodes.tsv').write_text(
        'node_id\tsegment_id\tside\tstart\tlength\tsequence\n' + ''.join(
            f'{i}\t0\t{"L" if i%2 == 0 else "R"}\t{i*10}\t4\tACGT\n' for i in range(4)) +
        '99\t0\tL\t99\t4\tAAAA\n')
    Path(prefix+'.pool1.kpartite.edges.tsv').write_text(
        'source\ttarget\tweight_cal_per_mol\n'
        '0\t1\t-1000\n0\t2\t-2000\n0\t3\t-6000\n'
        '1\t2\t-500\n1\t3\t-1500\n2\t3\t-800\n0\t99\t-20000\n')
    bed = read_bed(prefix)
    load_energies(prefix, bed, ['target'], root)
    assert [p['worst_dg'] for p in bed.values()] == [-6000, -1500, -2000, -6000]
    recolor_coverage(prefix)
    updated = E.parse(prefix+'.coverage.svg').getroot()
    assert updated.find(NS+'g') is None
    for node in updated.findall(NS+'polygon'):
        dg = bed[node.get('data-primer-id')]['worst_dg']
        assert node.get('fill') == dimer_color(dg)
        assert float(node.get('data-worst-dg')) == dg
        assert 'Dimer worst dG:' in node.find(NS+'title').text
        assert node.get('class') == 'primer'
    assert all(n.text == 'L1' for n in updated.findall(NS+'text[@class="primer-label"]'))
    # Saved per-primer SVG metadata works even after the graph is unavailable.
    Path(prefix+'.pool1.kpartite.edges.tsv').unlink()
    bed = read_bed(prefix)
    load_energies(prefix, bed, ['target'], updated)
    assert [p['worst_dg'] for p in bed.values()] == [-6000, -1500, -2000, -6000]
    # Without graph or metadata, a legacy clear primer remains unknown, not zero.
    bed = read_bed(prefix)
    load_energies(prefix, bed, ['target'], E.Element(NS+'svg'))
    assert all(p['worst_dg'] is None for p in bed.values())

print('PASS: fixed severity palette, full selected graph minima, legacy recovery and unknown handling')
