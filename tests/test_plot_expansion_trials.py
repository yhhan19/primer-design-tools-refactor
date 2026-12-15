"""Plot arbitrary trial histories without running primer design."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as E

root = Path(__file__).resolve().parents[1]
script = root/'scripts/plot_pdr_expansion.py'
ns = '{http://www.w3.org/2000/svg}'

with tempfile.TemporaryDirectory(prefix='trial plots ') as directory:
    base = str(Path(directory)/'panel')
    names = ['target_1_LEFT_1', 'target_1_RIGHT_1']

    def panel(prefix, affected, offset=0):
        svg = E.Element(ns+'svg', width='2000', height='300')
        E.SubElement(svg, ns+'style').text = 'text{font-size:12px}'
        E.SubElement(svg, ns+'text', {'class': 'label', 'x': '10', 'y': '60'}).text = 'target'
        bed = []
        for name, start, strand in zip(names, [100+offset, 300+offset], ['+', '-']):
            x = 170 + 2*start
            E.SubElement(svg, ns+'polygon', {'data-primer-id': name,
                'points': f'{x},80 {x+40},90 {x},100'})
            bed.append('\t'.join(map(str, ['target', start, start+20, name, 1, strand, 'ACGT',
                'BELOW_CUTOFF' if affected else 'CLEAR', int(affected), -3500, -3000, '',
                -3500 if affected else -1500, names[1] if strand == '+' else names[0]])))
        E.ElementTree(svg).write(prefix+'.coverage.svg', encoding='utf-8')
        Path(prefix+'.bed').write_text('\n'.join(bed)+'\n')
        Path(prefix+'.bad-dimers.tsv').write_text('primer_a\tprimer_b\tdg_cal_per_mol\n' +
            (f'{names[0]}\t{names[1]}\t-3500\n' if affected else ''))

    def windows(prefix, growth):
        Path(prefix+'.pdr-windows.tsv').write_text(
            'segment\ttarget\tleft_start\tleft_end\tright_start\tright_end\n' +
            f'0\t0\t{100-growth}\t{140+growth}\t{300-growth}\t{340+growth}\n')

    panel(base+'.before-expansion', True)
    Path(base+'.args').write_text('pdr_length = 40\n')
    Path(base+'.before-expansion.pool1.kpartite.nodes.tsv').write_text(
        'segment_id\tpdr_left\tpdr_right\n0\t100\t300\n')
    statuses = ['accepted', 'retained_original_objective', 'accepted',
                'no_new_compatible_pairs', 'accepted', 'rejected_combined_layout', 'accepted']
    audit = []
    retained = (True, 0)
    expected = {'Before': 2}
    for number, status in enumerate(statuses, 1):
        prefix = base+'.round'+str(number)
        no_trial = status.startswith('no_new_')
        affected = number % 3 != 0 and number not in (2, 7)
        if no_trial:
            panel(prefix, *retained)
            expected[f'Round {number}'] = 2*retained[0]
        else:
            panel(prefix+'.expanded', affected, number)
            expected[f'Round {number}'] = 2*affected
        windows(prefix+'.expanded', number)
        if status == 'accepted':
            retained = (affected, number)
        audit.append(dict(round=number, status=status, prefix=prefix))
    with open(base+'.expansion-rounds.tsv', 'w') as stream:
        writer = csv.DictWriter(stream, fieldnames=['round', 'status', 'prefix'], delimiter='\t')
        writer.writeheader()
        writer.writerows(audit)
    panel(base, False, 7)
    windows(base, 7)
    panel(base+'.expanded', False, 7)
    windows(base+'.expanded', 7)
    Path(base+'.expansion.tsv').write_text('# status\taccepted\n')

    def scores(path, offset, coverage, terminal, bound, temp, conc):
        fields=['left_start','right_start','left_reference_sequence','right_reference_sequence',
                'joint_coverage','joint_3prime_match','joint_bound_fraction',
                'binding_temperature_c','binding_concentration_nM','msa_sequences']
        with open(path,'w') as stream:
            writer=csv.DictWriter(stream,fieldnames=fields,delimiter='\t')
            writer.writeheader()
            for start in [999,100+offset]:  # The first row is not the selected pair.
                writer.writerow(dict(zip(fields,[start,300+offset,'ACGT','ACGT',
                    coverage,terminal,bound,temp,conc,10])))
    scores(base+'.round1.segment0.pdr0.pair-msa.tsv.before-expansion',0,.3,.4,.25,60,100)
    scores(base+'.segment0.pdr0.pair-msa.tsv',7,.8,.9,.75,62,200)

    def run(flags=(), success=True):
        output = Path(directory)/'comparison.svg'
        result = subprocess.run([sys.executable, str(script), base, '-o', str(output), *flags],
                                text=True, capture_output=True)
        assert (result.returncode == 0) == success, result.stderr
        return E.parse(output).getroot() if success else result

    svg = run(['--all-rounds'])
    tracks = svg.findall('.//'+ns+'g[@class="panel-track"]')
    assert [p.get('data-panel') for p in tracks] == list(expected)
    underlines = svg.findall('.//'+ns+'line[@class="affected-underline"]')
    assert not underlines
    assert not any(n.get('class') in ('shift', 'dimer-links', 'dimer-connection', 'toggle') for n in svg.iter())
    captions = svg.findall('.//'+ns+'text[@class="panel-status"]')
    assert len(captions) == 8
    assert 'FINAL PANEL' in captions[-1].text and all('FINAL PANEL' not in p.text for p in captions[:-1])
    assert 'no trial panel; retained primers' in captions[4].text
    assert 'rejected trial; previous panel retained' in captions[2].text
    shifts = svg.findall('.//'+ns+'path[@class="shift"]')
    assert not shifts
    no_links = run(['--all-rounds', '--no-links'])
    assert not any(p.get('class') in ('shift', 'dimer-links', 'dimer-connection', 'toggle') for p in no_links.iter())
    assert len(no_links.findall('.//'+ns+'g[@class="panel-track"]')) == 8
    compact = run()
    assert [p.get('data-panel') for p in compact.findall('.//'+ns+'g[@class="panel-track"]')] == ['Before', 'Final']
    assert not compact.findall('.//'+ns+'text[@class="panel-status"]')
    history = compact.find('.//'+ns+'text[@class="round-history"]')
    assert 'R1: -3500.00' in history.text and 'R2: -3500.00' in history.text  # Rejected zero-risk trial is not the retained count.
    # Cutoff objectives report affected-primer counts at the run's cutoff, not only worst dG.
    args_path = Path(base+'.args')
    energy_args = args_path.read_text()
    args_path.write_text(energy_args + 'dimer_objectives = min-affected-primers\ndimer_dg_cutoff = -3000\n')
    cutoff_view = run()
    summary = next(t for t in cutoff_view.iter(ns+'text') if t.get('y') == '48')
    assert 'objective min-affected-primers' in summary.text and 'affected primers (dG < -3000 cal/mol)' in summary.text
    cutoff_history = cutoff_view.find('.//'+ns+'text[@class="round-history"]')
    assert cutoff_history.text.startswith('Retained panel per round:') and 'affected' in cutoff_history.text
    args_path.write_text(energy_args)
    tips = [p.find(ns+'title').text for p in compact.findall('.//'+ns+'polygon')]
    for phase, coverage, terminal, percent, reference in [
            ('Before','30.000000%','40.000000%','25.000000%','60 C; 100 nM each'),
            ('Final','80.000000%','90.000000%','75.000000%','62 C; 200 nM each')]:
        track=compact.find('.//'+ns+'g[@class="panel-track"][@data-panel="'+phase+'"]')
        for primer in track.findall(ns+'polygon'):
            detail=primer.find(ns+'title').text
            assert 'Pair MSA joint coverage: '+coverage in detail
            assert 'Pair MSA exact 3-prime match: '+terminal in detail
            assert 'Pair MSA joint bound fraction: '+percent in detail
            assert 'Pair MSA binding reference: '+reference in detail
            assert detail.count('Pair MSA joint bound fraction:')==1
    assert any('R1: -3500.00 cal/mol; R2: -3500.00' in text and 'Final: -1500.00' in text for text in tips)
    assert any('R1: [101, 121)' in text and 'start +1 bp, end +1 bp' in text for text in tips)
    assert len(run(['--final-only']).findall('.//'+ns+'g[@class="panel-track"]')) == 2
    # Small trial-position markers keep only two full panels and preserve
    # rejected-trial coordinates without using them as a later parent.
    trail = run(['--trial-shifts'])
    assert len(trail.findall('.//'+ns+'g[@class="panel-track"]')) == 2
    marks = trail.findall('.//'+ns+'line[@class="trial-position"]')
    assert len(marks) == 14
    rejected = next(n for n in marks if n.get('data-trial') == 'Round 2' and n.get('data-primer') == names[0])
    assert rejected.get('data-status') == 'rejected' and rejected.get('data-start') == '102'
    assert 'Start shift: +1 bp' in rejected.find(ns+'title').text
    paths = trail.findall('.//'+ns+'path[@class="trial-shift"]')
    assert not paths
    no_trail_links = run(['--trial-shifts', '--no-links'])
    assert len(no_trail_links.findall('.//'+ns+'line[@class="trial-position"]')) == 14
    assert not no_trail_links.findall('.//'+ns+'path[@class="trial-shift"]')
    assert run(['--trial-shifts', '--all-rounds'], success=False).returncode == 2
    # Missing historical metrics stay explicit rather than borrowing another
    # panel's binding score. Native SVG metrics remain usable without a TSV.
    Path(base+'.segment0.pdr0.pair-msa.tsv').unlink()
    missing = run()
    final_track=missing.find('.//'+ns+'g[@class="panel-track"][@data-panel="Final"]')
    assert all('NOT_EVALUATED' in p.find(ns+'title').text for p in final_track.findall(ns+'polygon'))
    native=E.parse(base+'.coverage.svg')
    for p in native.getroot().findall(ns+'polygon'):
        E.SubElement(p,ns+'title').text='Primer\nPair MSA joint bound fraction: 12.500000%'
    native.write(base+'.coverage.svg',encoding='utf-8')
    fallback=run()
    final_track=fallback.find('.//'+ns+'g[@class="panel-track"][@data-panel="Final"]')
    assert all('12.500000%' in p.find(ns+'title').text for p in final_track.findall(ns+'polygon'))
    # Old files without an audit still support the two-panel view.
    Path(base+'.expansion-rounds.tsv').unlink()
    panel(base, True, 7)  # Final retained panel differs from the rejected top-level trial.
    Path(base+'.expansion.tsv').write_text('# status\tretained_original_objective\n')
    legacy = run()
    assert len(legacy.findall('.//'+ns+'g[@class="panel-track"]')) == 2
    assert not legacy.findall('.//'+ns+'line[@class="affected-underline"]')
    # A missing accepted/rejected trial must not silently display retained data.
    with open(base+'.expansion-rounds.tsv', 'w') as stream:
        writer = csv.DictWriter(stream, fieldnames=['round', 'status', 'prefix'], delimiter='\t')
        writer.writeheader()
        writer.writerows(audit)
    Path(base+'.round2.expanded.bed').unlink()
    result = run(['--all-rounds'], success=False)
    assert 'Missing panel files for round 2' in result.stderr

print('PASS: compact initial/final, retained-state history, seven-trial opt-in, rejection labels and legacy modes')
