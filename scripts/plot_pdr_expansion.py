"""Compare initial/final panels with a compact expansion history; optionally show every trial."""
import argparse
import copy
import csv
import math
from pathlib import Path
import re
import xml.etree.ElementTree as E
from svg_variation import recolor_variation_track
from svg_dimer import (read_bed, load_energies, shade_primer, dimer_color, energy_text,
                       dimer_scale_steps, DIMER_SCALE_TEXT)

NS = 'http://www.w3.org/2000/svg'
E.register_namespace('', NS)


def tag(name):
    return '{' + NS + '}' + name


def add(parent, name, attrs=None, text=None):
    node = E.SubElement(parent, tag(name), attrs or {})
    node.text = text
    return node


def table(path):
    with Path(path).open(encoding='utf-8') as stream:
        return list(csv.DictReader((line for line in stream if not line.startswith('#')), delimiter='\t'))


def has_panel(prefix):
    return all(Path(prefix + suffix).is_file() for suffix in ('.bed', '.coverage.svg'))


def expansion_status(prefix):
    for line in Path(prefix + '.expansion.tsv').read_text(encoding='utf-8').splitlines():
        if line.startswith('# status\t'):
            return line.split('\t', 1)[1]
    raise ValueError('Missing expansion status: ' + prefix)


def discover_panels(base, all_rounds):
    audit = Path(base + '.expansion-rounds.tsv')
    rounds = table(audit) if audit.is_file() else []
    multi = rounds and (len(rounds) > 1 or Path(rounds[0]['prefix']).name.endswith('.round' + rounds[0]['round']))
    panels = [dict(label='Before', prefix=base + '.before-expansion', parent=None,
                   status='initial panel', final=True, windows=None)]
    if not all_rounds:
        if not has_panel(base):
            raise ValueError('Missing actual final panel: ' + base)
        windows = base + '.pdr-windows.tsv'
        if not Path(windows).is_file():
            fallback = base + '.expanded.pdr-windows.tsv'
            windows = fallback if expansion_status(base) == 'accepted' and Path(fallback).is_file() else None
        panels[0]['final'] = False
        panels.append(dict(label='Final', prefix=base, parent='Before', status='selected panel',
                           final=True, windows=windows))
    elif multi:
        previous = 'Before'
        last_number = 0
        for row in rounds:
            number = int(row['round'])
            if number <= last_number:
                raise ValueError('Round audit must list distinct rounds in increasing order')
            last_number = number
            local = base + '.round' + str(number)
            prefix = local if has_panel(local) or has_panel(local + '.expanded') else row['prefix']
            status = row['status']
            no_trial = status.startswith('no_new_')
            source = prefix if no_trial else prefix + '.expanded'
            if no_trial and not has_panel(source):
                source = prefix + '.before-expansion'
            if not has_panel(source):
                raise ValueError(f'Missing panel files for round {number}: {source}')
            label = 'Round ' + str(number)
            note = status.replace('_', ' ')
            if no_trial:
                note += '; no trial panel; retained primers with attempted windows'
            elif status != 'accepted':
                note += '; rejected trial; previous panel retained'
            panels.append(dict(label=label, prefix=source, parent=previous, status=note,
                               final=False, windows=prefix + '.expanded.pdr-windows.tsv'))
            if status == 'accepted':
                for panel in panels:
                    panel['final'] = False
                panels[-1]['final'] = True
                previous = label
    else:
        status = expansion_status(base)
        no_trial = status.startswith('no_new_')
        source = base if no_trial else base + '.expanded'
        if not has_panel(source):
            raise ValueError('Missing comparison panel: ' + source)
        note = status.replace('_', ' ')
        if no_trial:
            note += '; no trial panel; retained primers with attempted windows'
        elif status != 'accepted':
            note += '; rejected trial; previous panel retained'
        accepted = status == 'accepted'
        panels[0]['final'] = not accepted
        panels.append(dict(label='Trial', prefix=source, parent='Before', status=note,
                           final=accepted, windows=base + '.expanded.pdr-windows.tsv'))
    return panels


def pair_metric_tips(panel, segments, bed):
    """Join each selected pair to its own saved scores, not the first TSV row."""
    prefix = panel['prefix']
    sources = [(prefix, '')]
    if prefix.endswith('.before-expansion'):
        original = prefix[:-len('.before-expansion')]
        # Multi-round promotion may replace the base-level candidate audit.
        # Round 1's before snapshot is the original panel's scoring audit.
        audit_path = Path(original + '.expansion-rounds.tsv')
        rounds = table(audit_path) if audit_path.is_file() else []
        if rounds and (len(rounds) > 1 or Path(rounds[0]['prefix']).name.endswith('.round1')):
            sources.append((original + '.round1', '.before-expansion'))
        sources.append((original, '.before-expansion'))
    fields = ('joint_coverage', 'joint_3prime_match', 'joint_bound_fraction',
              'binding_temperature_c', 'binding_concentration_nM', 'msa_sequences')
    metrics = {}
    for source, suffix in sources:
        path = Path(source)
        pattern = re.compile(re.escape(path.name) + r'\.segment(\d+)\.pdr\d+\.pair-msa.tsv' + re.escape(suffix))
        for candidate in sorted(path.parent.glob(path.name + '.segment*.pdr*.pair-msa.tsv' + suffix)):
            match = pattern.fullmatch(candidate.name)
            if not match:
                continue
            for row in table(candidate):
                if not all(field in row for field in fields):
                    continue  # Older weighted-mismatch audits have no bound fraction.
                values = [float(row[field]) for field in fields]
                if not all(math.isfinite(value) for value in values):
                    raise ValueError('Non-finite pair metrics in ' + str(candidate))
                key = (int(match[1]), int(row['left_start']), int(row['right_start']),
                       row['left_reference_sequence'], row['right_reference_sequence'])
                metrics.setdefault(key, values)
    segment_ids = {segment: index for index, segment in enumerate(segments)}
    tips = {}
    for name in bed:
        pair, _, _ = name.rsplit('_', 2)
        left, right = bed[pair + '_LEFT_1'], bed[pair + '_RIGHT_1']
        segment = pair.rsplit('_', 1)[0]
        key = (segment_ids[segment], left['start'], right['start'], left['seq'], right['seq'])
        if key not in metrics:
            continue
        coverage, terminal, bound, temp, conc, count = metrics[key]
        tips[name] = '\n'.join((
            f'Pair MSA joint coverage: {100*coverage:.6f}%',
            f'Pair MSA exact 3-prime match: {100*terminal:.6f}%',
            f'Pair MSA joint bound fraction: {100*bound:.6f}%',
            f'Pair MSA binding reference: {temp:.10g} C; {conc:.10g} nM each',
            f'Pair MSA variants: {int(count)}'))
    return tips


def retained_history(base, before, segments):
    """Intermediate selected states, never a rejected trial mistaken for a result."""
    history = [('Before', before)]
    audit = Path(base + '.expansion-rounds.tsv')
    if not audit.is_file():
        return history
    previous = before
    for row in table(audit):
        local = base + '.round' + row['round']
        candidates = [local, row['prefix']]
        prefix = next((p for p in candidates if Path(p + '.bed').is_file()), candidates[-1])
        if Path(prefix + '.bed').is_file():
            state = read_bed(prefix)
        elif row['status'] == 'accepted':
            state = read_bed(prefix + '.expanded') if Path(prefix + '.expanded.bed').is_file() else None
        else:
            state = previous
        if state is not None:
            same = previous is not None and all(
                (state[n]['start'], state[n]['end'], state[n]['seq']) ==
                (previous[n]['start'], previous[n]['end'], previous[n]['seq']) for n in state if n in previous)
            if same and set(state) == set(previous):
                for name in state:
                    state[name]['worst_dg'] = previous[name]['worst_dg']
            elif Path(prefix + '.coverage.svg').is_file():
                load_energies(prefix, state, segments, E.parse(prefix + '.coverage.svg').getroot())
        if state is not None and set(state) != set(before):
            raise ValueError('Primer identities differ in retained round ' + row['round'])
        history.append(('R' + row['round'], state))
        previous = state
    return history


CUTOFF_OBJECTIVES = ('min-affected-primers', 'min-affected-amplicons', 'min-below-cutoff')


def run_objective(base):
    """Final dimer objective and its cutoff (None for energy objectives) from <base>.args."""
    values = {}
    for line in Path(base + '.args').read_text(encoding='utf-8').splitlines():
        line = line.split('#', 1)[0]
        if '=' in line:
            key, value = line.split('=', 1)
            values[key.strip()] = value.strip()
    # New keys first; dimer_methods/dimer_select are configurations saved before the rename.
    objectives = values.get('dimer_objectives', values.get('dimer_methods', 'min-affected-primers'))
    final = values.get('dimer_final_objective', values.get('dimer_select', objectives.split(',')[0]))
    cutoff = values.get('dimer_dg_cutoff')
    return final, float(cutoff) if final in CUTOFF_OBJECTIVES and cutoff is not None else None


def initial_windows(base, segments):
    length = None
    for line in Path(base + '.args').read_text(encoding='utf-8').splitlines():
        # pdr_length; len_PDR in configurations saved before the option rename.
        if line.split('=')[0].strip() in ('pdr_length', 'len_PDR'):
            length = int(line.split('=')[1].strip())
    if length is None:
        raise ValueError('Missing pdr_length in ' + base + '.args')
    windows = {}
    explicit = Path(base + '.before-expansion.pdr-windows.tsv')
    if explicit.exists():
        return load_windows(explicit, segments)
    old = {}
    for pool in (1, 2):
        snapshot = Path(f'{base}.before-expansion.pool{pool}.kpartite.nodes.tsv')
        graph = snapshot if snapshot.exists() else Path(f'{base}.pool{pool}.kpartite.nodes.tsv')
        if not graph.exists():
            continue  # A target set can leave one pool empty.
        for row in table(graph):
            old.setdefault(int(row['segment_id']), set()).add((int(row['pdr_left']), int(row['pdr_right'])))
    for sid, segment in enumerate(segments):
        for ordinal, (left, right) in enumerate(sorted(old[sid]), 1):
            windows[f'{segment}_{ordinal}'] = ((left, left + length), (right, right + length))
    return windows


def load_windows(path, segments):
    return {f'{segments[int(r["segment"])]}_{int(r["target"]) + 1}':
            ((int(r['left_start']), int(r['left_end'])), (int(r['right_start']), int(r['right_end'])))
            for r in table(path)}


def render(base, panels, output, trial_shifts=False):
    labels = [p['label'] for p in panels]
    specs = {p['label']: p for p in panels}
    roots = {p['label']: E.parse(p['prefix'] + '.coverage.svg').getroot() for p in panels}
    for root in roots.values():
        recolor_variation_track(root)
    beds = {p['label']: read_bed(p['prefix']) for p in panels}
    blocks = {}
    for phase, root in roots.items():
        blocks[phase] = {}
        current = None
        for node in root:
            if node.get('class') == 'label':
                current = node.text
                blocks[phase][current] = []
            if current and node.tag not in (tag('g'), tag('script'), tag('style')):
                blocks[phase][current].append(node)
    segments = list(blocks['Before'])
    for panel in panels:
        load_energies(panel['prefix'], beds[panel['label']], segments, roots[panel['label']])
    metric_tips = {phase: pair_metric_tips(specs[phase], segments, beds[phase]) for phase in labels}
    pdrs = {'Before': initial_windows(base, segments)}
    for panel in panels[1:]:
        if panel['windows'] is None:
            pdrs[panel['label']] = pdrs['Before']
            continue
        path = Path(panel['windows'])
        if not path.is_file():
            raise ValueError('Missing attempted PDR windows: ' + str(path))
        pdrs[panel['label']] = load_windows(path, segments)
    names = set(beds['Before'])
    for phase in labels:
        if set(beds[phase]) != names or list(blocks[phase]) != segments:
            raise ValueError('Panel identities differ in ' + phase)
        if set(pdrs[phase]) != set(pdrs['Before']):
            raise ValueError('PDR target identities differ in ' + phase)
        for key, windows in pdrs[phase].items():
            for original, current in zip(pdrs['Before'][key], windows):
                if not current[0] <= original[0] < original[1] <= current[1]:
                    raise ValueError('A trial shrank an initial PDR: ' + key)
    width = max(1600, max(int(root.get('width')) for root in roots.values()))
    compact = labels == ['Before', 'Final']
    history = retained_history(base, beds['Before'], segments) if compact else []
    trials = discover_panels(base, True)[1:] if trial_shifts else []
    trial_beds = {p['label']: read_bed(p['prefix']) for p in trials}
    for label, bed in trial_beds.items():
        if set(bed) != names:
            raise ValueError('Primer identities differ in ' + label)
    def identity(item):
        return item['start'], item['end'], item['seq']
    moving = {name for name in names if any(identity(bed[name]) != identity(beds['Before'][name])
              for bed in [*trial_beds.values(), beds.get('Final', beds['Before'])])} if trials else set()
    lane_extras = {segment: 20 * len(trials) if any(n.get('data-primer-id') in moving
                   for n in blocks['Before'][segment]) else 0 for segment in segments}

    def panel_worst(state):
        values = [p['worst_dg'] for p in (state or {}).values()]
        return min(values) if values and all(v is not None for v in values) else None

    objective, cutoff = run_objective(base)

    def panel_affected(state):
        """Primers with any same-pool partner strictly below the cutoff, as the objective counts them."""
        flags = [(p['worst_dg'] < cutoff) if p.get('worst_dg') is not None else p.get('bad')
                 for p in (state or {}).values()]
        return sum(flags) if flags and all(f is not None for f in flags) else None

    def count_text(state):
        count = panel_affected(state)
        return 'unavailable' if count is None else str(count)

    def panel_metric(state):
        if cutoff is None:
            return energy_text(panel_worst(state))
        return f'{count_text(state)} affected, worst {energy_text(panel_worst(state))}'

    history_text = ('Retained panel per round: ' if cutoff is not None else 'Worst retained-panel dG: ') + ' / '.join(
        f'{label}: {panel_metric(state)}' for label, state in history[1:])
    import textwrap
    history_lines = textwrap.wrap(history_text, width=max(40, (width - 40) // 7)) if len(history) > 1 else []
    header = (137 + 18 * len(history_lines)) if compact else 135 + 27 * len(panels)
    if trials:
        header += 18
    height = header + sum(175 * len(panels) + 10 + extra for extra in lane_extras.values()) + 10
    out = E.Element(tag('svg'), dict(width=str(width), height=str(height), viewBox=f'0 0 {width} {height}'))
    style = roots['Before'].find(tag('style')).text or ''
    add(out, 'style', text=style + '''
.primer{cursor:pointer}
''')
    add(out, 'rect', dict(width='100%', height='100%', fill='white'))
    add(out, 'text', dict(x='20', y='27', **{'class': 'title'}),
        'Multiplex amplicon coverage — initial vs final' if compact else 'Multiplex amplicon coverage — expansion attempts')
    if cutoff is None:
        summary = (f'{len(pdrs["Before"])} amplicons; objective {objective}; worst dG: ' +
                   ' → '.join(f'{phase} {energy_text(panel_worst(beds[phase]))}' for phase in labels))
    else:
        summary = (f'{len(pdrs["Before"])} amplicons; objective {objective}; affected primers '
                   f'(dG < {cutoff:g} cal/mol): ' +
                   ' → '.join(f'{phase} {count_text(beds[phase])}' for phase in labels) +
                   '; worst dG: ' +
                   ' → '.join(f'{phase} {energy_text(panel_worst(beds[phase]))}' for phase in labels))
    add(out, 'text', dict(x='20', y='48'), summary)
    for line_number, line in enumerate(history_lines):
        add(out, 'text', dict(x='20', y=str(68 + 18 * line_number), **{'class': 'round-history'}), line)
    for index, panel in enumerate(panels):
        if not compact:
            final = ' — FINAL PANEL' if panel['final'] else ''
            add(out, 'text', dict(x='20', y=str(72 + 27 * index), **{'class': 'panel-status', 'data-panel': panel['label']}),
                f'{panel["label"]}: {panel_metric(beds[panel["label"]])}; {panel["status"]}{final}')
    legend_y = header - (60 if trials else 42)
    add(out, 'text', dict(x='20', y=str(legend_y)),
        'Primer dimer severity: light grey to violet to ink = more negative worst dG (same-pool partners); gray = unavailable.')
    add(out, 'text', dict(x='20', y=str(legend_y + 18)),
        'Gray dashed boxes = initial PDRs; purple = added PDR span in the final panel.' if compact else
        'Gray dashed boxes = initial PDRs; purple = added candidate-window span in each attempt.')
    add(out, 'text', dict(x='20', y=str(legend_y + 36)),
        'Hover for exact worst dG, binding metrics and primer positions. Blue / green amplicons = pools 1 / 2.')
    for step, dg in enumerate(dimer_scale_steps()):
        add(out, 'rect', dict(x=str(width-380+step*28), y=str(legend_y+22), width='28', height='12',
                             fill=dimer_color(dg), **{'class': 'dimer-scale'}))
    add(out, 'text', dict(x=str(width-230), y=str(legend_y+34)), DIMER_SCALE_TEXT)
    if trials:
        add(out, 'text', dict(x='20', y=str(legend_y + 54)),
            'Small bars = trial primer positions, shaded by worst dG; hollow = no trial. Hover for outcome and shifts.')
    positions = {phase: {} for phase in labels}
    top_cursor = header + 22
    for index, segment in enumerate(segments):
        lane_extra = lane_extras[segment]
        segment_height = 175 * len(panels) + 10 + lane_extra
        top = top_cursor
        top_cursor += segment_height
        add(out, 'rect', dict(x='0', y=str(top - 20), width=str(width), height=str(segment_height),
                             fill='#f8fafc' if index % 2 == 0 else 'white'))
        segment_names = set()
        for phase_index, phase in enumerate(labels):
            nodes = blocks[phase][segment]
            dy = top + 175 * phase_index + (lane_extra if phase_index else 0) - float(nodes[0].get('y'))
            group = add(out, 'g', dict(transform=f'translate(0 {dy})', **{'class': 'panel-track', 'data-panel': phase}))
            for node in nodes:
                clone = copy.deepcopy(node)
                if clone.get('class') == 'label':
                    clone.text = f'{segment} — {phase}' + (' — FINAL PANEL' if specs[phase]['final'] and not compact else '')
                name = clone.get('data-primer-id')
                if name:
                    segment_names.add(name)
                    title = clone.find(tag('title'))
                    if title is None:
                        title = add(clone, 'title', text=name)
                    detail = title.text or name
                    if name in metric_tips[phase]:
                        # Replace native metadata rather than duplicating it.
                        detail = '\n'.join(line for line in detail.split('\n')
                                           if not line.startswith('Pair MSA '))
                        title.text = detail + '\n' + metric_tips[phase][name]
                    elif not any(line.startswith('Pair MSA ') for line in detail.split('\n')):
                        title.text = detail + '\nPair MSA status: NOT_EVALUATED (no saved binding metrics)'
                    if compact:
                        title = clone.find(tag('title'))
                        if title is None:
                            title = add(clone, 'title')
                        states = [label + ': ' + energy_text(None if state is None else state[name]['worst_dg'])
                                  for label, state in history]
                        states.append('Final: ' + energy_text(beds['Final'][name]['worst_dg']))
                        title.text = (title.text or name) + '\nRetained-panel worst dG history: ' + '; '.join(states)
                        prior = None
                        lines = []
                        for label, state in history + [('Final', beds['Final'])]:
                            current = state[name] if state is not None else None
                            if current is None:
                                lines.append(label + ': positions unavailable')
                            else:
                                change = (f"; start {current['start']-prior['start']:+d} bp, end {current['end']-prior['end']:+d} bp"
                                          if prior is not None else '')
                                lines.append(f"{label}: [{current['start']}, {current['end']})" + change)
                            prior = current
                        title.text += '\nRetained-panel positions (0-based, end-exclusive):\n' + '\n'.join(lines)

                    points = [tuple(map(float, p.split(','))) for p in clone.get('points').split()]
                    key, side, _ = name.rsplit('_', 2)
                    side_index = 0 if side == 'LEFT' else 1
                    old_start, old_end = pdrs['Before'][key][side_index]
                    new_start, new_end = pdrs[phase][key][side_index]
                    band_y = min(p[1] for p in points) - 4
                    band_h = max(p[1] for p in points) - band_y + 4
                    description = (f'{key} {side} PDR\nInitial [{old_start}, {old_end})\n'
                                   f'{phase} candidate window [{new_start}, {new_end})\n'
                                   f'Added upstream {old_start-new_start} bp; downstream {new_end-old_end} bp\n'
                                   'Coordinates: 0-based, end-exclusive')
                    for start, end in ((new_start, old_start), (old_end, new_end)):
                        if start < end:
                            band = add(group, 'rect', dict(x=str(170+2*start), y=str(band_y), width=str(2*(end-start)),
                                height=str(band_h), fill='#a855f7', **{'fill-opacity': '.25', 'class': 'pdr-added'}))
                            add(band, 'title', text=description)
                    if (new_start, new_end) != (old_start, old_end):
                        band = add(group, 'rect', dict(x=str(170+2*new_start), y=str(band_y), width=str(2*(new_end-new_start)),
                            height=str(band_h), fill='none', stroke='#9333ea', **{'stroke-width': '1.2', 'class': 'pdr-expanded'}))
                        add(band, 'title', text=description)
                    band = add(group, 'rect', dict(x=str(170+2*old_start), y=str(band_y), width=str(2*(old_end-old_start)),
                        height=str(band_h), fill='#64748b', stroke='#64748b', **{'fill-opacity': '.12',
                        'stroke-dasharray': '4 2', 'stroke-width': '1', 'class': 'pdr-original'}))
                    add(band, 'title', text=description)
                    positions[phase][name] = ((min(p[0] for p in points)+max(p[0] for p in points))/2,
                                              sum(p[1] for p in points)/3 + dy)
                    shade_primer(clone, beds[phase][name]['worst_dg'])
                if 'primer-label' in clone.get('class', '').split():
                    clone.set('class', 'primer-label')
                    clone.set('style', 'fill:#0f172a')
                    clone.text = (clone.text or '').rstrip('*')
                group.append(clone)
        if trials and lane_extra:
            trial_layer = add(out, 'g', {'class': 'trial-markers', 'data-segment': segment})
            for trial_index, trial in enumerate(trials):
                label = trial['label']
                y = top + 155 + 20 * trial_index
                no_trial = 'no trial panel' in trial['status']
                accepted = trial['status'].startswith('accepted')
                outcome = 'no trial' if no_trial else 'accepted' if accepted else 'rejected'
                add(trial_layer, 'text', dict(x='20', y=str(y + 4), **{'class': 'trial-lane', 'data-trial': label}),
                    f'{label} ({outcome})')
                parent = trial['parent']
                parent_bed = beds['Before'] if parent == 'Before' else trial_beds[parent]
                for name in sorted(segment_names & moving):
                    old, current = parent_bed[name], trial_beds[label][name]
                    x1, x2 = 170 + 2 * current['start'], 170 + 2 * current['end']
                    x = (x1 + x2) / 2
                    color = dimer_color(current['worst_dg'])
                    mark = add(trial_layer, 'line', dict(x1=str(x1), x2=str(x2), y1=str(y), y2=str(y), stroke=color,
                        **{'stroke-width': '3', 'class': 'trial-position', 'data-trial': label, 'data-primer': name,
                           'data-status': outcome, 'data-start': str(current['start']), 'data-end': str(current['end'])}))
                    if no_trial:
                        mark.set('stroke-dasharray', '3 2')
                    detail = (f"{name} — {label}: {outcome}\nParent: {parent} [{old['start']}, {old['end']})\n"
                              f"Trial position: [{current['start']}, {current['end']})\n"
                              f"Start shift: {current['start']-old['start']:+d} bp; end shift: {current['end']-old['end']:+d} bp\n"
                              f"Worst dG: {energy_text(current['worst_dg'])}; sequence changed: {old['seq'] != current['seq']}\n"
                              'Coordinates: 0-based, end-exclusive')
                    add(mark, 'title', text=detail)
                    dot = add(trial_layer, 'circle', dict(cx=str(x), cy=str(y), r='2.5', stroke=color,
                        fill='white' if no_trial else color))
                    add(dot, 'title', text=detail)
    assert all(set(p) == names for p in positions.values())
    assert len(out.findall('.//' + tag('rect') + '[@class="pdr-original"]')) == len(panels) * 2 * len(pdrs['Before'])
    E.ElementTree(out).write(output, encoding='utf-8', xml_declaration=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prefix', help='Pipeline output prefix with expansion reports')
    parser.add_argument('-o', '--output', help='SVG path (default: PREFIX.expansion-comparison.svg)')
    parser.add_argument('--no-links', action='store_true', default=True, help=argparse.SUPPRESS)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--all-rounds', action='store_true', help='Show full tracks for every trial instead of the compact default')
    mode.add_argument('--final-only', action='store_true', help='Compare initial and actual final panels (the default)')
    parser.add_argument('--trial-shifts', action='store_true', help='Add small intermediate primer-position markers between the two compact tracks')
    args = parser.parse_args()
    if args.trial_shifts and args.all_rounds:
        parser.error('--trial-shifts is for the compact view; use it without --all-rounds')
    output = args.output or args.prefix + '.expansion-comparison.svg'
    try:
        render(args.prefix, discover_panels(args.prefix, args.all_rounds), output, args.trial_shifts)
    except (OSError, ValueError, KeyError, IndexError, E.ParseError) as error:
        parser.error(str(error))
    print(output)


if __name__ == '__main__':
    main()
