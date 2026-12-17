# -*- coding: utf-8 -*-
"""
Describe a LabVIEW experiment .txt file (as made by experiment_file_generator_counterbalanced.py,
experiment_file_generator_sounds.py or experiment_txt_gen_kk_laser.m): decode every event,
rebuild the trial list, check the file is internally consistent, and print a full report.
Sound-only files have no odor bits; their trials are found by the digital TTL (vial 0).
An optotagging trigger after the last trial (append_optotagging.py) is reported on its own.

Usage:
    python describe_experiment_file.py Day5_XT040.txt
    python describe_experiment_file.py <folder>             # every Day*.txt in it
    python describe_experiment_file.py Day5_XT040.txt --plot --csv
    python describe_experiment_file.py Day5_XT040.txt --odor-list odor_list_XT040week1.csv

The odor list (familiar/novel labels + chemical names) is looked up next to the
.txt as odor_list_<mouse>week<1|2>.csv unless given explicitly.

@author: Xander
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

N_BOARDS = 5
WEEK1_LAST_DAY = 6  # Day1-6 use the week 1 odor list, later days week 2
LASER_CODES = {'00': '', '10': 'S', '01': 'I', '11': 'T'}  # T: optotagging train (light Arduino)
# Bits 5-6-7, see experiment_file_generator_sounds.py. 110 is unused
REWARD_SOUND_CODES = {'000': '', '100': 'reward_low', '010': 'reward_high', '001': 'buzzer1',
                      '101': 'buzzer2', '011': 'oddball1', '111': 'oddball2'}
# Older files: reward/sound on bits 5-6 only, bit 7 = photometry TTL on during the whole trial
LEGACY_REWARD_SOUND_CODES = {'00': '', '10': 'reward_low', '01': 'reward_high', '11': 'sound'}

#%% Parsing
def valve_to_vial(cmd):
    """'1,1;2,3;...' -> vial number (0 = no odor valve open, -1 = several open).
    Valve 1 of each board is the idle state, so vial = 7*(board-1) + valve - 1."""
    pairs = [tuple(int(x) for x in bv.split(',')) for bv in cmd.split(';') if bv]
    open_valves = [(b, v) for b, v in pairs if v != 1]
    if not open_valves:
        return 0
    if len(open_valves) > 1:
        return -1
    b, v = open_valves[0]
    return 7 * (b - 1) + v - 1


def read_events(path):
    """One row per event, with every bit of the 16-bit pattern decoded."""
    raw = pd.read_csv(path, sep='\t', dtype=str, index_col=False, usecols=[0, 1, 2])
    raw.columns = ['t_ms', 'pattern', 'valves']
    p = raw.pattern.str
    odor_bits = p[7:15].apply(lambda s: int(s, 2))
    # Bit 7 on outside the TTL (odor or sound) events can only be the photometry TTL of older
    # files, which is on during the whole trial
    legacy = ((p[6] == '1') & (p[3] == '0')).any()
    reward_sound = (p[4:6].map(LEGACY_REWARD_SOUND_CODES) if legacy else
                    p[4:7].map(REWARD_SOUND_CODES))
    return pd.DataFrame({'t_ms': raw.t_ms.astype(int),
                         'pattern': raw.pattern,
                         'face_cam': p[0] == '1',
                         'laser': p[1:3].map(LASER_CODES),
                         'ttl': p[3] == '1',
                         'reward_sound': reward_sound.fillna('unknown'),
                         'ttl2': (p[6] == '1') & legacy,  # all False in files with the 3-bit ID
                         'odor_bits': odor_bits,
                         'thermal_cam': p[15] == '1',
                         'valve_vial': raw.valves.map(valve_to_vial),
                         'valves': raw.valves})


def is_sound_only(ev):
    """Sound-only files (experiment_file_generator_sounds.py) never set the odor bits; their
    trials are found by the digital TTL instead."""
    return not (ev.odor_bits > 0).any() and ev.ttl.any()


def stim_events(ev):
    """The odor events, or the sound events of a sound-only file."""
    return ev.ttl.copy() if is_sound_only(ev) else ev.odor_bits > 0


def optotag_block(ev):
    """Mask of the events after the end of the last trial, if the laser bits are set there (an
    optotagging trigger from append_optotagging.py). All False otherwise."""
    none = pd.Series(False, index=ev.index)
    stim = np.flatnonzero(stim_events(ev).values)
    if not len(stim):
        return none
    ends = np.flatnonzero((ev.index > stim[-1]) & ~ev.face_cam.values)
    if not len(ends):
        return none
    block = pd.Series(ev.index > ends[0], index=ev.index)
    return block if (ev.laser[block] != '').any() else none


def optotag_triggers(ev, block):
    """One row per optotagging trigger: where the laser code switches on or changes in the
    block (repeats of the same code are padding, not new triggers). Time (s), code, and how
    long the code stays (ms; NaN when it is still on at the end of the file)."""
    las = ev.laser.where(block.values, '').values
    t = ev.t_ms.values
    rows = []
    for i in np.flatnonzero(las != ''):
        if i > 0 and las[i - 1] == las[i]:
            continue
        stop = np.flatnonzero(las[i + 1:] != las[i])
        rows.append({'t': t[i] / 1000, 'laser': las[i],
                     'on_ms': t[i + 1 + stop[0]] - t[i] if len(stop) else np.nan})
    return pd.DataFrame(rows, columns=['t', 'laser', 'on_ms'])


def build_trials(ev):
    """One row per trial. A trial starts at a thermal-cam pulse, the odor event is
    the first one with odor bits set (in a sound-only file: the first with the digital TTL,
    vial 0), and the trial ends when the face cam stops."""
    starts = np.flatnonzero(ev.thermal_cam.values)
    bounds = list(starts) + [len(ev)]
    stim = stim_events(ev)
    tag = optotag_block(ev).values  # not part of the last trial
    rows = []
    for s, nxt in zip(bounds[:-1], bounds[1:]):
        trial = ev.iloc[s:nxt]
        on = trial.index[stim.iloc[s:nxt].values]
        if len(on) == 0:
            continue
        on = on[0]
        off = on + 1 if on + 1 < nxt else on
        after = trial.loc[on:]
        end = after.index[~after.face_cam]
        end = end[0] if len(end) else trial.index[-1]
        rows.append({'vial': ev.odor_bits[on],
                     'valve_vial': ev.valve_vial[on],
                     'laser': ev.laser[on] or ev.laser[s],
                     'laser_at': 'trial_start' if ev.laser[s] else 'odor',
                     'reward_sound': ev.reward_sound[on],
                     't_start': ev.t_ms[s] / 1000,
                     't_odor_on': ev.t_ms[on] / 1000,
                     't_odor_off': ev.t_ms[off] / 1000,
                     't_end': ev.t_ms[end] / 1000,
                     'n_events': nxt - s - tag[s:nxt].sum()})
    trials = pd.DataFrame(rows)
    trials.insert(0, 'trial', np.arange(1, len(trials) + 1))
    no_odor = trials.vial == 0
    trials['board'] = np.where(no_odor, 0, (trials.vial - 1) // 7 + 1)
    trials['valve'] = np.where(no_odor, 0, trials.vial - 7 * (trials.board - 1) + 1)
    trials['is_blank'] = ~no_odor & ((trials.vial - 1) % 7 == 0)
    trials['occurrence'] = trials.groupby('vial').cumcount() + 1
    trials['iti'] = trials.t_start - np.r_[0, trials.t_end.values[:-1]]
    trials['odor_dur'] = trials.t_odor_off - trials.t_odor_on
    trials['odor_delay'] = trials.t_odor_on - trials.t_start
    trials['trial_dur'] = trials.t_end - trials.t_start
    cols = ['iti', 'odor_dur', 'odor_delay', 'trial_dur']
    trials[cols] = trials[cols].round(3)  # times are whole ms; drop float noise
    return trials


def detect_blocks(vials):
    """Generator layout: a preblock of identical (blank) trials, then blocks that
    each contain every vial once. Returns (preblock length, n blocks, matches)."""
    vials = list(vials)
    uniq = sorted(set(vials))
    k, n = len(uniq), len(vials)
    p = n % k
    blocks = [vials[i:i + k] for i in range(p, n, k)]
    ok = len(set(vials[:p])) <= 1 and all(sorted(b) == uniq for b in blocks)
    return p, len(blocks), ok


def sound_runs(sounds):
    """'1-5 buzzer1, 6-30 oddball1, ...' for a list of per-trial sounds."""
    runs = []
    for i, k in enumerate(sounds, 1):
        if runs and runs[-1][0] == k:
            runs[-1][2] = i
        else:
            runs.append([k, i, i])
    return ', '.join(f'{a}-{b} {k or "none"}' if b > a else f'{a} {k or "none"}'
                     for k, a, b in runs)


def max_run(vials):
    vials = np.asarray(vials)
    breaks = np.flatnonzero(np.diff(vials) != 0)
    return int(np.max(np.diff(np.r_[-1, breaks, len(vials) - 1]))) if len(vials) else 0


#%% Odor list
def parse_name(path):
    m = re.match(r'Day(\d+)_(?:.+_)?([A-Za-z]+\d+)(?:_\d+)?$', Path(path).stem)
    return (int(m.group(1)), m.group(2)) if m else (None, None)


def find_odor_list(path):
    day, mouse = parse_name(path)
    if day is None:
        return None
    week = 1 if day <= WEEK1_LAST_DAY else 2
    cand = Path(path).with_name(f'odor_list_{mouse}week{week}.csv')
    return cand if cand.exists() else None


def load_odor_list(path):
    """vial -> (condition, chemical name). The name is the first text column."""
    ol = pd.read_csv(path)
    text_cols = [c for c in ol.columns if ol[c].dtype == object]
    info = {}
    for _, r in ol.iterrows():
        cond = ('familiar' if r.get('familiarity', 0) == 1 else
                'novel' if r.get('novelty', 0) == 1 else '')
        info[int(r['valve'])] = (cond, str(r[text_cols[0]]) if text_cols else '')
    return info


def label_conditions(trials, odor_info):
    def cond(vial, is_blank):
        if vial == 0:
            return 'sound only'
        if is_blank:
            return 'blank'
        c = odor_info.get(vial, ('', ''))[0] if odor_info else ''
        return c or ('not in list' if odor_info else 'odor')
    trials['condition'] = [cond(v, b) for v, b in zip(trials.vial, trials.is_blank)]
    trials['chemical'] = [odor_info.get(v, ('', ''))[1] if odor_info else ''
                          for v in trials.vial]
    return trials


#%% Consistency checks
def check(ev, trials):
    problems = []
    bad = ~ev.pattern.str.fullmatch(r'[01]{16}')
    if bad.any():
        problems.append(f'{bad.sum()} events with a malformed 16-bit pattern')
    if len(ev) % 4:
        problems.append(f'{len(ev)} events, not a multiple of 4 (LabVIEW needs one)')
    if (np.diff(ev.t_ms) < 0).any():
        problems.append('event times are not monotonically increasing')
    odor_ev = stim_events(ev)  # the sound events in a sound-only file
    if is_sound_only(ev) and (trials.reward_sound == '').any():
        problems.append(f"{(trials.reward_sound == '').sum()} trials without a sound in a "
                        'sound-only file')
    if (ev.odor_bits != ev.valve_vial.clip(lower=0)).any():
        n = (ev.odor_bits != ev.valve_vial.clip(lower=0)).sum()
        problems.append(f'{n} events where the odor bits and the opened valve disagree')
    if (ev.valve_vial < 0).any():
        problems.append(f'{(ev.valve_vial < 0).sum()} events open several odor valves at once')
    if (ev.ttl != odor_ev).any():
        problems.append('digital TTL is not on exactly during the odor events')
    tag = optotag_block(ev)
    if ((ev.laser != '') & ~odor_ev & ~ev.thermal_cam & ~tag).any():
        problems.append('laser is on outside the odor events and trial starts')
    if tag.any():
        others = ev.pattern[tag].str[0] + ev.pattern[tag].str[3:]  # every bit but the laser
        if others.str.contains('1').any():
            problems.append('other bits than the laser are on in the optotagging block')
    if ((ev.reward_sound != '') & ~odor_ev).any():
        problems.append('reward/sound is on outside the odor events')
    if (ev.reward_sound == 'unknown').any():
        problems.append(f"{(ev.reward_sound == 'unknown').sum()} events with an unused reward/sound code")
    if ev.ttl2.any() and (ev.ttl2 != ev.face_cam).any():
        problems.append('photometry TTL (ttl2) and face cam are not on together')
    n_odor_ev = odor_ev.sum()
    if n_odor_ev != len(trials):
        problems.append(f'{n_odor_ev} odor events but {len(trials)} trials reconstructed')
    for col, name in [('n_events', 'events per trial'), ('odor_dur', 'odor duration'),
                      ('odor_delay', 'odor delay'), ('trial_dur', 'trial duration')]:
        if trials[col].nunique() > 1:
            problems.append(f'{name} varies across trials: {sorted(trials[col].unique())}')
    return problems


#%% Report
def describe(path, odor_list=None, quiet=False):
    path = Path(path)
    ev = read_events(path)
    trials = build_trials(ev)
    odor_list = odor_list or find_odor_list(path)
    odor_info = load_odor_list(odor_list) if odor_list else None
    trials = label_conditions(trials, odor_info)
    sound_only = is_sound_only(ev)
    pre, n_blocks, blocks_ok = (0, 0, False) if sound_only else detect_blocks(trials.vial)
    trials['block'] = 0
    if blocks_ok:
        k = trials.vial.nunique()
        trials.loc[pre:, 'block'] = np.arange(len(trials) - pre) // k + 1
    problems = check(ev, trials)
    if not blocks_ok and not sound_only:
        problems.append('trial order does not follow the preblock + full-blocks layout')

    day, mouse = parse_name(path)
    t_total = ev.t_ms.iloc[-1] / 1000
    laser = trials[trials.laser != '']
    tag = optotag_block(ev)
    triggers = optotag_triggers(ev, tag) if tag.any() else None
    summary = {'file': path.name, 'mouse': mouse, 'day': day,
               'type': 'Sound only' if sound_only else 'Novel' if pre > 0 else 'Familiar',
               'trials': len(trials), 'odors': trials.vial.nunique(),
               'preblock': pre, 'blocks': n_blocks if blocks_ok else np.nan,
               'laser_trials': len(laser),
               'laser_vials': ' '.join(map(str, sorted(laser.vial.unique()))),
               'reward_sound_trials': int((trials.reward_sound != '').sum()),
               'reward_sound_vials': ' '.join(map(str, sorted(trials[trials.reward_sound != ''].vial.unique()))),
               'optotag_triggers': 0 if triggers is None else len(triggers),
               'duration_min': round(t_total / 60, 1), 'problems': len(problems)}
    if quiet:
        return summary, trials, ev

    t0 = trials.iloc[0]
    print(f'\n=== {path.name} ===')
    print(f'Mouse {mouse}, day {day}' if mouse else '(no DayN_<mouse> in file name)')
    print(f'Odor list: {Path(odor_list).name if odor_list else "none found - familiar/novel unknown"}')
    print(f'\nSession type (inferred): {summary["type"]}')
    if sound_only:
        print('  no odors, the valves stay at rest; sounds in trial order: '
              + sound_runs(trials.reward_sound.tolist()))
    if blocks_ok:
        pre_txt = (f'preblock of {pre} trials of vial {trials.vial.iloc[0]}, then ' if pre else '')
        print(f'  {pre_txt}{n_blocks} blocks x {trials.vial.nunique()} odors '
              '(each odor once per block, shuffled within block)')
    print(f'  {len(trials)} trials, {len(ev)} events, '
          f'{int(t_total // 3600)} h {t_total % 3600 / 60:.0f} min ({t_total / 60:.1f} min)')
    if triggers is not None:
        for _, tr in triggers.iterrows():
            print(f'  optotagging trigger: laser {tr.laser} at {tr.t / 60:.2f} min, '
                  f'{tr.t - trials.t_end.iloc[-1]:g} s after the last trial, '
                  + (f'on for {tr.on_ms:g} ms' if tr.on_ms == tr.on_ms else 'last line of the file')
                  + f'; the file runs {t_total - tr.t:g} s past it'
                  + (', cameras on!' if (ev.face_cam | ev.thermal_cam)[tag].any() else ', cameras off'))

    print('\nTrial structure (relative to trial start = thermal cam pulse):')
    print(f'  {"sound" if sound_only else "odor"} on at +{t0.odor_delay:g} s for {t0.odor_dur:g} s; trial ends at '
          f'+{t0.trial_dur:g} s; face cam{" + photometry TTL" if ev.ttl2.any() else ""} '
          'on for the whole trial')
    print(f'  ITI (trial end -> next start): min {trials.iti.min():.2f}, median '
          f'{trials.iti.median():.2f}, mean {trials.iti.mean():.2f}, max '
          f'{trials.iti.max():.2f} s')
    if sound_only:
        print(f'\nSounds: {trials.reward_sound.value_counts().to_dict()}')
        print(f'Laser: {laser.laser.value_counts().to_dict() if len(laser) else "none"} '
              f'of {len(trials)} trials')
        print('\nChecks: ' + ('all OK' if not problems else ''))
        for p in problems:
            print(f'  ! {p}')
        return summary, trials, ev
    print(f'  max consecutive repeats of one vial (excl. preblock): '
          f'{max_run(trials.vial[trials.block > 0] if blocks_ok else trials.vial)}')

    print('\nVials:')
    per_vial = (trials.groupby('vial')
                .agg(board=('board', 'first'), valve=('valve', 'first'),
                     condition=('condition', 'first'), chemical=('chemical', 'first'),
                     n=('trial', 'size'),
                     laser=('laser', lambda s: ','.join(sorted(set(s) - {''}))),
                     n_laser=('laser', lambda s: (s != '').sum()),
                     first_trial=('trial', 'min'))
                .reset_index())
    order = {'familiar': 0, 'novel': 1, 'odor': 1, 'not in list': 2, 'blank': 3}
    per_vial = per_vial.sort_values(['condition', 'vial'],
                                    key=lambda c: c.map(order) if c.name == 'condition' else c)
    print(per_vial.to_string(index=False))

    print('\nConditions:')
    for c, g in trials.groupby('condition'):
        print(f'  {c:12s} {g.vial.nunique():2d} vials, {len(g):3d} trials, '
              f'{(g.laser != "").sum():3d} with laser')
    if len(laser):
        for code, g in laser.groupby('laser'):
            print(f'Laser {code}: vials {sorted(g.vial.unique().tolist())} ({len(g)} trials)')
    else:
        print('No laser trials.')
    for code, g in trials[trials.reward_sound != ''].groupby('reward_sound'):
        print(f'{code}: vials {sorted(g.vial.unique().tolist())} ({len(g)} trials)')

    print('\nChecks: ' + ('all OK' if not problems else ''))
    for p in problems:
        print(f'  ! {p}')
    return summary, trials, ev


#%% Figure
INK, INK_2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
COND_COLORS = {'familiar': '#2a78d6', 'odor': '#2a78d6', 'novel': '#eb6834',
               'not in list': '#1baf7a', 'blank': '#8a8984', 'sound only': '#2a78d6'}


def _on_intervals(ev, col, t_lo, t_hi):
    t = ev.t_ms.values / 1000
    state = ev[col].values != '' if ev[col].dtype == object else ev[col].values.astype(bool)
    t_next = np.r_[t[1:], t[-1]]
    keep = state & (t_next > t_lo) & (t < t_hi)
    return [(max(a, t_lo), min(b, t_hi) - max(a, t_lo)) for a, b in zip(t[keep], t_next[keep])]


def plot_session(path, trials, ev, out_path):
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9, 'text.color': INK, 'axes.labelcolor': INK_2,
                         'xtick.color': INK_2, 'ytick.color': INK_2,
                         'axes.edgecolor': INK_2, 'axes.spines.top': False,
                         'axes.spines.right': False})
    order = {'familiar': 0, 'novel': 1, 'odor': 1, 'not in list': 2, 'blank': 3}
    sound_only = (trials.vial == 0).all()
    if sound_only:  # one row per sound instead of per vial
        trials = trials.assign(vial=trials.reward_sound.replace('', 'none'), chemical='')
        vials = sorted(trials.vial.unique())
    else:
        vials = (trials.groupby('vial').condition.first().map(order)
                 .reset_index().sort_values(['condition', 'vial']).vial.tolist())
    ypos = {v: i for i, v in enumerate(vials)}

    fig = plt.figure(figsize=(11, 4 + 0.16 * len(vials)), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.16 * len(vials) + 1.2, 2.2])
    ax_t = fig.add_subplot(gs[0, :])
    ax_a = fig.add_subplot(gs[1, 0])
    ax_h = fig.add_subplot(gs[1, 1])

    # Session timeline: one dot per trial at odor onset, laser trials ringed
    for b in trials.groupby('block').trial.min().iloc[1:]:
        ax_t.axvline(trials.t_odor_on[b - 1] / 60, color=GRID, lw=1, zorder=0)
    for cond, g in trials.groupby('condition'):
        ax_t.scatter(g.t_odor_on / 60, g.vial.map(ypos), s=30, color=COND_COLORS[cond],
                     edgecolor='white', linewidth=0.8, label=cond, zorder=2)
    las = trials[trials.laser != '']
    if len(las):
        ax_t.scatter(las.t_odor_on / 60, las.vial.map(ypos), s=90, facecolor='none',
                     edgecolor=INK, linewidth=1.2, label='laser', zorder=3)
    labels = [f'{v}' + (f'  {c[:14]}' if c else '') for v, c in
              zip(vials, trials.groupby('vial').chemical.first()[vials])]
    ax_t.set_yticks(range(len(vials)), labels)
    ax_t.set_ylim(len(vials) - 0.5, -0.5)
    ax_t.set_xlabel('Time in session (min)')
    ax_t.set_ylabel('Sound' if sound_only else 'Vial')
    ax_t.set_title(f'{Path(path).name} - {len(trials)} trials'
                   + ('' if sound_only else ' (grey lines = block starts)'), loc='left', color=INK)
    ax_t.legend(loc='upper left', bbox_to_anchor=(1.0, 1.0), frameon=False)

    # Anatomy of one trial: on-periods of every channel
    ex = las.iloc[0] if len(las) else trials[trials.block == trials.block.max()].iloc[0]
    t_lo, t_hi = ex.t_start - 2, ex.t_end + 2
    channels = [('face_cam', 'Face cam'), *([('ttl2', 'Photometry TTL')] if ev.ttl2.any() else []),
                ('thermal_cam', 'Thermal cam'), ('odor_bits', 'Odor valve'),
                ('ttl', 'Digital TTL'), ('laser', 'Laser'), ('reward_sound', 'Reward/sound')]
    for i, (col, name) in enumerate(channels):
        ax_a.broken_barh(_on_intervals(ev.assign(odor_bits=ev.odor_bits > 0), col, t_lo, t_hi),
                         (i - 0.3, 0.6), color=INK_2 if col != 'laser' else '#2a78d6')
    ax_a.set_yticks(range(len(channels)), [n for _, n in channels])
    ax_a.set_ylim(len(channels) - 0.5, -0.5)
    ax_a.set_xlim(t_lo, t_hi)
    ticks = np.arange(0, ex.trial_dur + 0.1, 2)
    ax_a.set_xticks(ex.t_start + ticks, [f'{x:g}' for x in ticks])
    ax_a.set_xlabel('Time from trial start (s)')
    ax_a.set_title(f'One trial (#{ex.trial}, {"sound" if sound_only else "vial"} {ex.vial}'
                   f'{", laser " + ex.laser if ex.laser else ""})', loc='left', color=INK)

    # ITI distribution
    ax_h.hist(trials.iti.iloc[1:], bins=np.arange(np.floor(trials.iti.min()),
                                                  trials.iti.max() + 0.25, 0.25),
              color='#2a78d6', edgecolor='white', linewidth=1)
    ax_h.set_xlabel('ITI: trial end to next trial start (s)')
    ax_h.set_ylabel('Trials')
    ax_h.set_title(f'ITI, median {trials.iti.median():.1f} s', loc='left', color=INK)
    ax_h.grid(axis='y', color=GRID, lw=0.8)
    ax_h.set_axisbelow(True)

    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f'Figure saved to {out_path}')


#%% Main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('paths', nargs='+', help='experiment .txt files or folders')
    ap.add_argument('--odor-list', help='odor_list_*.csv to use (default: found next to the .txt)')
    ap.add_argument('--plot', action='store_true', help='save <file>_summary.png next to each file')
    ap.add_argument('--csv', action='store_true', help='save the trial table as <file>_trials.csv')
    ap.add_argument('--quiet', action='store_true', help='only print the summary table')
    args = ap.parse_args()

    files = []
    for p in map(Path, args.paths):
        files += (sorted(p.glob('Day*.txt'), key=lambda f: (parse_name(f)[1] or '',
                                                            parse_name(f)[0] or 0))
                  if p.is_dir() else [p])
    files = [f for f in files if not f.stem.endswith(('_trials', '_subtracted'))]

    summaries = []
    for f in files:
        summary, trials, ev = describe(f, args.odor_list, args.quiet)
        summaries.append(summary)
        if args.csv:
            trials.to_csv(f.with_name(f'{f.stem}_trials.csv'), index=False)
        if args.plot:
            plot_session(f, trials, ev, f.with_name(f'{f.stem}_summary.png'))

    if len(summaries) > 1 or args.quiet:
        print('\n=== Summary ===')
        print(pd.DataFrame(summaries).to_string(index=False))


if __name__ == '__main__':
    main()
