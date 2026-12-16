#!/usr/bin/env python
"""Replay the PyCBC Live coincidence + background estimation offline from
the single-detector triggers stored in the per-chunk {ifo1}{ifo2}-Live-*.hdf files,
in order to test different --ifar-remove-threshold values without
re-running the live search.

The chunk files store exactly the trigger arrays that the live Coincer's
add_singles() received, so feeding them back in chronological order
reproduces the rolling background estimation.

Several thresholds can be replayed in one pass (the trigger files are read
only once); use 'none' to disable the dirty-chunk removal entirely.

Example:
    python redo_coincs.py \
        --trigger-dir output/with-loud-foregrounds \
        --ifar-remove-threshold none 0.1 1 10 \
        --output-file replayed_coincs.hdf --verbose
"""

import argparse
import glob
import importlib.util
import logging
import os
import re
import sys
from tqdm import tqdm

import h5py
import numpy

THIS_DIR = os.path.dirname(os.path.abspath(__file__))

# Trigger columns stored per ifo in the live chunk files (everything the
# statistic and the coincer need; psd/gates/loudest/approximant excluded)
TRIGGER_KEYS = [
    'snr', 'chisq', 'chisq_dof', 'coa_phase', 'end_time', 'f_lower',
    'mass1', 'mass2', 'sigmasq', 'spin1z', 'spin2z',
    'template_duration', 'template_id', 'template_hash', 'sg_chisq',
]

# Subset stored when --store-single-det-info is set (includes 'stat' which
# is added by add_singles at runtime and 'chunk_start' as a GPS label)
SINGLE_DET_KEYS = [
    'end_time', 'snr', 'chisq', 'template_id', 'template_hash',
    'mass1', 'mass2', 'spin1z', 'spin2z', 'stat',
]


def load_local_coinc(coinc_path=None):
    """Load the modified local coinc.py as pycbc.events.coinc"""
    if coinc_path is None:
        coinc_path = os.path.join(THIS_DIR, "coinc.py")
    import pycbc.events
    spec = importlib.util.spec_from_file_location(
        "pycbc.events.coinc", coinc_path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["pycbc.events.coinc"] = mod
    spec.loader.exec_module(mod)
    pycbc.events.coinc = mod
    return mod


def chunk_start_time(filename):
    m = re.search(r'-(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?)\.hdf$',
                  os.path.basename(filename))
    if m is None:
        raise ValueError(f"Cannot parse GPS time from {filename}")
    return float(m.group(1))


def read_chunk(filename, ifos):
    """Read one live chunk file into a results dict as add_singles expects.

    An ifo is considered valid (i.e. was live) if its trigger datasets are
    present, even when empty. Ifos that were not live are omitted.
    """
    results = {}
    with h5py.File(filename, 'r') as f:
        for ifo in ifos:
            if ifo not in f or 'snr' not in f[ifo]:
                continue
            grp = f[ifo]
            results[ifo] = {k: grp[k][:] for k in TRIGGER_KEYS if k in grp}
    return results


def defaults_from_chunk_file(filename):
    """Parse the pycbc_live command line stored in the chunk files, so the
    replay defaults always match the run that produced the triggers."""
    with h5py.File(filename, 'r') as f:
        if 'command_line' not in f.attrs:
            return None
        cmd = [str(x) for x in f.attrs['command_line']]
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument('--bank-file')
    p.add_argument('--statistic-files', nargs='+')
    p.add_argument('--ranking-statistic')
    p.add_argument('--sngl-ranking')
    p.add_argument('--statistic-features', nargs='*')
    p.add_argument('--statistic-keywords', nargs='*')
    p.add_argument('--timeslide-interval', type=float)
    p.add_argument('--background-ifar-limit', type=float)
    p.add_argument('--analysis-chunk', type=int)
    p.add_argument('--coinc-window-pad', type=float)
    p.add_argument('--veto-injection-time-file', type=str)
    stored, _ = p.parse_known_args(cmd[1:])
    return stored


def parse_thresholds(values):
    out = {}
    for v in values:
        if v.lower() == 'none':
            out['no_removal'] = None
        else:
            out[f'ifar_thr_{v}'] = float(v)
    return out


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--trigger-dir', required=True, nargs='+',
        help="Directories containing the {ifo1}{ifo2}-Live-*.hdf chunk files")
    parser.add_argument('--start-time', type=float,
        help="Skip chunk files starting before this GPS time")
    parser.add_argument('--output-file', required=True)
    parser.add_argument('--ifar-remove-threshold', nargs='+',
        default=['none'],
        help="One or more thresholds (years) to replay; 'none' disables "
             "the dirty-chunk removal")
    parser.add_argument('--ifos', nargs=2, default=['E1', 'E2'])
    # If not given, these are taken from the pycbc_live command line
    # stored in the chunk files of the run being replayed
    parser.add_argument('--bank-file')
    parser.add_argument('--statistic-files', nargs='+')
    parser.add_argument('--ranking-statistic')
    parser.add_argument('--sngl-ranking')
    parser.add_argument('--statistic-features', nargs='*')
    parser.add_argument('--statistic-keywords', nargs='*')
    parser.add_argument('--veto-injection-time-file', type=str)
    parser.add_argument('--timeslide-interval', type=float)
    parser.add_argument('--background-ifar-limit', type=float)
    parser.add_argument('--analysis-chunk', type=int)
    parser.add_argument('--coinc-window-pad', type=float)
    parser.add_argument('--max-files', type=int,
        help="Only process the first N chunk files (for testing)")
    parser.add_argument('--store-single-det-info', action='store_true',
        help="Store per-trigger single-detector arrays (end_time, snr, chisq, "
             "template_id, mass1, mass2, spin1z, spin2z, stat, chunk_start) "
             "in the output file under the 'singles/{ifo}' group for "
             "post-hoc coincidence diagnostics.")
    parser.add_argument('--store-background-coincs', action='store_true',
        help="Store the end times, template id, timeslide offset, stat and "
             "chunk_start of every background coinc added, under the "
             "'{threshold}/background_coincs' group. Included in "
             "--store-single-det-info.")
    parser.add_argument('--boundary-veto-window', type=float, default=0.1,
        help="If a loud trigger (or injection) falls within this many seconds "
             "of a chunk boundary, the neighbouring chunk is also flagged as "
             "loud. Default: 0.1 s.")
    parser.add_argument('--coinc-path',
        help="Path to coinc.py to load as pycbc.events.coinc "
             "(default: coinc.py in the same directory as this script)")
    parser.add_argument('--verbose', action='store_true')
    return parser.parse_args()


def main():
    args = parse_args()
    logging.basicConfig(
        format='%(asctime)s %(levelname)s %(message)s',
        level=logging.INFO if args.verbose else logging.WARNING)

    coincmod = load_local_coinc(args.coinc_path)
    logging.info("Using %s", coincmod.__file__)

    ifos = args.ifos
    # File names list the ifos alphabetically, whatever order --ifos has
    prefix = ''.join(sorted(ifos))
    files = []
    for tdir in args.trigger_dir:
        found = glob.glob(os.path.join(tdir, f'{prefix}V1-Live*.hdf')) or \
                glob.glob(os.path.join(tdir, f'{prefix}-Live*.hdf'))
        if not found:
            sys.exit(f"No {prefix}-Live or {prefix}V1-Live-*.hdf files found in {tdir}")
        files += found

    if args.start_time is not None:
        files = [f for f in files if chunk_start_time(f) >= args.start_time]
    files = sorted(files, key=chunk_start_time)[:args.max_files]
    print(f'Found {len(files)} files')

    logging.info("Replaying %d chunk files", len(files))

    # For each required option: explicit CLI arg wins; only fall back to the
    # value stored in the chunk file (or a hardcoded default) when the user
    # did not provide it on the command line.
    STORED_KEYS = ['bank_file', 'statistic_files', 'ranking_statistic',
                   'sngl_ranking', 'timeslide_interval',
                   'background_ifar_limit', 'analysis_chunk', 'coinc_window_pad']
    hardcoded = {'coinc_window_pad': 0.002}

    OPTIONAL_KEYS = ['statistic_features', 'statistic_keywords']
    needs_stored = any(getattr(args, k) is None
                       for k in STORED_KEYS + OPTIONAL_KEYS)
    stored = defaults_from_chunk_file(files[0]) if needs_stored else None

    for key in STORED_KEYS:
        user_val = getattr(args, key)
        if user_val is not None:
            logging.info("CLI: %s = %s", key, user_val)
            continue
        val = getattr(stored, key, None) if stored else None
        if val is None:
            val = hardcoded.get(key)
        if val is None:
            sys.exit(f"--{key.replace('_', '-')} not given and not "
                     f"found in the stored pycbc_live command line")
        setattr(args, key, val)
        logging.info("Stored default: %s = %s", key, val)

    for key in OPTIONAL_KEYS:
        if getattr(args, key) is None:
            setattr(args, key, getattr(stored, key, None) or [])
        logging.info("%s = %s", key, getattr(args, key))

    with h5py.File(args.bank_file, 'r') as bank:
        num_templates = len(bank['mass1'])
    logging.info("%d templates in %s", num_templates, args.bank_file)

    thresholds = parse_thresholds(args.ifar_remove_threshold)

    # Same statistic kwargs that pycbc_live builds from its command line
    from pycbc.events import stat as pycbcstat
    stat_kwargs = pycbcstat.parse_statistic_feature_options(
        args.statistic_features, args.statistic_keywords)
    print(f'Statistic features {args.statistic_features}, '
          f'keywords {args.statistic_keywords}')

    # Convert injection times → chunk indices once, shared across all coincers
    injection_veto_chunks = None
    veto_file = getattr(args, 'veto_injection_time_file', None)
    if veto_file:
        times = numpy.atleast_1d(numpy.loadtxt(veto_file))
        injection_veto_chunks = sorted(
            coincmod.chunk_indices_with_boundary(
                times, args.analysis_chunk, args.boundary_veto_window
            )
        )
        logging.info("Loaded %d injection veto times → %d unique chunks "
                     "(boundary_veto_window=%.3f s) from %s",
                     len(times), len(injection_veto_chunks),
                     args.boundary_veto_window, veto_file)

    coincers = {}
    for label, thr in thresholds.items():
        coincers[label] = coincmod.LiveCoincTimeslideBackgroundEstimator(
            num_templates,
            args.analysis_chunk,
            args.ranking_statistic,
            args.sngl_ranking,
            args.statistic_files,
            ifos=args.ifos,
            ifar_limit=args.background_ifar_limit,
            timeslide_interval=args.timeslide_interval,
            coinc_window_pad=args.coinc_window_pad,
            return_background=False,
            return_background_info=args.store_background_coincs
                or args.store_single_det_info,
            ifar_remove_threshold=thr,
            injection_veto_chunks=injection_veto_chunks,
            boundary_veto_window=args.boundary_veto_window,
            **stat_kwargs,
        )

    candidates = {label: [] for label in thresholds}
    bg_time_history = {label: [] for label in thresholds}
    bg_count_history = {label: [] for label in thresholds}
    # Per-coinc background metadata: label -> hdf-key -> list of arrays
    bg_coinc_info = {label: {} for label in thresholds}
    chunk_starts = []

    singles_store = None
    if args.store_single_det_info:
        singles_store = {ifo: {k: [] for k in SINGLE_DET_KEYS + ['chunk_start']}
                         for ifo in ifos}

    for i, fn in tqdm(enumerate(files)):
        results = read_chunk(fn, args.ifos)
        t0 = chunk_start_time(fn)
        chunk_starts.append(t0)
        logging.info("[%d/%d] %s: %s", i + 1, len(files),
                     os.path.basename(fn),
                     {ifo: len(r['snr']) for ifo, r in results.items()})

        first_res = None
        for label, coincer in coincers.items():
            # add_singles mutates the per-ifo dicts (adds a 'stat' key),
            # so give each coincer its own shallow copies; the underlying
            # arrays are shared and never modified
            res = {ifo: dict(d) for ifo, d in results.items()}
            cr = coincer.add_singles(res)
            # Capture res from the first coincer (stat is the same for all,
            # determined solely by the ranking statistic and trigger values)
            if first_res is None:
                first_res = res

            # Accumulate per-coinc background metadata (chunk_start column
            # added here so chunks can be identified in the final table)
            for key, val in cr.items():
                if key.startswith('background_coincs/'):
                    bg_coinc_info[label].setdefault(key, []).append(
                        numpy.asarray(val))
            if 'background_coincs/stat' in cr:
                n_bkg = len(cr['background_coincs/stat'])
                bg_coinc_info[label].setdefault(
                    'background_coincs/chunk_start', []).append(
                    numpy.full(n_bkg, t0))

            bg_time_history[label].append(
                float(cr.get('background/time', [coincer.background_time])[0])
                if cr else float(coincer.background_time))
            bg_count_history[label].append(len(coincer.coincs))

            if 'foreground/ifar' in cr:
                cand = {'chunk_start': t0}
                for key, val in cr.items():
                    if not key.startswith('foreground/'):
                        continue
                    name = key[len('foreground/'):].replace('/', '_')
                    if name == 'type':
                        continue
                    try:
                        v = val[0] if isinstance(val, numpy.ndarray) else val
                        cand[name] = float(v)
                    except (TypeError, ValueError):
                        # non-scalar entries (e.g. the structured 'stat'
                        # single-detector field) are skipped
                        continue
                candidates[label].append(cand)
                logging.info("    %s: candidate ifar=%.3g stat=%.3f",
                             label, cand['ifar'], cand['stat'])

        if singles_store is not None and first_res is not None:
            for ifo in ifos:
                if ifo not in first_res:
                    continue
                ifo_data = first_res[ifo]
                n = len(ifo_data.get('snr', []))
                if n == 0:
                    continue
                singles_store[ifo]['chunk_start'].append(numpy.full(n, t0))
                for key in SINGLE_DET_KEYS:
                    arr = ifo_data.get(key)
                    if arr is None or len(arr) != n:
                        arr = numpy.full(n, numpy.nan)
                    singles_store[ifo][key].append(numpy.asarray(arr))

    logging.info("Writing %s", args.output_file)
    with h5py.File(args.output_file, 'w') as out:
        out.attrs['trigger_dir'] = ' '.join(map(os.path.abspath, args.trigger_dir))
        out.attrs['command'] = ' '.join(sys.argv)
        out['chunk_start_times'] = numpy.array(chunk_starts)

        for label, coincer in coincers.items():
            g = out.create_group(label)
            thr = thresholds[label]
            g.attrs['ifar_remove_threshold'] = \
                numpy.nan if thr is None else thr

            g['background/stat'] = coincer.coincs.data
            g['background/time'] = numpy.array([coincer.background_time])
            g['background/time_per_chunk'] = \
                numpy.array(bg_time_history[label])
            g['background/count_per_chunk'] = \
                numpy.array(bg_count_history[label])

            loud = sorted(coincer.loud_chunks | coincer.injection_veto_chunks)
            g['loud_chunks/start'] = \
                numpy.array(loud, dtype=numpy.float64) * args.analysis_chunk
            g.attrs['analysis_chunk'] = args.analysis_chunk

            cands = candidates[label]
            cols = sorted({k for c in cands for k in c})
            for col in cols:
                g[f'candidates/{col}'] = numpy.array(
                    [c.get(col, numpy.nan) for c in cands])
            g.attrs['num_candidates'] = len(cands)

            for key, arrays in bg_coinc_info[label].items():
                arrays = [a for a in arrays if len(a) > 0]
                if arrays:
                    g[key] = numpy.concatenate(arrays)

        if singles_store is not None:
            sg = out.create_group('singles')
            for ifo in ifos:
                ig = sg.create_group(ifo)
                for key in SINGLE_DET_KEYS + ['chunk_start']:
                    chunks = [a for a in singles_store[ifo][key] if len(a) > 0]
                    if chunks:
                        ig[key] = numpy.concatenate(chunks)
            logging.info("Stored single-detector info: %s",
                         {ifo: sum(len(a) for a in singles_store[ifo]['snr'])
                          for ifo in ifos})

    print(f"\n{'threshold':>12} {'candidates':>10} {'loud chunks':>12} "
          f"{'inj vetoes':>10} {'bkg coincs':>10} {'bkg time (yr)':>14}")
    sec_to_year = 1. / (365.25 * 24 * 3600)
    for label, coincer in coincers.items():
        print(f"{label:>12} {len(candidates[label]):>10} "
              f"{len(coincer.loud_chunks):>12} "
              f"{len(coincer.injection_veto_chunks):>10} "
              f"{len(coincer.coincs):>10} "
              f"{coincer.background_time * sec_to_year:>14.4g}")


if __name__ == '__main__':
    main()
