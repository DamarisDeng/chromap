#!/usr/bin/env python3
"""Compare configured binaries with independently built original and lexico trees."""
import argparse
from pathlib import Path
import re

from compare import (build_helpers, check_truth, decode_index, fixtures, require,
                     run, seed_cases)


def diagnostics(log, directory, tagged):
    if tagged:
        marker = b'Minimizer scheme: lexico\n'
        require(log.count(marker) == 1, 'missing or repeated scheme label')
        log = log.replace(marker, b'')
    log = log.replace(str(directory).encode(), b'<work>')
    log = re.sub(rb'\b[0-9]+\.[0-9]+s\b', b'<time>', log)
    return re.sub(rb'\[M::Statistics::[0-9.]+\]', b'[M::Statistics]', log)


def compare_scheme(scheme, reference, candidate, out, truth, cases):
    tag = {'original': 0, 'lexico': 0x4c580100}[scheme]
    work = out / scheme
    work.mkdir()
    builds = [(reference, 'objs', 'chromap'),
              (candidate, 'objs_' + scheme, 'chromap-' + scheme)]
    results = []
    for label, (tree, objects, binary) in zip(('reference', 'configured'), builds):
        directory = work / label
        directory.mkdir()
        build_helpers(tree, directory, objects)
        exe = tree / binary
        tagged = label == 'configured' and scheme == 'lexico'
        seeds = run(directory, 'seeds', [directory / 'dump_minimizers'], cases)[0]
        require(len(seeds.splitlines()) == len(cases.splitlines()), 'missing cases')
        result = {'seeds': seeds}
        for name, ref, k, w in [('bundled', candidate / 'test/ref.fa', 17, 7),
                                ('small', out / 'ref.fa', 7, 3),
                                ('main', out / 'ref.fa', 17, 7)]:
            index = directory / (name + '.index')
            flags = ['-k', k, '-w', w] if name == 'small' else []
            log = run(directory, name, [exe, '-i', '-r', ref, '-o', index] + flags)[1]
            result[name + '.log'] = diagnostics(log, directory, tagged)
            (stored_k, window, entries), image = decode_index(index)
            expected_k = k | tag if label == 'configured' else k
            require((stored_k, window) == (expected_k, w), (scheme, name, 'header'))
            # decode_index masks unused khash slots. Compare every byte after
            # the independently checked k field, including occurrence order.
            result[name] = (entries, image[4:])
            if label == 'configured':
                print(scheme, name, 'bytes', len(image), 'seeds',
                      sum(map(len, entries.values())), 'keys', len(entries))
            if name != 'bundled':
                result[name + '.queries'] = run(directory, name + '.queries', [
                    directory / 'check_index', ref, index, out / 'probes.fq'])[0]

        for paired in (False, True):
            for fmt in ('PAF', 'SAM'):
                name = ('pe.' if paired else 'se.') + fmt
                dest = directory / name
                args = [exe, '-r', out / 'ref.fa', '-x', directory / 'main.index',
                        '-1', out / 'r1.fq', '-q', 0, '-t', 2, '--' + fmt, '-o', dest]
                if paired:
                    args.extend(['-2', out / 'r2.fq'])
                log = run(directory, name, args)[1]
                result[name + '.log'] = diagnostics(log, directory, tagged)
                result[name] = dest.read_bytes()
                check_truth(result[name], fmt, paired, truth)
        results.append(result)
    for key in results[0]:
        require(results[0][key] == results[1][key], (scheme, key, 'mismatch'))
    print('PASS', scheme, len(cases.splitlines()), 'ordered seed cases, 3 indexes,',
          '2 query traces, SE/PE PAF and SAM with known truth, and diagnostics')
    return results[1]['seeds']


def reject_mismatches(candidate, out):
    for scheme, other in [('original', 'lexico'), ('lexico', 'original')]:
        exe = candidate / ('chromap-' + scheme)
        for paired in (False, True):
            name = scheme + ('.pe' if paired else '.se') + '.mismatch'
            dest = out / (name + '.paf')
            args = [exe, '-r', out / 'ref.fa', '-1', out / 'r1.fq', '--PAF',
                    '-x', out / other / 'configured/main.index', '-o', dest]
            if paired:
                args.extend(['-2', out / 'r2.fq'])
            log = run(out, name, args, fail=True)[1]
            require(b'Minimizer mismatch' in log and not dest.exists(), name)
    print('PASS both index mismatches rejected before SE and PE output')


def reject_bad_inputs(candidate, out):
    exe = candidate / 'chromap-lexico'
    for option, value in [('-k', 0), ('-k', 29), ('-w', 0), ('-w', 256)]:
        name = 'invalid' + option + str(value)
        dest = out / (name + '.index')
        log = run(out, name, [exe, '-i', '-r', out / 'ref.fa', '-o', dest,
                              option, value], fail=True)[1]
        require(b'Invalid minimizer parameters' in log and not dest.exists(), name)
    truncated = out / 'truncated.index'
    truncated.write_bytes(b'')
    for name, index, message in [
            ('truncated', truncated, b'Truncated index header'),
            ('untagged', out / 'lexico/reference/main.index', b'Minimizer mismatch')]:
        dest = out / (name + '.paf')
        log = run(out, name, [exe, '-r', out / 'ref.fa', '-x', index, '-1',
                              out / 'r1.fq', '--PAF', '-o', dest], fail=True)[1]
        require(message in log and not dest.exists(), name)
    print('PASS invalid k/window and truncated or untagged lexico index rejected')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('original', 'lexico', 'candidate', 'out'):
        parser.add_argument('--' + flag, type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True)
    truth = fixtures(out)
    cases = ('\n'.join(seed_cases()) + '\n').encode()
    (out / 'seed_cases.txt').write_bytes(cases)
    candidate = args.candidate.resolve()
    original = compare_scheme('original', args.original.resolve(), candidate,
                              out, truth, cases)
    lexico = compare_scheme('lexico', args.lexico.resolve(), candidate,
                            out, truth, cases)
    require(original != lexico, 'fixture failed to distinguish the schemes')
    reject_mismatches(candidate, out)
    reject_bad_inputs(candidate, out)
