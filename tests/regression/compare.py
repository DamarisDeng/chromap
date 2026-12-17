#!/usr/bin/env python3
"""Compare two built Chromap trees (flat or grouped), using small fixtures."""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import random
import re
import struct
import subprocess

TESTS = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def run(directory, name, args, stdin=None, fail=False):
    cmd = [str(arg) for arg in args]
    proc = subprocess.run(cmd, input=stdin, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE)
    (directory / (name + '.stdout')).write_bytes(proc.stdout)
    (directory / (name + '.log')).write_bytes(proc.stderr)
    with (directory / 'commands.jsonl').open('a') as file:
        print(json.dumps([name, proc.returncode, cmd]), file=file)
    require((proc.returncode != 0) == fail and proc.returncode >= 0,
            (name, proc.returncode, proc.stderr[-1200:]))
    return proc.stdout, proc.stderr, proc.returncode


def build_helpers(root, work, objdir='objs'):
    src = root / 'src'
    flags = [os.environ.get('CXX', 'g++'), '-std=c++11', '-Wall', '-O2',
             '-msse4.1', '-fopenmp', '-I' + str(src)]
    flags.extend('-I' + str(p) for p in sorted(src.iterdir()) if p.is_dir())
    for group, name, objects in [
            ('unit', 'dump_minimizers', ['minimizer_generator']),
            ('integration', 'check_index', ['minimizer_generator', 'index',
             'sequence_batch', 'candidate_processor', 'draft_mapping_generator',
             'alignment'])]:
        sources = [TESTS / group / (name + '.cc')]
        for obj in objects:
            matches = list((root / objdir).rglob(obj + '.o'))
            require(len(matches) == 1, ('clean build required', root, obj))
            sources.extend(matches)
        run(work, name + '.build', flags + sources + ['-lz', '-o', work / name])


def rc(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def seed_cases():
    yield '3 2 CACG'
    yield '3 2 AAA AAAA'
    yield '3 2 - NN A'
    for word in itertools.product('ACGT', repeat=5):
        yield '3 2 ' + ''.join(word)
    rng = random.Random(901)
    for k, w in itertools.product((1, 2, 3, 4, 17, 28), (1, 2, 7, 255)):
        s = ''.join(rng.choice('ACGT') for _ in range(k + 2*w + 50))
        for word in (s, rc(s), s.lower(), 'AT'*300, 'A'*600, 'N'+s+'N',
                     s[:k+w]+'NN'+s, 'ACGTN'*100):
            yield f'{k} {w} {word}'
        for n in (k-1, k, k+1, k+w-2, k+w-1, k+w):
            yield f'{k} {w} {s[:n] or "-"}'


def seed_test(work):
    cases = list(seed_cases())
    data = ('\n'.join(cases)+'\n').encode()
    (work / 'seed_cases.txt').write_bytes(data)
    lines = run(work, 'seeds', [work / 'dump_minimizers'], data)[0].splitlines()
    require(len(lines) == len(cases), 'missing seed case')
    require(lines[0].split() == [b'42:5:0:2:1'], lines[0])
    # AAA selects TTT by first hash. The second contig adds bit 33.
    require(lines[1].split() == [b'3:5:0:2:1', b'3:8589934599:1:3:1'], lines[1])
    require(not lines[2], 'short input emitted a seed')
    return lines


def fixtures(out):
    rng = random.Random(902)

    def dna(n):
        return ''.join(rng.choice('ACGT') for _ in range(n))

    ref = dna(15000)
    repeats = ''.join(ref[a:a+150] + dna(200)
                      for a, n in [(2000, 2), (500, 3), (4000, 4), (8000, 8), (9000, 9)]
                      for _ in range(n-1))
    (out / 'ref.fa').write_text('>chrA\n' + ref + '\n>chrB\n' + repeats + '\n')
    truth, reads = {}, [[], [], []]
    for i in range(12):
        a = 700 + 600*i
        b = a + 360
        mates = [(a, a+100, '+'), (b-85, b, '-')]
        if i % 2:
            mates.reverse()
        q = 'r{}!chrA!{}_{}!{}_{}!{}{}'.format(
            i, mates[0][0], mates[1][0], mates[0][1], mates[1][1],
            mates[0][2], mates[1][2])
        for j, (start, end, strand) in enumerate(mates):
            name = q + '/' + str(j+1)
            seq = ref[start:end]
            reads[j].append((name, seq if strand == '+' else rc(seq)))
            truth[name] = (strand, start, end)
        reads[2].append((q, 'ACGTACGA' if i == 1 else 'ACGTACGT'))
    (out / 'whitelist.txt').write_text('ACGTACGT\n')
    (out / 'truth.json').write_text(json.dumps(truth, sort_keys=True))

    def fastq(name, records):
        (out / name).write_text(''.join('@{}\n{}\n+\n{}\n'.format(
            q, s, 'I'*len(s)) for q, s in records))

    for name, records in zip(('r1.fq', 'r2.fq', 'bc.fq'), reads):
        fastq(name, records)
    s = ref[4000:4100]
    probes = [s, rc(s), s[:40]+'A'+s[40:], s[:40]+s[41:],
              s[:40]+'N'+s[41:], s[:40]+rc(s[40:41])+s[41:],
              ref[:100], ref[-100:], 'N'*100, dna(100)]
    probes += [ref[a:a+100] for a in (500, 2000, 8000, 9000)]
    fastq('probes.fq', enumerate(probes))
    return truth


def decode_index(path):
    """Validate native khash layout. Mask only inactive key/value bytes."""
    data = bytearray(path.read_bytes())
    k, w, count, buckets, size, occupied, limit = struct.unpack_from('=ii5I', data)
    require(count == size == occupied and size <= limit <= buckets, 'table header')
    keys = 28 + 4 * max(1, buckets >> 4)
    values = keys + 8*buckets
    start = values + 8*buckets
    nhits, = struct.unpack_from('=I', data, start)
    require(len(data) == start+4+8*nhits, 'index length')
    logical = {}
    ranges = []
    for i in range(buckets):
        state = (data[28+i//4] >> (2*(i % 4))) & 3
        if state:
            require(state == 2, 'unexpected deleted slot')
            for base in (keys, values):
                data[base+8*i:base+8*i+8] = bytes(8)
            continue
        key, = struct.unpack_from('=Q', data, keys+8*i)
        value, = struct.unpack_from('=Q', data, values+8*i)
        if key & 1:
            hits = (value,)
        else:
            offset, length = value >> 32, value & 0xffffffff
            require(length >= 2 and offset+length <= nhits, 'occurrence bounds')
            ranges.append((offset, length))
            hits = struct.unpack_from('={}Q'.format(length), data, start+4+8*offset)
            require(list(hits) == sorted(hits), 'hit order')
        require(key >> 1 not in logical, 'duplicate lookup key')
        logical[key >> 1] = hits
    cursor = 0
    for offset, length in sorted(ranges):
        require(offset == cursor, 'overlap or missing occurrence')
        cursor += length
    require(cursor == nhits and len(logical) == count, 'incomplete index')
    return (k, w, logical), data


def compare_index(paths, logs, expected):
    decoded = [decode_index(p) for p in paths]
    logical, masked = decoded[0]
    k, w, entries = logical
    selected = sum(map(len, entries.values()))
    require((k, w) == expected, 'index parameters')
    for other, image in decoded[1:]:
        require(logical == other, 'logical index mismatch')
        require(image == masked, 'binary difference outside inactive buckets')
    for log in logs:
        require(f'Collected {selected} minimizers.' in log and
                f'Lookup table size: {len(entries)},' in log, 'index log mismatch')
    hashes = [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]
    # If both original builds were byte-stable, demand byte identity.
    if hashes[0] == hashes[1]:
        require(len(set(hashes)) == 1, 'deterministic index changed')
    print(paths[0].name, 'bytes', len(masked), 'selected', selected,
          'distinct', len(entries), 'byte-identical', len(set(hashes)) == 1)


def check_truth(data, fmt, paired, truth):
    seen = set()
    for row in data.decode().splitlines():
        if row.startswith('@'):
            continue
        t = row.split('\t')
        name = t[0]
        strand, start, end = truth[name]
        require(name not in seen, ('duplicate', name))
        seen.add(name)
        if fmt == 'PAF':
            require(len(t) == 12 and t[5] == 'chrA' and t[4] == strand and
                    list(map(int, t[7:9])) == [start, end] and
                    list(map(int, t[1:4])) == [end-start, 0, end-start], row)
        else:
            flag = int(t[1])
            span = sum(int(n) for n, op in re.findall(r'(\d+)([MIDNSHP=X])', t[5])
                       if op in 'MDN=X')
            require(t[2] == 'chrA' and int(t[3])-1 == start and start+span == end
                    and bool(flag & 16) == (strand == '-'), row)
            if paired:
                first = name.endswith('/1')
                mate = truth[name[:-1] + ('2' if first else '1')]
                require(bool(flag & 64) == first and bool(flag & 128) != first
                        and t[6] == '=' and int(t[7])-1 == mate[1]
                        and int(t[8]) == (360 if strand == '+' else -360), row)
    require(seen == {n for n in truth if paired or n.endswith('/1')},
            ('unexpected read set', seen))


def compare(args):
    out = args.out.resolve()
    out.mkdir(parents=True)
    truth = fixtures(out)
    roots = [args.original.resolve(), args.candidate.resolve()]
    work = [out / 'original', out / 'candidate']
    exes = [root / 'chromap' for root in roots]
    for root, d in zip(roots, work):
        d.mkdir()
        build_helpers(root, d)
    seeds = [seed_test(d) for d in work]
    for i, (original, candidate) in enumerate(zip(*seeds)):
        require(original == candidate, ('seed case', i, original, candidate))
    print('Ordered seed cases:', len(seeds[0]))
    for name, flags, fail in [('help', ['-h'], False), ('version', ['-v'], False),
                              ('missing', ['-i'], True),
                              ('preset', ['--preset', 'invalid'], True),
                              ('single_pairs', ['--pairs', '-r', out/'ref.fa',
                               '-1', out/'r1.fq', '-x', 'unused', '-o', 'unused'], True)]:
        a, b = [run(d, name, [exe]+flags, fail=fail) for exe, d in zip(exes, work)]
        require(a == b, ('CLI difference', name))

    for label, ref, flags, dims in [
            ('example', roots[0]/'test/ref.fa', [], (17, 7)),
            ('small', out/'ref.fa', ['-k', '7', '-w', '3'], (7, 3)),
            ('main', out/'ref.fa', [], (17, 7))]:
        paths = [work[0]/(label+'.index'), work[0]/(label+'.repeat.index'),
                 work[1]/(label+'.index')]
        logs = []
        for path, exe in zip(paths, [exes[0], exes[0], exes[1]]):
            logs.append(run(path.parent, path.name, [exe, '-i', '-r', ref, '-o',
                                                      path]+flags)[1].decode())
        compare_index(paths, logs, dims)
        outputs = []
        for i, j in itertools.product(range(2), repeat=2):
            index = paths[2*j]
            if label == 'example':
                target = work[i]/f'example{j}.bed'
                run(work[i], target.name, [exes[i], '-x', index, '-r', ref, '-1',
                    roots[0]/'test/read1.fq', '-2', roots[0]/'test/read2.fq',
                    '-o', target])
                outputs.append(target.read_bytes())
            else:
                outputs.append(run(work[i], label+str(j), [work[i]/'check_index',
                                   ref, index, out/'probes.fq'])[0])
        require(outputs[0] and len(set(outputs)) == 1, ('cross-load', label))
    print('All four writer/reader combinations passed on each index fixture.')

    cases = [(fmt, paired, ['--'+fmt]) for fmt in ('BED', 'TagAlign', 'PAF', 'SAM')
             for paired in (False, True)]
    # Low-memory BED reserves 10 GiB even on a tiny fixture. Use the smaller
    # PAF/SAM spill paths to test the presets in a small allocation.
    cases += [('pairs', True, ['--pairs']),
              ('atac', True, ['--preset', 'atac', '--SAM', '-b', out/'bc.fq',
                              '--barcode-whitelist', out/'whitelist.txt']),
              ('chip', True, ['--preset', 'chip', '--PAF']),
              ('hic', True, ['--preset', 'hic']),
              ('hic_sam', True, ['--preset', 'hic', '--SAM'])]
    total = 0
    for threads in args.threads.split(','):
        for fmt, paired, flags in cases:
            name = '{}_{}_{}'.format(fmt, 'pe' if paired else 'se', threads)
            results = []
            for i, j in [(0, 0), (1, 1), (0, 1), (1, 0)]:
                d = work[i]
                dest = d / (name + str(j))
                cmd = [exes[i], '-r', out/'ref.fa', '-x', work[j]/'main.index',
                       '-1', out/'r1.fq', '-t', threads, '-q', '0', '-o', dest]
                if paired:
                    cmd += ['-2', out/'r2.fq']
                summary = dest.with_suffix('.csv')
                if fmt == 'atac':
                    cmd += ['--summary', summary]
                _, log, _ = run(d, dest.name, cmd+flags)
                data = dest.read_bytes()
                require(any(line and line[:1] not in (b'#', b'@')
                            for line in data.splitlines()), ('empty output', dest))
                if fmt in ('PAF', 'SAM'):
                    check_truth(data, fmt, paired, truth)
                counts = [row for row in log.splitlines() if row.startswith(b'Number of ')]
                results.append((data, counts, summary.read_bytes() if fmt == 'atac' else b''))
                total += 1
            require(all(x == results[0] for x in results), ('record difference', name))
            print('PASS', name)
    print('Exact mapping comparisons:', total, 'runs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('original', 'candidate', 'out'):
        parser.add_argument('--'+flag, type=Path, required=True)
    parser.add_argument('--threads', default='1,2')
    compare(parser.parse_args())
