#!/usr/bin/env python3
"""Run a reproducible small-reference all-mapper validation matrix."""
import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from brute_force_mapping import fasta_records, fastq_records, unique_records, BASES
from compare_alignments import compare, oracle_hits, tsv_rows

SUMMARY_FIELDS = (
    'mapper', 'version', 'length', 'k', 'ws', 'filter', 'percent_identity',
    'max_hits', 'status', 'reason', 'returncode', 'mapping_seconds',
    'n_reads', 'expected_hits', 'observed_hits', 'matched_hits',
    'missing_hits', 'extra_hits', 'invalid_records', 'duplicate_hits',
    'discordant_reads', 'all_hits_status_disagreements',
    'best_hit_status_disagreements', 'run_dir',
)


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save_json(path, obj):
    with path.open('x') as f:
        json.dump(obj, f, indent=2)
        f.write('\n')


def run_command(cmd, cwd, name, timeout):
    """Keep exact argv, stdout/stderr, wall time and exit status."""
    cmd = [str(x) for x in cmd]
    save_json(cwd / (name + '.command.json'), cmd)
    start = time.monotonic()
    rc = None
    error = ''
    with (cwd / (name + '.stdout.log')).open('xb') as stdout, (cwd / (name + '.stderr.log')).open('xb') as stderr:
        try:
            rc = subprocess.run(cmd, cwd=cwd, stdout=stdout, stderr=stderr,
                                timeout=timeout, check=False).returncode
        except (OSError, subprocess.TimeoutExpired) as exc:
            error = str(exc)
    result = {'returncode': rc, 'seconds': round(time.monotonic() - start, 3), 'error': error}
    save_json(cwd / (name + '.execution.json'), result)
    return result


def supported_mrsfast(length, k, ws):
    return length >= (k + 1) * ws


def percent_identity(length, k):
    """For k>0, avoid the floating-point boundary at exactly k mismatches."""
    if not 0 <= k <= 3 or length < 12:
        raise ValueError('Expected length >=12 and k in 0..3')
    return '100' if k == 0 else format(100 * (1 - (k + 0.5) / length), '.12f')


def safe_max_hits(reference):
    """Strict upper bound for oriented full-length loci of any one read."""
    return 2 * sum(map(len, reference.values())) + 1


def command_for(mapper, exe, reference, reads, length, k, threads, ref_records, ws, filter_name, output_format='sam'):
    if mapper == 'mrsfast':
        return [exe, '--search', reference, '--seq', reads, '-e', str(k),
                '--threads', str(threads), '-o', 'alignments.sam', '-u', 'unmapped.fastq']
    return [exe, '--version-check', '0', '--percent-identity', percent_identity(length, k),
            '--recognition-rate', '100', '--no-gaps', '--dont-shrink-alignments',
            '--max-hits', str(safe_max_hits(ref_records)), '--thread-count', str(threads),
            '--filter', filter_name, '--repeat-length', str(max(map(len, ref_records.values())) + 1),
            '--overabundance-cut', '1', '--position-format', '0', '--read-naming', '0', '--genome-naming', '0',
            '-o', 'alignments.' + output_format, reference, reads]


def read_version(out):
    return ' '.join((out / 'version.stdout.log').read_text(errors='replace').splitlines()
                    + (out / 'version.stderr.log').read_text(errors='replace').splitlines()).strip()


def valid_version_probe(mapper, returncode, version):
    # Upstream mrsFAST: --version prints the version and returns 0 from
    # parseCommandLine(); main interprets that return value as exit status 1.
    # Accept only a recognized version string with this specific exit code.
    if mapper == 'mrsfast':
        return returncode in (0, 1) and bool(
            re.fullmatch(r'Version: \d+\.\d+\.\d+\s+Build Date: .+', version))
    return returncode == 0 and bool(version)


def validate_fixture(fixture, lengths, ks, allow_reference_n=False, allow_read_n=False):
    reference = fixture / 'input/reference.fa'
    ref_records = unique_records(fasta_records(reference), 'reference')
    allowed = BASES | {'N'} if allow_reference_n else BASES
    if any(not set(s) <= allowed for s in ref_records.values()):
        raise ValueError('Reference requires ACGT; use --allow-reference-n for a separate N-policy test')
    hashes = {str(reference): sha256(reference)}
    counts = {}
    for length in lengths:
        reads_path = fixture / 'input' / f'reads_{length}.fastq'
        reads = unique_records(fastq_records(reads_path), 'reads')
        if any(len(s) != length or not set(s) <= (BASES | {'N'} if allow_read_n else BASES) for s in reads.values()):
            raise ValueError(f'Invalid length or base in {reads_path}')
        oracle_dir = fixture / 'oracle' / f'L{length}'
        for path in (reads_path, oracle_dir/'hits.tsv', oracle_dir/'status.tsv'):
            hashes[str(path)] = sha256(path)
        for k in ks:
            counts[length, k] = (len(reads), len(oracle_hits(oracle_dir, reads, k)))
    return reference, ref_records, hashes, counts


def execute_matrix(mapper, a):
    fixture = a.fixture.resolve()
    out = a.out_dir.resolve()
    exe = a.exe.resolve()
    if not exe.is_file():
        raise ValueError(f'Executable not found: {exe}')
    if mapper != 'razers3' and a.output_format != 'sam':
        raise ValueError('Native .razers output is only supported by RazerS 3')
    lengths, ks = sorted(set(a.lengths)), sorted(set(a.mismatches))
    if any(not 12 <= l <= 27 for l in lengths) or any(k not in (0, 1, 2, 3) for k in ks):
        raise ValueError('Supported matrix: lengths 12..27, k=0,1,2,3')
    if a.threads < 1 or a.timeout <= 0:
        raise ValueError('Threads and timeout must be positive')
    reference, refs, hashes, counts = validate_fixture(fixture, lengths, ks, a.allow_reference_n, a.allow_read_n)
    out.mkdir(parents=True, exist_ok=False)
    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=Path(__file__).resolve().parent,
                            capture_output=True, text=True, check=False)
    save_json(out/'manifest.json', {
        'mapper': mapper, 'executable': str(exe), 'executable_sha256': sha256(exe),
        'fixture': str(fixture), 'input_sha256': hashes, 'lengths': lengths, 'ks': ks,
        'threads': a.threads, 'timeout_seconds': a.timeout,
        'allow_reference_n': a.allow_reference_n,
        'reference_n_policy': 'mismatch',
        'allow_read_n': a.allow_read_n,
        'read_n_policy': 'mismatch_including_N_N',
        'output_format': a.output_format,
        'ws': a.ws if mapper == 'mrsfast' else None,
        'filter': a.filter if mapper == 'razers3' else None,
        'git_commit': commit.stdout.strip() if commit.returncode == 0 else None,
        'started_utc': datetime.now(timezone.utc).isoformat(),
    })
    version_result = run_command([exe, '--version'], out, 'version', a.timeout)
    version = read_version(out)
    if not valid_version_probe(mapper, version_result['returncode'], version):
        raise RuntimeError('Could not obtain mapper version; see version logs')
    # Capture help but do not require a zero exit status: some programs exit nonzero.
    run_command([exe, '--help'], out, 'help', a.timeout)

    index_error = ''
    if mapper == 'mrsfast':
        index_dir = out / 'index'
        index_dir.mkdir()
        index_ref = index_dir / 'reference.fa'
        shutil.copyfile(reference, index_ref)
        idx = run_command([exe, '--index', index_ref.name, '--ws', str(a.ws)],
                          index_dir, 'index', a.timeout)
        idx_file = index_dir / 'reference.fa.index'
        if idx['returncode'] != 0 or not idx_file.is_file() or idx_file.stat().st_size == 0:
            index_error = 'Index creation failed or index file absent; inspect index logs'
        mapping_ref = index_ref
    else:
        mapping_ref = reference

    statuses = Counter()
    with (out/'validation_summary.tsv').open('x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=SUMMARY_FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        f.flush()
        for length in lengths:
            for k in ks:
                run_dir = out / f'L{length}_k{k}'
                run_dir.mkdir()
                n_reads, expected_hits = counts[length, k]
                row = {'mapper': mapper, 'version': version, 'length': length, 'k': k,
                       'n_reads': n_reads, 'expected_hits': expected_hits, 'run_dir': str(run_dir),
                       'ws': a.ws if mapper == 'mrsfast' else '',
                       'filter': a.filter if mapper == 'razers3' else '',
                       'percent_identity': percent_identity(length, k) if mapper == 'razers3' else '',
                       'max_hits': safe_max_hits(refs) if mapper == 'razers3' else ''}
                if mapper == 'mrsfast' and not supported_mrsfast(length, k, a.ws):
                    row.update(status='UNSUPPORTED', reason=f'L < (k+1)*ws; maximum k={length//a.ws-1}')
                elif index_error:
                    row.update(status='ERROR', reason=index_error)
                else:
                    reads = fixture / 'input' / f'reads_{length}.fastq'
                    command = command_for(mapper, exe, mapping_ref, reads, length, k,
                                          a.threads, refs, a.ws, a.filter, a.output_format)
                    result = run_command(command, run_dir, 'mapping', a.timeout)
                    row.update(returncode=result['returncode'], mapping_seconds=result['seconds'])
                    sam = run_dir / ('alignments.' + a.output_format)
                    if result['returncode'] != 0:
                        row.update(status='ERROR', reason=result['error'] or 'Nonzero mapper exit status')
                    elif not sam.is_file():
                        row.update(status='ERROR', reason='Alignment output absent')
                    else:
                        try:
                            compare(reference, reads, fixture/'oracle'/f'L{length}', sam, k,
                                    run_dir/'comparison')
                            metrics = next(tsv_rows(run_dir/'comparison'/'summary.tsv'))
                            row.update({key: value for key, value in metrics.items() if key in SUMMARY_FIELDS})
                            row['reason'] = '' if row['status'] == 'PASS' else 'Disagreement with oracle'
                        except (ValueError, OSError, KeyError, StopIteration) as exc:
                            row.update(status='ERROR', reason=f'Comparator error: {exc}')
                save_json(run_dir/'result.json', row)
                writer.writerow(row)
                f.flush()
                statuses[row['status']] += 1
                print(f'{mapper}: L={length}, k={k}: {row["status"]}', flush=True)
    print(dict(statuses), flush=True)
    return 1 if statuses['ERROR'] or statuses['FAIL'] else 0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mapper', choices=['mrsfast', 'razers3'])
    p.add_argument('--fixture', required=True, type=Path)
    p.add_argument('--out-dir', required=True, type=Path, help='New directory; never overwrite an experiment')
    p.add_argument('--exe', type=Path, help='Mapper binary; default: ~/tools/<mapper>/bin/<mapper>')
    p.add_argument('--lengths', type=int, nargs='+', default=list(range(12, 28)))
    p.add_argument('--mismatches', type=int, nargs='+', default=[0, 1, 2])
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--timeout', type=float, default=300, help='Seconds per subprocess')
    p.add_argument('--allow-reference-n', action='store_true', help='Permit ACGTN reference; N counts as a mismatch')
    p.add_argument('--allow-read-n', action='store_true', help='Permit ACGTN reads; N counts as a mismatch including N-N')
    p.add_argument('--output-format', choices=['sam', 'razers'], default='sam')
    p.add_argument('--ws', type=int, choices=range(8, 15), default=8)
    p.add_argument('--filter', choices=['pigeonhole', 'swift'], default='pigeonhole')
    a = p.parse_args()
    if a.exe is None:
        a.exe = Path.home() / 'tools' / a.mapper / 'bin' / a.mapper
    return execute_matrix(a.mapper, a)


if __name__ == '__main__':
    raise SystemExit(main())
