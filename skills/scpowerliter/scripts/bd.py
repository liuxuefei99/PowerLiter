#!/usr/bin/env python3
"""Run one confirmed single-library BD Rhapsody 4.0 WTA sample on Linux."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

from bd_finalize import finalize
from bd_reference import TRANSFORM, bundled_star, require_linux, source_stat


def absolute(value, field):
    if not isinstance(value, str) or not Path(value).is_absolute():
        raise ValueError(f'{field} requires an absolute Linux path')
    return Path(value)


def nonempty(path):
    if not path.is_file() or not path.stat().st_size or not os.access(path, os.R_OK):
        raise FileNotFoundError(f'Missing, empty or unreadable file: {path}')
    return path


def positive(value, name):
    if type(value) is not int or value < 1:
        raise ValueError(f'{name} must be a positive integer')
    return value


def input_files(sample):
    """Preserve names and R1/R2 order. CWL stages inputs by basename."""
    if sample.get('platform') != 'bd' or str(sample.get('assay', 'WTA')).upper() != 'WTA':
        raise ValueError('Expected platform bd and a single WTA library')
    if any(sample.get(k) for k in ('adt', 'adt_pairs', 'sample_tags', 'abseq', 'atac', 'vdj', 'multiplex')):
        raise ValueError('Multiplexed or additional assays need a separate BD configuration')
    pairs = sample['pairs']
    if not isinstance(pairs, list) or not pairs:
        raise ValueError('Supply at least one [R1, R2] pair from the same WTA library')
    files, seen, names = [], set(), set()
    for pair in pairs:
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError('Expected a list of [R1, R2] pairs')
        for item in pair:
            path = nonempty(absolute(item, 'FASTQ'))
            if not re.fullmatch(r'[A-Za-z0-9_-]+\.(?:fastq|fq)\.gz', path.name):
                raise ValueError(f'Use a BD-compatible .fastq.gz or .fq.gz name: {path.name}')
            stat = path.stat()
            identity = (stat.st_dev, stat.st_ino)
            if identity in seen or path.name in names:
                raise ValueError('Duplicate FASTQ or duplicate CWL basename in this library')
            seen.add(identity)
            names.add(path.name)
            files.append({'class': 'File', 'location': str(path)})
    return files


def check_reference(refs):
    source = absolute(refs['transcriptome'], 'references.transcriptome').resolve(strict=True)
    bd = absolute(refs['bd_ref'], 'references.bd_ref').resolve(strict=True)
    archive = nonempty(bd / 'BD_GRCh38-2020-A.tar.gz')
    names = nonempty(bd / 'reference.chrnames.txt')
    features = nonempty(bd / 'features.tsv.gz')
    info = json.loads(nonempty(bd / 'reference_provenance.json').read_text(encoding='utf-8'))
    if (info['state'] != 'COMPLETED' or info['features'] != 36601
            or info['source_reference'] != str(source)
            or info['archive_bytes'] != archive.stat().st_size
            or info['reference_archive'] != str(archive)
            or info['annotation_transform'] != TRANSFORM
            or info['additional_gene_filtering'] is not False):
        raise ValueError('BD reference mismatch. Check the 2020-A archive and features in references/bd.md')
    for relpath in ('genes/genes.gtf', 'fasta/genome.fa'):
        path = nonempty(source / relpath)
        if info['source_files'].get(str(path)) != source_stat(path):
            raise ValueError(f'Transcriptome changed since the BD reference was built: {path}')
    if names.read_text().splitlines() != (source / 'star/chrName.txt').read_text().splitlines():
        raise ValueError('Contig order differs from the transcriptome')
    from checks import check_template, refgenes
    check_template(features, refgenes(source))
    print('STAR used to build BD index:', info.get('star_version', 'unknown'), flush=True)
    return archive, names, features


def vendor_env(root):
    """Rhapsody preserves the parent environment. Keep the Numbat R library out of CWL."""
    env = os.environ.copy()
    for key in ('R_HOME', 'R_LIBS', 'R_LIBS_SITE', 'R_PROFILE', 'R_ENVIRON'):
        env.pop(key, None)
    env.update(R_LIBS_USER=str(root / 'Program' / '.disabled-bd-user-library'),
               R_PROFILE_USER=os.devnull, R_ENVIRON_USER=os.devnull, PYTHONNOUSERSITE='1')
    return env


def run(config, sample_id, preflight):
    require_linux()
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', sample_id):
        raise ValueError('Invalid sample ID')
    matches = [s for s in config['samples'] if s['id'] == sample_id]
    if len(matches) != 1:
        raise ValueError('Expected exactly one matching sample')
    sample = matches[0]
    threads = positive(config['threads'], 'threads')
    pairs = positive(sample['read_pairs'], 'sample.read_pairs')
    root = absolute(config['root'], 'root').resolve(strict=True)
    if root == Path('/') or not root.is_dir():
        raise ValueError('Choose a project directory on a data disk')
    work = root / 'Program' / 'work' / sample_id / 'bd'
    result = root / 'out' / sample_id
    for path in (work, result):
        if not path.resolve().is_relative_to(root) or path.resolve().is_relative_to('/home'):
            raise ValueError('Use project data disks outside /home')
        if path.exists() or path.is_symlink():
            raise FileExistsError(f'Inspect existing output before proceeding: {path}')
    reads = input_files(sample)
    tools = config['tools']
    launcher = nonempty(absolute(tools['rhapsody'], 'tools.rhapsody')).resolve(strict=True)
    samtools = shutil.which('samtools')
    if not samtools or not Path(samtools).is_absolute():
        raise ValueError('Install samtools on PATH')
    import pysam
    _, _, version = bundled_star(launcher)
    archive, names, features = check_reference(config['references'])
    job = {
        'Reads': reads,
        'Reference_Archive': {'class': 'File', 'location': str(archive)},
        'Generate_Bam': True,
        'Exclude_Intronic_Reads': False,
        'Multiple_Alignment_Handling': 'Discard',
        'Maximum_Threads': threads,
    }
    command = [str(launcher), 'pipeline']
    env = vendor_env(root)
    subprocess.run([*command, '--help'], stdout=subprocess.DEVNULL, check=True, cwd=root, env=env)
    print(json.dumps({
        'sample': sample_id, 'paired_filesets': len(reads) // 2,
        'expected_read_pairs': pairs, 'STAR': version, 'pysam': pysam.__version__,
        'samtools': subprocess.check_output([samtools, '--version'], text=True).splitlines()[0],
        'rhapsody_launcher': str(launcher), 'preflight_only': preflight,
    }), flush=True)
    if preflight:
        return

    work.mkdir(parents=True, exist_ok=False)
    tmp = work / 'tmp'
    tmp.mkdir()
    native = work / 'native'
    job_file = work / 'inputs.json'
    job_file.write_text(json.dumps(job, indent=2) + '\n', encoding='utf-8')
    env.update(TMPDIR=str(tmp), TEMP=str(tmp), TMP=str(tmp))
    base = [*command, '--no-parallel', '--tmpdir-prefix', str(tmp / 'step.'),
            '--tmp-outdir-prefix', str(tmp / 'out.')]
    subprocess.run([*base, '--validate', job_file], check=True, cwd=work, env=env)
    subprocess.run([*base, '--outdir', native, job_file], check=True, cwd=work, env=env)
    summary = finalize(native, result, features, samtools, reference_chrnames=names,
                       threads=min(4, max(1, threads // 2)), expected_read_pairs=pairs)
    print(json.dumps({'sample': sample_id, 'result': str(result),
                      'filtered': summary['matrix']['filtered']['counts']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--preflight', action='store_true', help='Check setup only. No quantification or sample output')
    args = parser.parse_args()
    try:
        run(json.loads(absolute(args.config, '--config').read_text(encoding='utf-8-sig')),
            args.sample, args.preflight)
    except (OSError, ValueError, TypeError, KeyError, ImportError, RuntimeError,
            subprocess.CalledProcessError, zipfile.BadZipFile, EOFError) as exc:
        parser.exit(1, f'BD WTA failed: {exc}\n')
