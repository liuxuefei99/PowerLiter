#!/usr/bin/env python3
"""Build a BD WTA reference with the aligner shipped in the Linux BD bundle."""
import argparse
import gzip
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys

import bd_export as mex

TRANSFORM = 'gene_name=gene_id only; original names retained in features.tsv.gz'


def require_linux():
    if (sys.platform != 'linux' or 'microsoft' in platform.release().lower()
            or 'WSL_DISTRO_NAME' in os.environ):
        raise OSError('Use a native Linux server for BD data processing')


def bundled_star(launcher):
    launcher = Path(launcher).resolve(strict=True)
    if not launcher.is_file() or not os.access(launcher, os.X_OK):
        raise ValueError(f'Expected an executable rhapsody launcher: {launcher}')
    bundle = launcher.parent
    for subpath in ('rhapsody_internal/bin/STAR', 'external/bin/STAR', 'bin/STAR'):
        star = bundle / subpath
        if star.is_file() and os.access(star, os.X_OK):
            break
    else:
        raise FileNotFoundError(f'Cannot find bundled STAR under {bundle}')
    env = dict(os.environ)
    env['PATH'] = str(star.parent) + os.pathsep + env.get('PATH', '')
    env['LD_LIBRARY_PATH'] = os.pathsep.join(
        str(bundle / name) for name in ('external/lib', 'rhapsody_internal/lib')
    )
    version = subprocess.check_output([star, '--version'], env=env, text=True).strip()
    if not version:
        raise ValueError('Bundled STAR did not report a version')
    return star, env, version


def atomic_json(path, value):
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('w') as handle:
        json.dump(value, handle, indent=2)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(path)


def source_stat(path):
    value = path.stat()
    return {'path': str(path), 'bytes': value.st_size, 'mtime_ns': value.st_mtime_ns}


def prepare(source, target, feature_source):
    fasta = source / 'fasta/genome.fa'
    original = source / 'genes/genes.gtf'
    baseline = {str(p): source_stat(p) for p in [fasta, original, source / 'star/chrName.txt', feature_source]}
    with gzip.open(feature_source, 'rt') if feature_source.suffix == '.gz' else feature_source.open() as handle:
        rows = [line.rstrip('\n').split('\t') for line in handle]
    if len(rows) != 36601 or any(len(row) != 3 or row[2] != 'Gene Expression' for row in rows):
        raise ValueError('The trusted 2020-A feature template must contain 36601 gene-expression rows')
    mex.validate_features([mex.Feature(*row) for row in rows], 36601)
    symbols = {row[0]: row[1] for row in rows}
    target.mkdir(parents=True, exist_ok=False)
    reference = target / 'BD_Rhapsody_Reference_Files'
    reference.mkdir()
    if feature_source.suffix == '.gz':
        shutil.copyfile(feature_source, target / 'features.tsv.gz')
    else:
        with feature_source.open('rb') as incoming, gzip.open(target / 'features.tsv.gz', 'wb') as outgoing:
            shutil.copyfileobj(incoming, outgoing)
    shutil.copyfile(source / 'star/chrName.txt', target / 'reference.chrnames.txt')
    derived = reference / 'GRCh38-2020-A.gene_id_names.gtf'
    pattern_id = re.compile(r'(?<!\S)gene_id "([^"]+)"')
    pattern_name = re.compile(r'(?<!\S)gene_name "([^"]+)"')
    seen = set()
    gene_rows = set()
    counts = {}
    with original.open() as incoming, derived.open('x') as outgoing:
        for line_number, line in enumerate(incoming, 1):
            if line.startswith('#') or not line.strip():
                outgoing.write(line)
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 9:
                raise ValueError(f'Invalid GTF row {line_number}')
            match_id, match_name = pattern_id.search(fields[8]), pattern_name.search(fields[8])
            if not match_id or not match_name:
                raise ValueError(f'Missing gene identity at row {line_number}')
            gene_id, gene_name = match_id[1], match_name[1]
            if gene_id not in symbols or symbols[gene_id] != gene_name:
                raise ValueError(f'GTF/template identity mismatch at row {line_number}: {gene_id}')
            seen.add(gene_id)
            if fields[2] == 'gene':
                if gene_id in gene_rows:
                    raise ValueError('Duplicate gene feature: ' + gene_id)
                gene_rows.add(gene_id)
            counts[fields[2]] = counts.get(fields[2], 0) + 1
            # Only the display-name attribute changes. No coordinate, ID, feature,
            # transcript, contig, or biotype filtering is performed.
            fields[8] = pattern_name.sub(lambda _: 'gene_name "' + gene_id + '"', fields[8])
            outgoing.write('\t'.join(fields) + '\n')
    if seen != set(symbols) or gene_rows != set(symbols):
        raise ValueError('The GTF does not preserve the exact 36601-gene target set')
    if any(source_stat(Path(path)) != before for path, before in baseline.items()):
        raise RuntimeError('A source reference file changed during preparation')
    metadata = {'source_reference': str(source), 'source_files': baseline,
                'features': 36601, 'feature_order_source': str(feature_source),
                'feature_table': source_stat(target / 'features.tsv.gz'),
                'annotation_transform': TRANSFORM,
                'contig_names_changed': False, 'coordinates_changed': False,
                'additional_gene_filtering': False, 'feature_rows': counts}
    return metadata, set(symbols)


def build(args):
    require_linux()
    if min(args.threads, args.memory_gib, args.sjdb_overhang) < 1:
        raise ValueError('Threads, memory and sjdb-overhang must be positive')
    if not shutil.which('tar'):
        raise FileNotFoundError('GNU tar is required')
    source = Path(args.source).resolve(strict=True)
    target = Path(args.target).resolve()
    if target == source or source in target.parents or target.is_relative_to('/home'):
        raise ValueError('Choose a new data-disk target outside the original transcriptome and /home')
    star, env, version = bundled_star(args.rhapsody)
    metadata, genes = prepare(source, target, Path(args.target_features).resolve(strict=True))
    ref = target / 'BD_Rhapsody_Reference_Files'
    index = ref / 'star_index'
    index.mkdir()
    command = [
        str(star), '--runMode', 'genomeGenerate', '--runThreadN', str(args.threads),
        '--genomeDir', str(index), '--genomeFastaFiles', str(source / 'fasta/genome.fa'),
        '--sjdbGTFfile', str(ref / 'GRCh38-2020-A.gene_id_names.gtf'),
        '--sjdbOverhang', str(args.sjdb_overhang),
        '--limitGenomeGenerateRAM', str(args.memory_gib * 1024**3),
    ]
    print(f'Building {index} with STAR {version}', flush=True)
    subprocess.run(command, cwd=target, env=env, check=True)
    for name in ('Genome', 'SA', 'SAindex', 'chrName.txt', 'genomeParameters.txt', 'geneInfo.tab'):
        if not (index / name).is_file() or not (index / name).stat().st_size:
            raise FileNotFoundError(f'STAR index missing or incomplete: {name}')
    contigs = (target / 'reference.chrnames.txt').read_text().splitlines()
    if not contigs or contigs != (index / 'chrName.txt').read_text().splitlines():
        raise ValueError('Contig names or order changed during STAR indexing')
    with (index / 'geneInfo.tab').open() as handle:
        count = int(handle.readline())
        ids = [line.split()[0] for line in handle]
    if count != 36601 or len(ids) != count or set(ids) != genes:
        raise ValueError('STAR index gene identities differ from the 2020-A feature set')

    archive = target / 'BD_GRCh38-2020-A.tar.gz'
    temporary = archive.with_suffix('.gz.part')
    pigz = shutil.which('pigz')
    compressor = ['-I', f'pigz -p {min(8, args.threads)}'] if pigz else ['-z']
    subprocess.run(['tar', *compressor, '-cf', temporary, ref.name], cwd=target, check=True)
    subprocess.run(['tar', '-tzf', temporary], stdout=subprocess.DEVNULL, check=True)
    for path, baseline in metadata['source_files'].items():
        if source_stat(Path(path)) != baseline:
            raise ValueError(f'Source changed during reference build: {path}')
    temporary.rename(archive)
    metadata.update(star_version=version, star_command=command, state='COMPLETED',
                    sjdb_overhang=args.sjdb_overhang, contig_count=len(contigs),
                    reference_archive=str(archive), archive_bytes=archive.stat().st_size)
    atomic_json(target / 'reference_provenance.json', metadata)
    print(archive)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, help='10x refdata-gex-GRCh38-2020-A directory')
    parser.add_argument('--target', required=True, help='New directory, also used as references.bd_ref')
    parser.add_argument('--target-features', required=True, help='Validated 36,601-row 10x GEX features.tsv[.gz]')
    parser.add_argument('--rhapsody', required=True, help='Launcher from the BD 4.0 Linux bundle')
    parser.add_argument('--threads', type=int, required=True)
    parser.add_argument('--memory-gib', type=int, required=True)
    parser.add_argument('--sjdb-overhang', type=int, default=100)
    try:
        build(parser.parse_args())
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f'BD reference build failed: {exc}\n')
