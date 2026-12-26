#!/usr/bin/env python3
"""Run manifest-gated treatment signals and replicate-aware differential analysis."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')


def identifier(manifest, key):
    identity = {name: value for name, value in manifest.items() if name != key}
    return hashlib.sha256(json.dumps(identity, sort_keys=True, separators=(',', ':')).encode()).hexdigest()[:20]


def artifact(path, published_path=None, allow_empty=False):
    path = Path(path)
    if not path.is_file() or (path.stat().st_size == 0 and not allow_empty):
        raise ValueError(f'Missing or empty output: {path}')
    return {'path': str(published_path or path.resolve()), 'sha256': sha256(path)}


def checked_file(record, input_map):
    path = Path(input_map.get(record['path'], record['path']))
    if not path.is_file() or sha256(path) != record['sha256']:
        raise ValueError(f'Missing or changed artifact: {record["path"]}')
    return path


def group_samples(samples, minimum=2):
    groups = defaultdict(list)
    seen = set()
    units = set()
    for sample in sorted(samples, key=lambda item: item['sample_id']):
        sample_id = sample['sample_id']
        treatment = str(sample.get('treatment', '')).strip()
        replicate = str(sample.get('replicate', '')).strip()
        if not treatment or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', treatment):
            raise ValueError(f'{sample_id}: treatment must be a nonempty filename-safe label')
        if not replicate or sample_id in seen:
            raise ValueError(f'{sample_id}: replicate is required and sample IDs must be unique')
        unit = (treatment, str(sample.get('clone', '')).strip(), replicate)
        if unit in units:
            raise ValueError(f'Duplicate biological replicate {unit}; merge technical lanes under one sample_id')
        units.add(unit)
        seen.add(sample_id)
        groups[treatment].append(sample)
    if minimum < 1 or len(groups) < 2:
        raise ValueError('At least two treatment groups and a positive minimum replicate support are required')
    for treatment, members in groups.items():
        if len(members) < minimum:
            raise ValueError(f'{treatment}: {len(members)} replicates cannot meet minimum support {minimum}')
    return dict(sorted(groups.items()))


def read_bed(path, lengths):
    regions = []
    with Path(path).open() as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(('#', 'track ', 'browser ')):
                continue
            fields = line.split()
            if len(fields) < 3:
                raise ValueError(f'{path}:{line_number}: fewer than three BED columns')
            contig, start, end = fields[0], int(fields[1]), int(fields[2])
            if contig not in lengths or start < 0 or end <= start or end > lengths[contig]:
                raise ValueError(f'{path}:{line_number}: invalid coordinates or reference contig')
            regions.append((contig, start, end))
    return regions


def merge_regions(regions):
    merged = []
    for contig, start, end in sorted(regions):
        if merged and merged[-1][0] == contig and start <= merged[-1][2]:
            merged[-1] = (contig, merged[-1][1], max(end, merged[-1][2]))
        else:
            merged.append((contig, start, end))
    return merged


def reproducible_regions(replicate_regions, minimum):
    events = defaultdict(lambda: defaultdict(Counter))
    for replicate, regions in enumerate(replicate_regions):
        for contig, start, end in merge_regions(regions):
            events[contig][start][replicate] += 1
            events[contig][end][replicate] -= 1
    retained = []
    support = []
    for contig in sorted(events):
        active = Counter()
        previous = None
        for position, changes in sorted(events[contig].items()):
            count = sum(value > 0 for value in active.values())
            if previous is not None and position > previous and count:
                support.append((contig, previous, position, count))
                if count >= minimum:
                    retained.append((contig, previous, position))
            active.update(changes)
            previous = position
    return merge_regions(retained), support


def write_bed(path, regions, named=False):
    with Path(path).open('w') as handle:
        for index, region in enumerate(regions, 1):
            values = list(region) + ([f'peak_{index:07d}'] if named else [])
            handle.write('\t'.join(map(str, values)) + '\n')


def run(command, log):
    command = list(map(str, command))
    with Path(log).open('a') as handle:
        handle.write(json.dumps(command) + '\n')
        handle.flush()
        subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT)


def validate_bam(path, lengths, index_path=None):
    import pysam

    with pysam.AlignmentFile(str(path), 'rb', index_filename=str(index_path) if index_path else None) as handle:
        handle.check_index()
        if handle.header.to_dict().get('HD', {}).get('SO') != 'coordinate':
            raise ValueError(f'BAM is not coordinate sorted: {path}')
        if dict(zip(handle.references, handle.lengths)) != lengths:
            raise ValueError(f'BAM reference sequences or lengths disagree with the approved reference: {path}')


def load_phase1(path, approval_path, input_map):
    from validate_qc_approval import validate_approval

    validate_approval(approval_path, path)
    manifest = json.loads(Path(path).read_text())
    if not manifest.get('artifacts') or not manifest.get('reference', {}).get('contig_lengths'):
        raise ValueError('Phase 1 manifest has no artifact inventory; rerun Phase 1 with this pipeline and review its new approval template')
    samples = []
    by_id = {sample['sample_id']: sample for sample in manifest['artifacts']}
    if len(by_id) != len(manifest['sample_metadata']):
        raise ValueError('Phase 1 artifact inventory does not match its sample metadata')
    for meta in manifest['sample_metadata']:
        sample = dict(meta, **by_id[meta['sample_id']])
        for record in [sample['bam'], sample['bai'], *sample['peaks'].values()]:
            checked_file(record, input_map)
        samples.append(sample)
    return manifest, samples


def motif_record(path, source, species, version):
    return {**artifact(path, source), 'species': species, 'version': version or None}


def phase2(args):
    input_map = json.loads(args.input_map.read_text())
    phase1, samples = load_phase1(args.manifest, args.approval, input_map)
    groups = group_samples(samples, args.minimum_support)
    lengths = phase1['reference']['contig_lengths']
    if sha256(args.reference) != phase1['reference']['reference_sha256']:
        raise ValueError('Reference FASTA differs from the approved Phase 1 assembly')
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    peak_dir = output / 'peaks'
    bam_dir = output / 'merged_bam'
    peak_dir.mkdir(exist_ok=True)
    bam_dir.mkdir(exist_ok=True)
    log = output / 'commands.log'
    selected_samples = []
    group_records = []
    all_regions = []
    for treatment, members in groups.items():
        replicate_peaks = []
        for sample in members:
            if args.peak_set not in sample['peaks']:
                raise ValueError(f'{sample["sample_id"]}: approved {args.peak_set} narrowPeak set is unavailable')
            bam = checked_file(sample['bam'], input_map)
            validate_bam(bam, lengths, checked_file(sample['bai'], input_map))
            peak = checked_file(sample['peaks'][args.peak_set], input_map)
            replicate_peaks.append(read_bed(peak, lengths))
            selected_samples.append({**sample, 'selected_peaks': sample['peaks'][args.peak_set]})
        regions, support = reproducible_regions(replicate_peaks, args.minimum_support)
        if not regions:
            raise ValueError(f'{treatment}: no peaks meet replicate support {args.minimum_support}')
        reproducible = peak_dir / f'{treatment}_reproducible.bed'
        write_bed(reproducible, regions)
        support_path = peak_dir / f'{treatment}_replicate_support.bedgraph'
        write_bed(support_path, support)
        all_regions.extend(regions)
        group_records.append({'treatment': treatment, 'samples': [member['sample_id'] for member in members],
                              'replicate_count': len(members), 'reproducible': reproducible})
    consensus = peak_dir / 'consensus_peaks.bed'
    write_bed(consensus, merge_regions(all_regions), named=True)
    for record in group_records:
        treatment = record['treatment']
        members = groups[treatment]
        merged = bam_dir / f'{treatment}.merged.bam'
        unsorted = bam_dir / f'{treatment}.unsorted.bam'
        run(['samtools', 'merge', '-@', args.cores, '-o', unsorted,
             *[checked_file(member['bam'], input_map) for member in members]], log)
        run(['samtools', 'sort', '-@', args.cores, '-m', '1G', '-o', merged, unsorted], log)
        run(['samtools', 'index', '-@', args.cores, merged], log)
        unsorted.unlink()
        validate_bam(merged, lengths)
        signal_dir = output / 'tobias' / treatment
        signal_dir.mkdir(parents=True, exist_ok=True)
        corrected = signal_dir / f'{treatment}_corrected.bw'
        footprints = signal_dir / f'{treatment}_footprints.bw'
        run(['TOBIAS', 'ATACorrect', '--bam', merged, '--genome', args.reference,
             '--peaks', consensus, '--read_shift', phase1['settings']['tn5_shift_plus'],
             -int(phase1['settings']['tn5_shift_minus']), '--drop-chroms',
             phase1['reference']['mitochondrial_contig'], '--outdir', signal_dir,
             '--prefix', treatment, '--cores', args.cores], log)
        run(['TOBIAS', 'ScoreBigwig', '--signal', corrected, '--regions', consensus,
             '--output', footprints, '--cores', args.cores], log)
        record.update({'reproducible': artifact(record['reproducible'], args.published / record['reproducible'].relative_to(output)),
                       'bam': artifact(merged, args.published / merged.relative_to(output)),
                       'bai': artifact(str(merged) + '.bai', args.published / (str(merged.relative_to(output)) + '.bai')),
                       'corrected': artifact(corrected, args.published / corrected.relative_to(output)),
                       'footprints': artifact(footprints, args.published / footprints.relative_to(output))})
    versions = output / 'software_versions.txt'
    with versions.open('w') as handle:
        for command in (['TOBIAS', '--version'], ['samtools', '--version']):
            subprocess.run(command, check=True, stdout=handle, stderr=handle)
    manifest = {'schema_version': 1, 'pipeline_version': phase1['pipeline_version'],
                'analysis_script_sha256': sha256(__file__), 'phase1_run_id': phase1['phase1_run_id'],
                'phase1_manifest_sha256': sha256(args.manifest),
                'approval': json.loads(args.approval.read_text()), 'reference': phase1['reference'],
                'reference_file': artifact(args.reference, args.reference_source),
                'species_name': phase1['species_name'], 'genome_name': phase1['genome_name'],
                'settings': {'minimum_replicate_support': args.minimum_support, 'peak_set': args.peak_set,
                             'support_method': 'basewise distinct (clone, replicate) support within treatment',
                             'tn5_shift_plus': phase1['settings']['tn5_shift_plus'],
                             'tn5_shift_minus': phase1['settings']['tn5_shift_minus']},
                'samples': selected_samples, 'groups': group_records,
                'consensus': artifact(consensus, args.published / consensus.relative_to(output)),
                'software_versions': artifact(versions, args.published / versions.name),
                'motif_database': motif_record(args.motifs, args.motif_source,
                    args.motif_species or phase1['species_name'], args.motif_version) if args.motifs else None}
    manifest['phase2_run_id'] = identifier(manifest, 'phase2_run_id')
    write_json(output / 'phase2_manifest.json', manifest)


def validate_phase2(manifest, input_map):
    if not manifest.get('phase2_run_id') or identifier(manifest, 'phase2_run_id') != manifest['phase2_run_id']:
        raise ValueError('Phase 2 manifest identity is missing or changed')
    groups = group_samples(manifest['samples'], manifest['settings']['minimum_replicate_support'])
    records = manifest['groups']
    if [group['treatment'] for group in records] != sorted(groups):
        raise ValueError('Phase 2 treatment order does not match its sample metadata')
    lengths = manifest['reference']['contig_lengths']
    for record in [manifest['consensus'], manifest['software_versions'], manifest['reference_file']]:
        checked_file(record, input_map)
    consensus = read_bed(checked_file(manifest['consensus'], input_map), lengths)
    if not consensus or merge_regions(consensus) != consensus:
        raise ValueError('Consensus must contain sorted, nonoverlapping reference-valid regions')
    for record in records:
        expected = [sample['sample_id'] for sample in groups[record['treatment']]]
        if record['samples'] != expected or record['replicate_count'] != len(expected):
            raise ValueError('Phase 2 group membership changed')
        for key in ('reproducible', 'bam', 'bai', 'corrected', 'footprints'):
            checked_file(record[key], input_map)
    for sample in manifest['samples']:
        for key in ('bam', 'bai', 'selected_peaks'):
            checked_file(sample[key], input_map)
    return consensus


def count_fragments(bam, regions):
    import pysam

    indexed = defaultdict(list)
    for index, (contig, start, end) in enumerate(regions):
        indexed[contig].append((start, end, index))
    starts = {contig: [region[0] for region in items] for contig, items in indexed.items()}
    ends = {contig: [region[1] for region in items] for contig, items in indexed.items()}
    counts = [0] * len(regions)
    total = 0
    with pysam.AlignmentFile(str(bam), 'rb') as handle:
        for read in handle.fetch(until_eof=True):
            if (not read.is_read1 or not read.is_proper_pair or read.is_unmapped or read.mate_is_unmapped
                    or read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail
                    or read.reference_id != read.next_reference_id or read.template_length == 0):
                continue
            total += 1
            contig = read.reference_name
            start = min(read.reference_start, read.next_reference_start)
            end = start + abs(read.template_length)
            first = bisect_right(ends.get(contig, []), start)
            last = bisect_right(starts.get(contig, []), end - 1)
            for position in range(first, last):
                counts[indexed[contig][position][2]] += 1
    return counts, total


def bindetect_command(groups, input_map, motifs, reference, consensus, output, cores):
    ordered = sorted(groups, key=lambda group: group['treatment'])
    return ['TOBIAS', 'BINDetect', '--motifs', str(motifs), '--signals',
            *[str(checked_file(group['footprints'], input_map)) for group in ordered],
            '--cond-names', *[group['treatment'] for group in ordered], '--genome', str(reference),
            '--peaks', str(consensus), '--outdir', str(output), '--prefix', 'bindetect', '--cores', str(cores)]


def phase3(args):
    input_map = json.loads(args.input_map.read_text())
    manifest = json.loads(args.manifest.read_text())
    regions = validate_phase2(manifest, input_map)
    motif = motif_record(args.motifs, args.motif_source,
                         args.motif_species or manifest['species_name'], args.motif_version)
    previous_motif = manifest.get('motif_database')
    if previous_motif and any(motif[key] != previous_motif[key] for key in ('sha256', 'species', 'version')):
        raise ValueError('Motif database differs from its Phase 2 provenance')
    treatments = [group['treatment'] for group in manifest['groups']]
    if args.control not in treatments or args.treated not in treatments or args.control == args.treated:
        raise ValueError('Set distinct differential_control and differential_treated to existing treatment labels')
    terms = [term.strip() for term in args.design.split('+')]
    if not terms or terms[-1] != 'treatment' or len(set(terms)) != len(terms) or set(terms) - {'clone', 'batch', 'treatment'}:
        raise ValueError('Design must use unique clone/batch terms followed by treatment, e.g. clone + treatment')
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    differential = output / 'differential_peaks'
    differential.mkdir(exist_ok=True)
    samples = sorted(manifest['samples'], key=lambda sample: sample['sample_id'])
    for sample in samples:
        if any(not str(sample.get(term, '')).strip() for term in terms):
            raise ValueError(f'{sample["sample_id"]}: blank metadata in differential design')
    metadata = differential / 'samples.tsv'
    counts_path = differential / 'peak_counts.tsv'
    sample_counts = []
    with metadata.open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['sample_id', 'clone', 'treatment', 'replicate', 'batch', 'total_fragments'])
        for sample in samples:
            bam = checked_file(sample['bam'], input_map)
            validate_bam(bam, manifest['reference']['contig_lengths'], checked_file(sample['bai'], input_map))
            counts, total = count_fragments(bam, regions)
            if total == 0:
                raise ValueError(f'{sample["sample_id"]}: no retained fragments for differential analysis')
            sample_counts.append(counts)
            writer.writerow([sample.get(key, '') for key in ('sample_id', 'clone', 'treatment', 'replicate', 'batch')] + [total])
    with counts_path.open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['peak_id', *[sample['sample_id'] for sample in samples]])
        for index in range(len(regions)):
            writer.writerow([f'peak_{index + 1:07d}', *[counts[index] for counts in sample_counts]])
    log = output / 'commands.log'
    run(['Rscript', args.deseq_script, counts_path, metadata, differential, args.design,
         args.control, args.treated, args.fdr, args.minimum_count], log)
    motifs = output / 'motifs.jaspar'
    run(['TOBIAS', 'FormatMotifs', '--input', args.motifs, '--output', motifs, '--format', 'jaspar'], log)
    artifact(motifs)
    consensus = checked_file(manifest['consensus'], input_map)
    reference = checked_file(manifest['reference_file'], input_map)
    run(bindetect_command(manifest['groups'], input_map, motifs, reference, consensus,
                         output / 'bindetect', args.cores), log)
    required = [differential / filename for filename in ('differential_peaks.tsv', 'significant_peaks.tsv',
                'normalized_counts.tsv', 'MA.pdf', 'PCA.pdf', 'design_metadata.json', 'sessionInfo.txt')]
    required.append(output / 'bindetect' / 'bindetect_results.txt')
    required.append(output / 'bindetect' / 'bindetect_figures.pdf')
    for path in required:
        artifact(path)
    files = [artifact(path, args.published / path.relative_to(output), allow_empty=True)
             for path in sorted(output.rglob('*')) if path.is_file()]
    result = {'schema_version': 1, 'pipeline_version': manifest['pipeline_version'],
              'analysis_script_sha256': sha256(__file__), 'differential_script_sha256': sha256(args.deseq_script),
              'phase2_run_id': manifest['phase2_run_id'],
              'phase2_manifest_sha256': sha256(args.manifest), 'motif_database': motif,
              'design': args.design, 'contrast': {'control': args.control, 'treated': args.treated},
              'fdr': args.fdr, 'minimum_count': args.minimum_count,
              'counting': 'unshifted paired fragments; each read1 once per overlapping consensus peak',
              'bindetect_condition_order': treatments, 'outputs': files}
    result['phase3_run_id'] = identifier(result, 'phase3_run_id')
    write_json(output / 'phase3_manifest.json', result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=('signals', 'differential'))
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--input-map', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--published', type=Path, required=True)
    parser.add_argument('--cores', type=int, default=1)
    parser.add_argument('--approval', type=Path)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--reference-source')
    parser.add_argument('--minimum-support', type=int, default=2)
    parser.add_argument('--peak-set', choices=('strong', 'weak'), default='strong')
    parser.add_argument('--motifs', type=Path)
    parser.add_argument('--motif-source')
    parser.add_argument('--motif-species', default='')
    parser.add_argument('--motif-version', default='')
    parser.add_argument('--deseq-script', type=Path)
    parser.add_argument('--design', default='treatment')
    parser.add_argument('--control', default='Control')
    parser.add_argument('--treated', default='Treated')
    parser.add_argument('--fdr', type=float, default=0.05)
    parser.add_argument('--minimum-count', type=int, default=10)
    args = parser.parse_args()
    if args.cores < 1 or not 0 < args.fdr < 1 or args.minimum_count < 1:
        parser.error('cores and minimum-count must be positive; fdr must be between 0 and 1')
    if args.phase == 'signals' and not all((args.approval, args.reference, args.reference_source)):
        parser.error('signals requires approval, reference, and reference-source')
    if args.phase == 'differential' and not all((args.motifs, args.motif_source, args.deseq_script)):
        parser.error('differential requires motifs, motif-source, and deseq-script')
    try:
        (phase2 if args.phase == 'signals' else phase3)(args)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        parser.exit(2, f'{exc}\nSee commands.log for external tool diagnostics.\n')


if __name__ == '__main__':
    main()
