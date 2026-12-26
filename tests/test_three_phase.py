import argparse
import ast
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import pysam

REPOSITORY = Path(__file__).parents[1]
sys.path.insert(0, str(REPOSITORY / 'bin'))
import atac_analysis as analysis
import make_phase1_manifest
import validate_qc_approval


def make_bam(path):
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
              'SQ': [{'SN': 'scaffold_1', 'LN': 1000}, {'SN': 'mitochondrion', 'LN': 100}]}
    with pysam.AlignmentFile(str(path), 'wb', header=header) as handle:
        for index, start in enumerate((100, 400)):
            for flag, position, mate, length in ((99, start, start + 80, 100),
                                                  (147, start + 80, start, -100)):
                read = pysam.AlignedSegment(handle.header)
                read.query_name = f'fragment_{index}'
                read.flag = flag
                read.reference_id = 0
                read.reference_start = position
                read.next_reference_id = 0
                read.next_reference_start = mate
                read.template_length = length
                read.mapping_quality = 60
                read.cigarstring = '20M'
                read.query_sequence = 'A' * 20
                handle.write(read)
    pysam.index(str(path))


def fixture(root):
    root.mkdir(parents=True, exist_ok=True)
    reference = root / 'reference.fa'
    reference.write_text('>scaffold_1\n' + 'ACGT' * 250 + '\n>mitochondrion\n' + 'ACGT' * 25 + '\n')
    reference_manifest = root / 'reference_manifest.json'
    analysis.write_json(reference_manifest, {
        'species_name': 'test_species', 'genome_name': 'test_assembly',
        'reference_sha256': analysis.sha256(reference), 'annotation_sha256': 'annotation',
        'bwa_index_files': [], 'mitochondrial_contig': 'mitochondrion',
        'contig_lengths': {'scaffold_1': 1000, 'mitochondrion': 100}})
    artifacts = []
    metadata = []
    for treatment in ('Control', 'Treated'):
        for replicate in range(1, 4):
            sample_id = f'{treatment}_{replicate}'
            bam = root / f'{sample_id}.filtered.bam'
            make_bam(bam)
            peaks = root / sample_id / 'strong.narrowPeak'
            peaks.parent.mkdir()
            peaks.write_text('scaffold_1\t100\t200\nscaffold_1\t400\t500\n')
            artifacts.append({'sample_id': sample_id, 'bam': analysis.artifact(bam),
                              'bai': analysis.artifact(str(bam) + '.bai'),
                              'peaks': {'strong': analysis.artifact(peaks)}})
            metadata.append({'sample_id': sample_id, 'treatment': treatment, 'replicate': str(replicate),
                             'clone': f'clone_{replicate}', 'batch': 'batch_1'})
    sheet = root / 'samples.csv'
    with sheet.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(metadata[0]))
        writer.writeheader()
        writer.writerows(metadata)
    report = root / 'multiqc.html'
    report.write_text('<html>QC</html>')
    versions = root / 'versions.txt'
    versions.write_text('test versions')
    manifest = make_phase1_manifest.make_manifest(sheet, reference_manifest, report, versions,
        {'tn5_shift_plus': 4, 'tn5_shift_minus': 5}, '0.6.0', artifacts)
    manifest_path = root / 'phase1_manifest.json'
    analysis.write_json(manifest_path, manifest)
    approval = root / 'approval.json'
    analysis.write_json(approval, {'phase1_run_id': manifest['phase1_run_id'],
        'phase1_manifest_sha256': analysis.sha256(manifest_path), 'approved': True,
        'reviewer': 'Test reviewer', 'approved_on': '2026-12-22'})
    mapping = root / 'input_map.json'
    mapping.write_text('{}')
    return argparse.Namespace(manifest=manifest_path, approval=approval, input_map=mapping,
        reference=reference, reference_source=str(reference), output=root / 'phase2',
        published=root / 'phase2', minimum_support=2, peak_set='strong', cores=1,
        motifs=None, motif_source=None, motif_species='', motif_version='')


def fake_run(command, log):
    command = list(map(str, command))
    with Path(log).open('a') as handle:
        handle.write(json.dumps(command) + '\n')
    if command[0] == 'samtools':
        getattr(pysam, command[1])(*command[2:])
    elif command[0] == 'TOBIAS':
        operation = command[1]
        if operation == 'ATACorrect':
            directory = Path(command[command.index('--outdir') + 1])
            prefix = command[command.index('--prefix') + 1]
            (directory / f'{prefix}_corrected.bw').write_text('mock bigWig\n')
        elif operation in ('ScoreBigwig', 'FormatMotifs'):
            Path(command[command.index('--output') + 1]).write_text('mock output\n')
        elif operation == 'BINDetect':
            directory = Path(command[command.index('--outdir') + 1])
            directory.mkdir()
            (directory / 'bindetect_results.txt').write_text('mock result\n')
            (directory / 'bindetect_figures.pdf').write_text('mock figure\n')
    elif command[0] == 'Rscript':
        directory = Path(command[4])
        for filename in ('differential_peaks.tsv', 'significant_peaks.tsv', 'normalized_counts.tsv',
                         'MA.pdf', 'PCA.pdf', 'design_metadata.json', 'sessionInfo.txt'):
            (directory / filename).write_text('mock R output\n')


def run_signals(args):
    def version_output(command, **kwargs):
        kwargs['stdout'].write('test tool versions\n')

    with patch.object(analysis, 'run', side_effect=fake_run), patch.object(analysis.subprocess, 'run', side_effect=version_output):
        analysis.phase2(args)


class ReproduciblePeakTests(unittest.TestCase):
    def test_duplicate_rows_in_one_replicate_do_not_inflate_support(self):
        regions, support = analysis.reproducible_regions([
            [('scaffold_1', 0, 20), ('scaffold_1', 5, 30), ('scaffold_1', 5, 30)],
            [('scaffold_1', 15, 40)], [('scaffold_1', 100, 200)]], 2)
        self.assertEqual(regions, [('scaffold_1', 15, 30)])
        self.assertLessEqual(max(region[3] for region in support), 2)

    def test_transitive_overlap_does_not_retain_unsupported_tails(self):
        regions, unused = analysis.reproducible_regions([
            [('contig', 0, 100)], [('contig', 90, 200)], [('contig', 190, 300)]], 2)
        self.assertEqual(regions, [('contig', 90, 100), ('contig', 190, 200)])

    def test_touching_intervals_and_configurable_support(self):
        inputs = [[('contig', 0, 10)], [('contig', 10, 20)]]
        self.assertEqual(analysis.reproducible_regions(inputs, 2)[0], [])
        self.assertEqual(analysis.reproducible_regions(inputs, 1)[0], [('contig', 0, 20)])

    def test_grouping_is_by_treatment_with_clone_replicate_identity(self):
        samples = [{'sample_id': f'{treatment}_{clone}', 'treatment': treatment,
                    'clone': clone, 'replicate': '1'}
                   for treatment in ('Control', 'Treated') for clone in ('alpha', 'beta')]
        groups = analysis.group_samples(samples)
        self.assertEqual(list(groups), ['Control', 'Treated'])
        self.assertEqual(len(groups['Control']), 2)
        with self.assertRaisesRegex(ValueError, 'Duplicate biological'):
            analysis.group_samples(samples + [{**samples[0], 'sample_id': 'technical_duplicate'}])
        with self.assertRaisesRegex(ValueError, 'cannot meet'):
            analysis.group_samples(samples, 3)
        with self.assertRaisesRegex(ValueError, 'replicate is required'):
            analysis.group_samples([{**sample, 'replicate': ''} for sample in samples])

    def test_reference_bounds_are_species_independent(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'peaks.bed'
            path.write_text('scaffold_17\t5\t12\n')
            self.assertEqual(analysis.read_bed(path, {'scaffold_17': 20}), [('scaffold_17', 5, 12)])
            with self.assertRaisesRegex(ValueError, 'reference contig'):
                analysis.read_bed(path, {'chr1': 20})


class PhaseGateTests(unittest.TestCase):
    def test_approval_rejects_missing_id_and_changed_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            args = fixture(root)
            validate_qc_approval.validate_approval(args.approval, args.manifest)
            manifest = json.loads(args.manifest.read_text())
            manifest['settings']['tn5_shift_plus'] = 3
            analysis.write_json(args.manifest, manifest)
            with self.assertRaisesRegex(ValueError, 'checksum'):
                analysis.load_phase1(args.manifest, args.approval, {})
            args.manifest.write_text('{}')
            args.approval.write_text('{}')
            with self.assertRaisesRegex(ValueError, 'does not match'):
                validate_qc_approval.validate_approval(args.approval, args.manifest)

    def test_changed_bam_or_peak_fails_before_external_commands(self):
        with tempfile.TemporaryDirectory() as directory:
            args = fixture(Path(directory))
            manifest = json.loads(args.manifest.read_text())
            Path(manifest['artifacts'][0]['peaks']['strong']['path']).write_text('changed')
            with patch.object(analysis, 'run') as external:
                with self.assertRaisesRegex(ValueError, 'changed artifact'):
                    analysis.phase2(args)
                external.assert_not_called()

    def test_phase2_outputs_and_phase3_counts_use_original_replicates(self):
        with tempfile.TemporaryDirectory() as directory:
            args = fixture(Path(directory))
            run_signals(args)
            manifest = json.loads((args.output / 'phase2_manifest.json').read_text())
            self.assertEqual(len(manifest['groups']), 2)
            self.assertEqual(len(manifest['samples']), 6)
            self.assertEqual(analysis.validate_phase2(manifest, {}),
                             [('scaffold_1', 100, 200), ('scaffold_1', 400, 500)])
            commands = [json.loads(line) for line in (args.output / 'commands.log').read_text().splitlines()]
            self.assertEqual(sum(command[:2] == ['TOBIAS', 'ATACorrect'] for command in commands), 2)
            self.assertEqual(sum(command[:2] == ['TOBIAS', 'ScoreBigwig'] for command in commands), 2)
            motifs = Path(directory) / 'motifs.meme'
            motifs.write_text('MEME version 4\n')
            phase3_args = argparse.Namespace(**vars(args))
            phase3_args.manifest = args.output / 'phase2_manifest.json'
            phase3_args.output = Path(directory) / 'phase3'
            phase3_args.published = phase3_args.output
            phase3_args.motifs = motifs
            phase3_args.motif_source = str(motifs)
            phase3_args.design = 'clone + treatment'
            phase3_args.control = 'Control'
            phase3_args.treated = 'Treated'
            phase3_args.fdr = 0.05
            phase3_args.minimum_count = 1
            phase3_args.deseq_script = REPOSITORY / 'bin/differential_peaks.R'
            with patch.object(analysis, 'run', side_effect=fake_run):
                analysis.phase3(phase3_args)
            with (phase3_args.output / 'differential_peaks/peak_counts.tsv').open() as handle:
                matrix = list(csv.reader(handle, delimiter='\t'))
            self.assertEqual(len(matrix[0]), 7)
            self.assertEqual(matrix[1][1:], ['1'] * 6)
            phase3_manifest = json.loads((phase3_args.output / 'phase3_manifest.json').read_text())
            self.assertEqual(phase3_manifest['motif_database']['path'], str(motifs))
            self.assertEqual(phase3_manifest['bindetect_condition_order'], ['Control', 'Treated'])
            Path(manifest['groups'][0]['footprints']['path']).write_text('changed signal')
            with self.assertRaisesRegex(ValueError, 'changed artifact'):
                analysis.validate_phase2(manifest, {})

    def test_fragment_count_once_with_insert_overlap_and_staged_index(self):
        with tempfile.TemporaryDirectory() as directory:
            bam = Path(directory) / 'sample.bam'
            make_bam(bam)
            regions = [('scaffold_1', 130, 140), ('scaffold_1', 200, 220), ('scaffold_1', 430, 440)]
            self.assertEqual(analysis.count_fragments(bam, regions), ([1, 0, 1], 2))
            index = Path(directory) / 'elsewhere.bai'
            Path(str(bam) + '.bai').rename(index)
            analysis.validate_bam(bam, {'scaffold_1': 1000, 'mitochondrion': 100}, index)

    def test_motif_path_and_phase2_provenance_are_enforced(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with self.assertRaisesRegex(ValueError, 'Missing or empty'):
                analysis.motif_record(root / 'missing.meme', 'source', 'species', '')
            args = fixture(root / 'fixture')
            motifs = root / 'transferred.meme'
            motifs.write_text('MEME version 4\n')
            args.motifs = motifs
            args.motif_source = str(motifs)
            args.motif_version = 'release_1'
            run_signals(args)
            args.manifest = args.output / 'phase2_manifest.json'
            manifest = json.loads(args.manifest.read_text())
            self.assertEqual(manifest['motif_database']['version'], 'release_1')
            motifs.write_text('changed motifs\n')
            with patch.object(analysis, 'run') as external:
                with self.assertRaisesRegex(ValueError, 'differs from its Phase 2'):
                    analysis.phase3(args)
                external.assert_not_called()

    def test_changed_manifest_and_condition_order_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            args = fixture(Path(directory))
            run_signals(args)
            manifest = json.loads((args.output / 'phase2_manifest.json').read_text())
            manifest['groups'].reverse()
            with self.assertRaisesRegex(ValueError, 'identity'):
                analysis.validate_phase2(manifest, {})
            manifest['phase2_run_id'] = analysis.identifier(manifest, 'phase2_run_id')
            with self.assertRaisesRegex(ValueError, 'treatment order'):
                analysis.validate_phase2(manifest, {})

    def test_bindetect_order_and_0175_parser(self):
        with tempfile.TemporaryDirectory() as directory:
            args = fixture(Path(directory))
            run_signals(args)
            manifest = json.loads((args.output / 'phase2_manifest.json').read_text())
            command = analysis.bindetect_command(list(reversed(manifest['groups'])), {}, 'motifs',
                args.reference, 'peaks', 'output', 1)
            self.assertEqual(command[command.index('--cond-names') + 1:command.index('--genome')],
                             ['Control', 'Treated'])
            self.assertIn('Control_footprints.bw', command[command.index('--signals') + 1])
            official = os.environ.get('ATAC_TOBIAS_PARSERS')
            if official:
                tree = ast.parse(Path(official).read_text())
                wanted = {'add_bindetect_arguments', 'add_logger_args', 'format_help_description', 'restricted_float'}
                tree.body = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in wanted]
                namespace = {'argparse': argparse, 'format_help_description': lambda tool, text: text,
                             'add_logger_args': lambda parser: parser,
                             'restricted_float': lambda value, minimum, maximum: float(value)}
                exec(compile(tree, official, 'exec'), namespace)
                parser = namespace['add_bindetect_arguments'](argparse.ArgumentParser())
                parsed = parser.parse_args(command[2:])
                self.assertEqual(parsed.cond_names, ['Control', 'Treated'])


if __name__ == '__main__':
    unittest.main()
