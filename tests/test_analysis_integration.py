import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from test_three_phase import REPOSITORY, fixture


@unittest.skipUnless(os.environ.get('ATAC_NEXTFLOW_JAR'), 'Set ATAC_NEXTFLOW_JAR for real Nextflow execution')
class NextflowAnalysisTests(unittest.TestCase):
    def run_nextflow(self, root, script, extra):
        config = root / 'test.config'
        config.write_text('conda.enabled = false\nreport.enabled = false\ntimeline.enabled = false\n'
                          'trace.enabled = false\ndag.enabled = false\n'
                          "process { withName: '.*' { cpus = 1; memory = '1 GB' } }\n")
        env = dict(os.environ, NXF_HOME=str(root / 'nxf'), NXF_OFFLINE='true',
                   NXF_DISABLE_CHECK_LATEST='true', PATH=f'{root / "mock_bin"}:{os.environ["PATH"]}')
        result = subprocess.run(['java', '-jar', os.environ['ATAC_NEXTFLOW_JAR'], 'run', str(script),
            '-ansi-log', 'false', '-c', str(REPOSITORY / 'nextflow.config'), '-c', str(config),
            '-work-dir', str(root / 'work'), *map(str, extra)], cwd=root, env=env, text=True,
            capture_output=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def test_independent_phase2_and_phase3_stage_duplicate_peak_names(self):
        with tempfile.TemporaryDirectory(prefix='atac-nextflow-analysis-') as directory:
            root = Path(directory)
            args = fixture(root / 'fixture')
            mock_bin = root / 'mock_bin'
            mock_bin.mkdir()
            code = (f'#!{sys.executable}\nimport sys\nfrom pathlib import Path\n'
                    f'sys.path.insert(0, {str(REPOSITORY / "tests")!r})\n'
                    'from test_three_phase import fake_run\n'
                    'if "--version" in sys.argv:\n    print("test tool version")\n'
                    'else:\n    fake_run([Path(sys.argv[0]).name, *sys.argv[1:]], "mock_commands.log")\n')
            for name in ('samtools', 'TOBIAS', 'Rscript'):
                executable = mock_bin / name
                executable.write_text(code)
                executable.chmod(0o755)
            output = root / 'results'
            self.run_nextflow(root, REPOSITORY / 'main.nf', ['--phase', 'signals',
                '--phase1_manifest', args.manifest, '--qc_approval', args.approval,
                '--reference_fasta', args.reference, '--outdir', output])
            manifest = output / 'phase2/phase2_manifest.json'
            self.assertTrue(manifest.is_file())
            self.assertEqual(len(json.loads(manifest.read_text())['samples']), 6)
            motifs = root / 'actual transferred motifs.meme'
            motifs.write_text('MEME version 4\n')
            self.run_nextflow(root, REPOSITORY / 'main.nf', ['--phase', 'differential',
                '--phase2_manifest', manifest, '--motif_database', motifs, '--outdir', output,
                '--differential_minimum_count', '1'])
            self.assertTrue((output / 'phase3/phase3_manifest.json').is_file())
            with (output / 'phase3/differential_peaks/peak_counts.tsv').open() as handle:
                counts = list(csv.reader(handle, delimiter='\t'))
            self.assertEqual(len(counts[0]), 7)
            self.assertEqual(counts[1][1:], ['1'] * 6)

    def test_phase1_inventory_stages_single_and_multiple_samples(self):
        for count in (1, 6):
            with self.subTest(count=count), tempfile.TemporaryDirectory(prefix='atac-phase1-manifest-') as directory:
                root = Path(directory)
                args = fixture(root / 'fixture')
                sheet = args.manifest.parent / 'samples.csv'
                with sheet.open() as handle:
                    rows = list(csv.DictReader(handle))[:count]
                with sheet.open('w') as handle:
                    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                    writer.writeheader()
                    writer.writerows(rows)
                multiqc = args.manifest.parent / 'multiqc'
                multiqc.mkdir()
                (multiqc / 'multiqc_report.html').write_text('<html>QC</html>')
                self.run_nextflow(root, REPOSITORY / 'tests/phase1_manifest_smoke.nf',
                    ['--fixture', args.manifest.parent, '--sample_count', count, '--outdir', root / 'results'])
                manifest = json.loads((root / 'results/pipeline_info/phase1_manifest.json').read_text())
                self.assertEqual(len(manifest['artifacts']), count)
                self.assertIn('strong', manifest['artifacts'][0]['peaks'])


@unittest.skipUnless(os.environ.get('ATAC_RSCRIPT'), 'Set ATAC_RSCRIPT for real DESeq2 modeling')
class DifferentialModelTests(unittest.TestCase):
    def test_real_deseq2_contrast_outputs_and_confounded_design_rejection(self):
        with tempfile.TemporaryDirectory(prefix='atac-deseq2-') as directory:
            root = Path(directory)
            random = np.random.default_rng(42)
            means = np.full((200, 6), 100.0)
            means[:20, 3:] *= 8
            counts = random.negative_binomial(10, 10 / (10 + means))
            count_path = root / 'counts.tsv'
            with count_path.open('w') as handle:
                writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
                writer.writerow(['peak_id', *[f'sample_{index}' for index in range(6)]])
                for index, row in enumerate(counts):
                    writer.writerow([f'peak_{index}', *row])
            metadata = root / 'samples.tsv'
            metadata.write_text('sample_id\tclone\ttreatment\tbatch\n' + ''.join(
                f'sample_{index}\tclone_{index % 3}\t{"Control" if index < 3 else "Treated"}\t'
                f'{"batch_1" if index < 3 else "batch_2"}\n' for index in range(6)))
            script = REPOSITORY / 'bin/differential_peaks.R'
            command = [os.environ['ATAC_RSCRIPT'], str(script), str(count_path), str(metadata), str(root),
                       'clone + treatment', 'Control', 'Treated', '0.05', '10']
            result = subprocess.run(command, text=True, capture_output=True, timeout=120)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            with (root / 'differential_peaks.tsv').open() as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            changed = [float(row['log2FoldChange']) for row in rows
                       if int(row[''].split('_')[1]) < 20]
            self.assertGreater(float(np.median(changed)), 1.5)
            self.assertTrue((root / 'MA.pdf').stat().st_size > 0)
            self.assertTrue((root / 'PCA.pdf').stat().st_size > 0)
            command[5] = 'batch + treatment'
            rejected = subprocess.run(command, text=True, capture_output=True, timeout=120)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn('not full rank', rejected.stderr)


if __name__ == '__main__':
    unittest.main()
