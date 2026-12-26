import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPOSITORY = Path(__file__).parents[1]


class AnalysisLauncherTests(unittest.TestCase):
    def test_phase1_inputs_module_overrides_and_external_reads_mount(self):
        with tempfile.TemporaryDirectory(prefix='atac-phase1-launcher-') as directory:
            root = Path(directory)
            mock_bin = root / 'bin'
            mock_bin.mkdir()
            executable = mock_bin / 'nextflow'
            executable.write_text('#!/bin/sh\nprintf \'%s\\n\' "$@"\n')
            executable.chmod(0o755)
            bash_env = root / 'bash_env'
            bash_env.write_text('module() { printf \'%s\\n\' "$*" >> "$MODULE_LOG"; }\n')
            placeholder = root / 'reference.fa'
            placeholder.touch()
            index = root / 'index'
            index.mkdir()
            (index / 'reference.fa.0123').touch()
            reads = root / 'external reads'
            reads.mkdir()
            module_log = root / 'modules.log'
            env = dict(os.environ, PATH=f'{mock_bin}:{os.environ["PATH"]}', BASH_ENV=str(bash_env),
                MODULE_LOG=str(module_log), NEXTFLOW_MODULE='Nextflow/test-version',
                APPTAINER_MODULE='Apptainer/test-version', PROJECT_ROOT=str(REPOSITORY),
                VSC_DATA=str(root / 'data'), VSC_SCRATCH=str(root / 'scratch'),
                SLURM_JOB_ACCOUNT='test', PHASE='phase1', SIF=str(placeholder),
                SPECIES_CONFIG=str(placeholder), REFERENCE_FASTA=str(placeholder),
                GENE_ANNOTATION=str(placeholder), SAMPLESHEET=str(placeholder),
                BWA_INDEX_DIR=str(index), READS_ROOT=str(reads),
                OUTDIR=str(root / 'results'), WORK_DIR=str(root / 'work'),
                NXF_HOME=str(root / 'nxf'), APPTAINER_CACHEDIR=str(root / 'cache'),
                APPTAINER_TMPDIR=str(root / 'apptainer'), MOTIF_DATABASE='', FOOTPRINT_MOTIFS='')
            result = subprocess.run(['bash', str(REPOSITORY / 'slurm/run-dmagna-atac.slurm')],
                env=env, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = result.stdout.splitlines()
            self.assertEqual(arguments[arguments.index('--phase') + 1], 'qc')
            self.assertEqual(arguments[arguments.index('--samplesheet') + 1], str(placeholder))
            self.assertEqual(arguments[arguments.index('--bwa_index_dir') + 1], str(index))
            self.assertNotIn('--qc_approval', arguments)
            self.assertNotIn('--motif_database', arguments)
            bind_options = [arguments[position + 1] for position, argument in enumerate(arguments)
                            if argument == '-process.containerOptions']
            self.assertEqual(bind_options[-1],
                f'--bind {root / "data"}:{root / "data"},{root / "scratch"}:{root / "scratch"},{reads}:{reads}')
            self.assertEqual(module_log.read_text().splitlines(),
                ['load Nextflow/test-version', 'load Apptainer/test-version'])
            rejected = subprocess.run(['bash', str(REPOSITORY / 'slurm/run-dmagna-atac.slurm')],
                env=dict(env, SAMPLESHEET=str(root / 'missing.csv')), text=True, capture_output=True)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn('Samplesheet not readable', rejected.stderr)

    def test_later_phase_arguments_and_legacy_motif_fallback(self):
        with tempfile.TemporaryDirectory(prefix='atac-launcher-') as directory:
            root = Path(directory)
            mock_bin = root / 'bin'
            mock_bin.mkdir()
            executable = mock_bin / 'nextflow'
            executable.write_text('#!/bin/sh\nprintf \'%s\\n\' "$@"\n')
            executable.chmod(0o755)
            bash_env = root / 'bash_env'
            bash_env.write_text('module() { return 0; }\n')
            placeholder = root / 'readable_file'
            placeholder.touch()
            motif = root / 'transferred motifs.meme'
            motif.touch()
            legacy = root / 'legacy.jaspar'
            legacy.touch()
            env = dict(os.environ, PATH=f'{mock_bin}:{os.environ["PATH"]}', BASH_ENV=str(bash_env),
                PROJECT_ROOT=str(REPOSITORY), VSC_DATA=str(root / 'data'), VSC_SCRATCH=str(root / 'scratch'),
                SLURM_JOB_ACCOUNT='test', SIF=str(placeholder), SPECIES_CONFIG=str(placeholder),
                REFERENCE_FASTA=str(placeholder), PHASE1_MANIFEST=str(placeholder), PHASE2_MANIFEST=str(placeholder),
                QC_APPROVAL=str(placeholder), READS_ROOT=str(root / 'missing_reads'),
                BWA_INDEX_DIR=str(root / 'missing_index'), SAMPLESHEET=str(root / 'missing.csv'),
                GENE_ANNOTATION=str(root / 'missing.gff'), OUTDIR=str(root / 'results'), WORK_DIR=str(root / 'work'),
                NXF_HOME=str(root / 'nxf'), APPTAINER_CACHEDIR=str(root / 'cache'),
                APPTAINER_TMPDIR=str(root / 'apptainer'), MOTIF_DATABASE='', FOOTPRINT_MOTIFS='')
            cases = [('signals', '', '', None), ('analysis', '', str(legacy), str(legacy)),
                     ('differential', str(motif), str(legacy), str(motif)), ('phase3', '', '', None)]
            for phase, motif_path, legacy_path, expected_motif in cases:
                with self.subTest(phase=phase):
                    result = subprocess.run(['bash', str(REPOSITORY / 'slurm/run-dmagna-atac.slurm')],
                        env=dict(env, PHASE=phase, MOTIF_DATABASE=motif_path, FOOTPRINT_MOTIFS=legacy_path),
                        text=True, capture_output=True)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    arguments = result.stdout.splitlines()
                    expected_phase = 'signals' if phase in ('signals', 'analysis') else 'differential'
                    self.assertEqual(arguments[arguments.index('--phase') + 1], expected_phase)
                    self.assertIn('--phase1_manifest' if expected_phase == 'signals' else '--phase2_manifest', arguments)
                    if expected_motif:
                        self.assertEqual(arguments[arguments.index('--motif_database') + 1], expected_motif)
                    else:
                        self.assertNotIn('--motif_database', arguments)
            rejected = subprocess.run(['bash', str(REPOSITORY / 'slurm/run-dmagna-atac.slurm')],
                env=dict(env, PHASE='signals', QC_APPROVAL=''), text=True, capture_output=True)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn('QC_APPROVAL', rejected.stderr)


if __name__ == '__main__':
    unittest.main()
