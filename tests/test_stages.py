"""Exercise the release layout and RatGTEx's two-pass Pantry handoff."""
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import run_stage


class StageTests(unittest.TestCase):
    def setUp(self):
        (ROOT / '.snakemake').mkdir(exist_ok=True)
        temp = tempfile.TemporaryDirectory(dir=ROOT / '.snakemake')
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.version = self.root / 'v5'
        self.project = self.version / 'pantry'
        self.config = yaml.safe_load((ROOT / 'config/config.yaml').read_text())
        self.config.update(tissues={'Combined': ['First', 'Second'], 'Single': ['Single']},
                           datasets={'First': {'read_length': 100, 'fastq_path': 'reads/one'},
                                     'Second': {'read_length': 150, 'fastq_path': 'reads/two'},
                                     'Single': {'read_length': 150, 'fastq_path': 'reads/three'}})
        self.config['pantry']['source'] = str(self.root / 'Pantry')
        self.paths = self.version / 'samples'
        self.paths.mkdir(parents=True)
        for name, animal in [('First', 'rat1'), ('Second', 'rat2'), ('Single', 'rat3')]:
            (self.paths / f'rat_ids-{name}.txt').write_text(animal + '\n')
            (self.paths / f'fastq_map-{name}.txt').write_text(f'{animal}.fq.gz\t{animal}\n')
            alignment = self.version / 'star_out' / name / f'{animal}.Aligned.sortedByCoord.out.bam'
            alignment.parent.mkdir(parents=True)
            alignment.touch()
            alignment.with_suffix('.bam.bai').touch()

    def prepare_pantry(self):
        run_stage.setup(self.config, self.root)
        run_stage.pantry_setup(self.config, self.root)

    def prepare_products(self):
        for name, animal in [('First', 'rat1'), ('Second', 'rat2')]:
            intermediate = self.project / 'phenotyping' / name / 'intermediate'
            for relative in run_stage.merge_products(self.config):
                product = intermediate / relative.format(sample=animal)
                if relative.startswith('bam/'):
                    continue
                if relative.startswith(('expression/', 'alt_TSS_polyA/')):
                    product /= 'abundance.tsv'
                product.parent.mkdir(parents=True, exist_ok=True)
                product.touch()

    def test_setup_merges_maps_and_generates_shared_tissue_manifest(self):
        self.prepare_pantry()
        self.assertEqual((self.paths / 'rat_ids-Combined.txt').read_text(), 'rat1\nrat2\n')
        self.assertIn(str(self.root / 'reads/two/rat2.fq.gz'), (self.paths / 'fastq_map-Combined.txt').read_text())

        sources = yaml.safe_load((self.project / 'phenotyping.sources.yml').read_text())
        self.assertEqual(list(sources['datasets']), ['First', 'Second'])
        self.assertFalse(sources['phenotyping']['cross_modality'])
        self.assertNotIn('splicing_groups', sources)
        self.assertEqual(sources['datasets']['Second']['phenotyping']['read_length'], 150)
        self.assertEqual(sources['datasets']['Second']['samples_file'], str(self.paths / 'rat_ids-Second.txt'))
        self.assertEqual(sources['datasets']['Second']['phenotyping']['fastq_map'],
                         str(self.paths / 'fastq_map-Second.txt'))
        targets = list(run_stage.source_targets(self.config, self.version, sources['datasets']))
        self.assertIn('phenotyping/Second/intermediate/expression/rat2/abundance.tsv', targets)
        self.assertIn('phenotyping/Second/output/unnorm/expression.bed', targets)
        self.assertIn('phenotyping/Second/intermediate/RNA_editing/edit_levels/rat2.rnaeditlevel.tsv.gz', targets)
        self.assertFalse(any('intron_retention' in target or target.endswith('.bam') for target in targets))

        tissues = yaml.safe_load((self.project / 'project.yml').read_text())
        self.assertEqual(tissues['splicing_groups'], {'release': ['Combined', 'Single']})
        self.assertTrue(tissues['phenotyping']['cross_modality'])
        self.assertEqual(tissues['phenotyping']['intermediate_ref_dir'], str(self.version / 'ref'))
        self.assertEqual(tissues['datasets']['Combined']['phenotyping']['fastq_dir'], '/')
        self.assertFalse((self.project / 'phenotyping/Combined/intermediate').exists())
        self.assertEqual(list(tissues['datasets']), ['Combined', 'Single'])
        for name, settings in tissues['datasets'].items():
            self.assertEqual(settings['samples_file'], str(self.paths / f'rat_ids-{name}.txt'))
            self.assertEqual(settings['pheast']['geno_prefix'], str(self.version / 'geno' / name / 'geno'))
        self.assertEqual(tissues['pheast']['chromosomes'], [f'chr{i}' for i in range(1, 21)])
        self.assertNotIn('twas_snps', tissues['pheast'])
        self.assertTrue(tissues['pheast']['modalities']['RNA_editing']['grouped'])
        self.assertIn('cross_modality', tissues['pheast']['modalities'])
        self.assertEqual(list(tissues['pheast']['analyses']), ['qtl', 'twas'])
        self.assertFalse((self.project / 'Snakefile').exists())

        manifest = self.project / 'project.yml'
        timestamp = manifest.stat().st_mtime_ns
        self.prepare_pantry()
        self.assertEqual(manifest.stat().st_mtime_ns, timestamp)

    def test_editing_uses_reviewed_bams_and_shared_manifests(self):
        self.prepare_pantry()
        for filename in ['phenotyping.sources.yml', 'project.yml']:
            manifest = yaml.safe_load((self.project / filename).read_text())
            editing = manifest['phenotyping']['modality_groups']['RNA_editing']
            self.assertEqual(editing['edit_sites_bed'], str(self.root / 'ref/rat_brain.GRCr8.bed'))
            self.assertIn('RNA_editing.site_to_phenotype.tsv', editing['files'])
            self.assertIn('RNA_editing.site_qc.tsv', editing['files'])
        for name, animal in [('First', 'rat1'), ('Single', 'rat3')]:
            bam = f'{animal}.Aligned.sortedByCoord.out.bam'
            linked = self.project / 'phenotyping' / name / 'intermediate/star_out' / bam
            self.assertEqual(linked.resolve(), self.version / 'star_out' / name / bam)

    def test_merge_links_reuse_and_follow_product_freshness(self):
        self.prepare_pantry()
        self.prepare_products()
        run_stage.pantry_merge_setup(self.config, self.root)
        phenotype = self.project / 'phenotyping'
        levels = 'intermediate/RNA_editing/edit_levels/rat2.rnaeditlevel.tsv.gz'
        self.assertEqual((phenotype / 'Combined' / levels).readlink(), phenotype / 'Second' / levels)
        source = phenotype / 'Second/intermediate/stability/rat2.exonic.counts.txt'
        destination = phenotype / 'Combined/intermediate/stability/rat2.exonic.counts.txt'
        self.assertEqual(destination.readlink(), source)
        self.assertEqual(destination.lstat().st_mtime_ns, source.stat().st_mtime_ns)
        os.utime(source, (100, 100))
        run_stage.pantry_merge_setup(self.config, self.root)
        self.assertEqual(destination.lstat().st_mtime, 100)
        self.assertEqual(source.stat().st_mtime, 100)
        for suffix in ['', '.bai']:
            bam = phenotype / f'Combined/intermediate/bam/rat2.bam{suffix}'
            self.assertEqual(bam.readlink(), phenotype / f'Second/intermediate/bam/rat2.bam{suffix}')

        destination.unlink()
        destination.symlink_to(self.root / 'wrong')
        with self.assertRaisesRegex(ValueError, 'existing link'):
            run_stage.pantry_merge_setup(self.config, self.root)

    def test_duplicate_and_stale_membership_fail_before_pantry_setup(self):
        (self.paths / 'rat_ids-Second.txt').write_text('rat1\n')
        with self.assertRaisesRegex(ValueError, 'overlapping animals'):
            run_stage.setup(self.config, self.root)
        (self.paths / 'rat_ids-Second.txt').write_text('rat2\n')
        run_stage.setup(self.config, self.root)
        (self.paths / 'rat_ids-Second.txt').write_text('corrected\n')
        with self.assertRaisesRegex(ValueError, 'rerun setup'):
            run_stage.pantry_setup(self.config, self.root)
        self.assertFalse(self.project.exists())

    def test_stage_dispatch_uses_release_manifests_for_subsets(self):
        config_path = self.root / 'config.yaml'
        args = SimpleNamespace(profile='slurm', jobs=10, dry_run=False, plan=False,
                               tissue=['Combined'])
        with patch.object(run_stage, 'ROOT', self.root), patch.object(run_stage.subprocess, 'run') as mock:
            run_stage.setup(self.config, self.root)
            run_stage.run(self.config, 'pantry_setup', config_path, args)
            mock.assert_not_called()
            release = yaml.safe_load((self.project / 'project.yml').read_text())
            self.assertEqual(release['splicing_groups'], {'release': ['Combined', 'Single']})
            self.assertFalse((self.project / 'phenotyping/Single/intermediate').exists())
            self.assertEqual(sorted(path.name for path in self.project.glob('*.yml')),
                             ['phenotyping.sources.yml', 'project.yml'])
            args.dry_run = True
            for stage, snakefile, manifest in [
                ('pantry_sources', 'phenotyping.smk', 'phenotyping.sources.yml'),
                ('pantry_tissues', 'phenotyping.smk', 'project.yml'),
                ('pheast_qtl', 'pheast.smk', 'project.yml'),
                ('pheast_twas', 'pheast.smk', 'project.yml'),
            ]:
                with self.subTest(stage=stage):
                    mock.reset_mock()
                    run_stage.run(self.config, stage, config_path, args)
                    mock.assert_called_once()
                    cmd = mock.call_args.args[0]
                    self.assertEqual(mock.call_args.kwargs['cwd'], self.project)
                    self.assertEqual(Path(cmd[cmd.index('--snakefile') + 1]).name, snakefile)
                    self.assertIn(str(self.project / manifest), cmd)
                    self.assertIn('--dry-run', cmd)
                    targets = cmd[1:cmd.index('--snakefile')]
                    self.assertNotIn('Single', {target.split('/')[1] for target in targets})
                    if stage == 'pantry_sources':
                        self.assertEqual({target.split('/')[1] for target in targets}, {'First', 'Second'})
                    if stage == 'pantry_tissues':
                        self.assertIn('phenotyping/Combined/output/expression.bed.gz', targets)
                        self.assertIn('phenotyping/Combined/output/RNA_editing.site_qc.tsv', targets)
                        self.assertIn('phenotyping/Combined/output/splicing.bed.gz.tbi', targets)
                        self.assertIn('phenotyping/Combined/output/cross_modality.phenotype_groups.txt', targets)
                    if stage == 'pheast_qtl':
                        self.assertIn('pheast/Combined/output/qtl/genotype_qc.tsv', targets)
                        self.assertIn('pheast/Combined/output/qtl/RNA_editing.cis_qtl.txt.gz', targets)
                        self.assertIn('pheast/Combined/output/qtl/cross_modality.cis_independent_qtl.txt.gz', targets)
                        self.assertTrue(all('/output/qtl/' in target for target in targets))
                    if stage == 'pheast_twas':
                        self.assertIn('pheast/Combined/output/twas/expression.tar.bz2', targets)
                        self.assertIn('pheast/Combined/output/twas/RNA_editing.tar.bz2', targets)
                        self.assertTrue(all('/output/twas/' in target and 'cross_modality' not in target
                                            for target in targets))
            args.tissue = ['Single', 'Combined']
            run_stage.run(self.config, 'pantry_tissues', config_path, args)
            cmd = mock.call_args.args[0]
            self.assertEqual({target.split('/')[1] for target in cmd[1:cmd.index('--snakefile')]},
                             {'Combined', 'Single'})

            args.tissue = None
            run_stage.run(self.config, 'pantry_tissues', config_path, args)
            self.assertEqual(mock.call_args.args[0][1], '--snakefile')
            for stage in ['genotypes', 'align', 'identity_qc', 'qtl_extra']:
                mock.reset_mock()
                run_stage.run(self.config, stage, config_path, args)
                mock.assert_called_once()
                self.assertEqual(mock.call_args.kwargs['cwd'], self.root)
                self.assertEqual(mock.call_args.args[0][1], stage)

    def test_combined_pheast_requests_both_analyses_in_one_invocation(self):
        self.prepare_pantry()
        config_path = self.root / 'config.yaml'
        args = SimpleNamespace(profile='slurm', jobs=20, dry_run=True, plan=False)
        with patch.object(run_stage, 'ROOT', self.root), patch.object(run_stage.subprocess, 'run') as mock:
            for selection in [None, ['Combined']]:
                with self.subTest(selection=selection):
                    args.tissue = selection
                    targets_by_stage = {}
                    for stage in ['pheast_qtl', 'pheast_twas', 'pheast']:
                        mock.reset_mock()
                        run_stage.run(self.config, stage, config_path, args)
                        mock.assert_called_once()
                        cmd = mock.call_args.args[0]
                        targets_by_stage[stage] = set(cmd[1:cmd.index('--snakefile')])
                    combined = targets_by_stage['pheast']
                    self.assertEqual(combined, targets_by_stage['pheast_qtl'] | targets_by_stage['pheast_twas'])
                    requested_tissues = set(selection or self.config['tissues'])
                    self.assertEqual({target.split('/')[1] for target in combined}, requested_tissues)
                    self.assertEqual({target.split('/')[3] for target in combined}, {'qtl', 'twas'})
                    self.assertEqual(mock.call_args.kwargs['cwd'], self.project)
                    self.assertEqual(Path(cmd[cmd.index('--snakefile') + 1]).name, 'pheast.smk')
                    self.assertEqual(cmd[cmd.index('--jobs') + 1], '20')

    def test_general_setup_only_generates_sample_inputs_and_lists(self):
        directory = self.root / 'config'
        directory.mkdir()
        args = SimpleNamespace(profile='slurm', jobs=10, dry_run=True, plan=False)
        with patch.object(run_stage, 'ROOT', self.root), patch.object(run_stage.subprocess, 'run') as mock:
            run_stage.run(self.config, 'setup', directory / 'config.yaml', args)
            self.assertFalse((directory / 'datasets.txt').exists())
            self.assertFalse((self.paths / 'rat_ids-Combined.txt').exists())
            args.dry_run = False
            run_stage.run(self.config, 'setup', directory / 'config.yaml', args)
            mock.assert_not_called()
        self.assertEqual((directory / 'datasets.txt').read_text(), 'First\nSecond\nSingle\n')
        self.assertEqual((directory / 'tissues.txt').read_text(), 'Combined\nSingle\n')
        self.assertFalse(self.project.exists())
