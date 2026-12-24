#!/usr/bin/env python3
"""Prepare release inputs and run RatGTEx and Pantry stages."""
import argparse
import os
import shlex
import subprocess
from pathlib import Path

import yaml

from workflow_config import datasets, phenotype_config, tissue_config, write_config_lists

ROOT = Path(__file__).resolve().parents[1]
PANTRY_STAGES = ['pantry_setup', 'pantry_sources', 'pantry_merge_setup', 'pantry_tissues',
                 'pheast', 'pheast_qtl', 'pheast_twas']
STAGES = ['setup', 'genotypes', 'align', 'identity_qc', *PANTRY_STAGES, 'qtl_extra']


def read_ids(path):
    ids = path.read_text().splitlines()
    if len(ids) != len(set(ids)):
        raise ValueError(f'Duplicate animal IDs in {path}')
    return ids


def link(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.symlink_to(source)


def write_if_changed(path, content):
    if not path.is_file() or path.read_text() != content:
        path.write_text(content)


def setup(config, root):
    """Assemble analysis-tissue lists/maps from manually supplied dataset inputs."""
    samples = root / config['version'] / 'samples'
    sample_ids = {d: read_ids(samples / f'rat_ids-{d}.txt') for d in datasets(config)}
    maps = {}
    for d in datasets(config):
        fastq_dir = (root / config['datasets'][d]['fastq_path']).resolve()
        rows = []
        for line in (samples / f'fastq_map-{d}.txt').read_text().splitlines():
            fields = line.split('\t')
            rows.append([str(fastq_dir / p) for p in fields[:-1]] + [fields[-1]])
        maps[d] = rows
    for tissue, members in config['tissues'].items():
        combined = [animal for d in members for animal in sample_ids[d]]
        if len(combined) != len(set(combined)):
            raise ValueError(f'{tissue}: overlapping animals across datasets require an explicit library-merging decision')
        if members != [tissue] and tissue in config['datasets']:
            raise ValueError(f'{tissue} is both a source dataset and a distinct merged tissue')
    for tissue, members in config['tissues'].items():
        combined = [animal for d in members for animal in sample_ids[d]]
        if members != [tissue]:
            write_if_changed(samples / f'rat_ids-{tissue}.txt', ''.join(f'{s}\n' for s in sorted(combined)))
            write_if_changed(samples / f'fastq_map-{tissue}.txt', ''.join(
                '\t'.join(row) + '\n' for d in members for row in maps[d]))


def selected_tissues(config, selection):
    if not selection:
        return list(config['tissues'])
    for name in selection:
        if name not in config['tissues']:
            raise ValueError(f'Unknown analysis tissue: {name}')
    return sorted(set(selection))


def source_members(config, tissues):
    return list(dict.fromkeys(member for tissue in tissues
                              for member in config['tissues'][tissue]
                              if config['tissues'][tissue] != [tissue]))


def validated_samples(config, version, tissues):
    source_names = dict.fromkeys(member for tissue in tissues for member in config['tissues'][tissue])
    samples = {name: read_ids(version / 'samples' / f'rat_ids-{name}.txt') for name in source_names}
    for tissue in tissues:
        combined = [animal for member in config['tissues'][tissue] for animal in samples[member]]
        tissue_ids = read_ids(version / 'samples' / f'rat_ids-{tissue}.txt')
        if len(combined) != len(set(combined)) or set(tissue_ids) != set(combined):
            raise ValueError(f'{tissue}: sample membership differs from source datasets; rerun setup after resolving identities')
    return samples


def prepare_link(source, destination):
    timestamp = source.stat().st_mtime_ns
    if destination.is_symlink():
        if (destination.parent / destination.readlink()).resolve() != source.resolve():
            raise ValueError(f'{destination}: existing link does not point to {source}')
    else:
        link(source, destination)
    # Follow the source product's freshness without making unchanged inputs newer.
    if destination.lstat().st_mtime_ns != timestamp:
        os.utime(destination, ns=(timestamp, timestamp), follow_symlinks=False)


def pantry_setup(config, root, tissues=None):
    """Generate release manifests and connect the selected reviewed alignments."""
    release_tissues = list(config['tissues'])
    tissues = release_tissues if tissues is None else tissues
    version = root / config['version']
    project = version / 'pantry'
    samples = validated_samples(config, version, tissues)
    sources = source_members(config, release_tissues)

    def write_manifest(path, manifest):
        path.parent.mkdir(parents=True, exist_ok=True)
        write_if_changed(path, yaml.safe_dump(manifest, sort_keys=False))

    if sources:
        write_manifest(project / 'phenotyping.sources.yml', phenotype_config(config, sources, root))
    write_manifest(project / 'project.yml', tissue_config(
        config, release_tissues, root, splicing_group='release'))
    for name, sample_ids in samples.items():
        intermediate = project / 'phenotyping' / name / 'intermediate'
        for animal in sample_ids:
            for suffix in ['', '.bai']:
                prepare_link(version / 'star_out' / name / f'{animal}.Aligned.sortedByCoord.out.bam{suffix}',
                             intermediate / 'bam' / f'{animal}.bam{suffix}')
            # Pantry's editing rule consumes the original STAR filename directly.
            if 'RNA_editing' in config['modalities']:
                bam = version / 'star_out' / name / f'{animal}.Aligned.sortedByCoord.out.bam'
                prepare_link(bam, intermediate / 'star_out' / bam.name)


def merge_products(config):
    return dict.fromkeys(template for spec in config['modalities'].values()
                         for template in config['pantry']['merge_products'][spec['producer']])


def pantry_merge_setup(config, root, tissues=None):
    """Link completed source products and refresh existing combined-tissue links."""
    tissues = tissues if tissues is not None else list(config['tissues'])
    version = root / config['version']
    phenotyping = version / 'pantry/phenotyping'
    sample_ids = validated_samples(config, version, tissues)
    templates = dict.fromkeys(['bam/{sample}.bam', 'bam/{sample}.bam.bai', *merge_products(config)])
    for tissue in tissues:
        members = config['tissues'][tissue]
        if members == [tissue]:
            continue
        for member in members:
            for animal in sample_ids[member]:
                for template in templates:
                    relative = template.format(sample=animal)
                    prepare_link(phenotyping / member / 'intermediate' / relative,
                                 phenotyping / tissue / 'intermediate' / relative)


def source_targets(config, version, sources):
    """Ask Pantry for just the per-sample files and source expression for QC."""
    templates = merge_products(config)
    for name in sources:
        phenotyping = Path('phenotyping') / name
        if 'expression' in config['modalities']:
            yield str(phenotyping / 'output/unnorm/expression.bed')
        for animal in read_ids(version / 'samples' / f'rat_ids-{name}.txt'):
            for template in templates:
                if template.startswith('bam/'):
                    continue
                relative = Path(template.format(sample=animal))
                if relative.parts[0] in {'expression', 'alt_TSS_polyA'}:
                    relative /= 'abundance.tsv'
                yield str(phenotyping / 'intermediate' / relative)


def tissue_targets(manifest, tissues):
    """Expand Pantry's default phenotype outputs for the selected tissues."""
    settings = manifest['phenotyping']
    files = [filename for group in settings['modality_groups'].values() for filename in group['files']]
    for enabled, modality in [
        (settings.get('laddr', {}).get('enabled', False), 'latent_residual'),
        (settings.get('cross_modality', False), 'cross_modality'),
    ]:
        if enabled:
            files.extend(f'{modality}.{suffix}' for suffix in ('bed.gz', 'bed.gz.tbi', 'phenotype_groups.txt'))
    return [f'phenotyping/{tissue}/output/{filename}' for tissue in tissues for filename in files]


def pheast_targets(manifest, tissue, analysis):
    settings = manifest['pheast']
    directory = Path('pheast') / tissue / 'output' / analysis
    targets = [str(directory / 'genotype_qc.tsv')] if analysis == 'qtl' else []
    for filename in settings['analyses'][analysis]['files']:
        cis_qtl = analysis == 'qtl' and filename.endswith(('.cis_qtl.txt.gz', '.cis_independent_qtl.txt.gz'))
        if cis_qtl or not filename.startswith('cross_modality.'):
            targets.extend(str(directory / filename.format(modality=modality))
                           for modality in settings['modalities'] if cis_qtl or modality != 'cross_modality')
    return list(dict.fromkeys(targets))


def run_snakemake(targets, config_path, args, *, cwd=ROOT, snakefile='Snakefile'):
    command = ['snakemake', *targets, '--snakefile', str(snakefile), '--profile', args.profile,
               '--jobs', str(args.jobs), '--configfile', str(config_path)]
    if args.dry_run:
        command.append('--dry-run')
    preview = command if len(targets) <= 10 else [command[0], f'<{len(targets)} targets>', *command[len(targets) + 1:]]
    print(f'[{cwd}] {shlex.join(preview)}', flush=True)
    if not args.plan:
        subprocess.run(command, cwd=cwd, check=True)


def run(config, stage, config_path, args):
    if stage not in STAGES:
        raise ValueError(f'Unknown RatGTEx stage: {stage}')
    selection = getattr(args, 'tissue', None)
    if selection and stage not in PANTRY_STAGES:
        raise ValueError('--tissue is for Pantry stages; use explicit Snakemake targets for other stages')

    if stage == 'setup':
        if args.dry_run or args.plan:
            print('setup preview: assemble tissue sample lists/maps and export dataset/tissue IDs')
        else:
            setup(config, ROOT)
            write_config_lists(config, config_path.parent)
        return
    if stage not in PANTRY_STAGES:
        run_snakemake([stage], config_path, args, cwd=ROOT)
        return

    tissues = selected_tissues(config, selection)
    version = ROOT / config['version']
    project = version / 'pantry'
    workflow = Path(config['pantry']['source']).expanduser().resolve() / 'workflow'
    if stage in {'pantry_setup', 'pantry_merge_setup'}:
        if args.dry_run or args.plan:
            print(f'{stage} preview for ' + ', '.join(tissues))
        elif stage == 'pantry_setup':
            pantry_setup(config, ROOT, tissues)
        else:
            pantry_merge_setup(config, ROOT, tissues)
    elif stage == 'pantry_sources':
        sources = source_members(config, tissues)
        if not sources:
            print('No merged tissues selected for source phenotyping.')
            return
        targets = list(source_targets(config, version, sources))
        run_snakemake(targets, project / 'phenotyping.sources.yml', args,
                      cwd=project, snakefile=workflow / 'phenotyping.smk')
    else:
        path = project / 'project.yml'
        if stage == 'pantry_tissues' and not selection:
            run_snakemake([], path, args, cwd=project, snakefile=workflow / 'phenotyping.smk')
            return
        manifest = (tissue_config(config, list(config['tissues']), ROOT, splicing_group='release')
                    if args.plan else yaml.safe_load(path.read_text()))
        if stage == 'pantry_tissues':
            targets = tissue_targets(manifest, tissues)
            snakefile = 'phenotyping.smk'
        else:
            analyses = ('qtl', 'twas') if stage == 'pheast' else (stage.removeprefix('pheast_'),)
            targets = [target for tissue in (tissues if selection else manifest['datasets'])
                       for analysis in analyses
                       for target in pheast_targets(manifest, tissue, analysis)]
            snakefile = 'pheast.smk'
        run_snakemake(targets, path, args, cwd=project, snakefile=workflow / snakefile)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=STAGES)
    parser.add_argument('--config', type=Path, default=ROOT / 'config/config.yaml')
    parser.add_argument('--profile', default='slurm')
    parser.add_argument('--jobs', type=int, default=10)
    parser.add_argument('--tissue', action='append', help='Select an analysis tissue for Pantry stages; repeat as needed')
    parser.add_argument('-n', '--dry-run', action='store_true')
    parser.add_argument('--plan', action='store_true', help='Preview actions without invoking Snakemake or writing files')
    args = parser.parse_args()
    path = args.config.resolve()
    config = yaml.safe_load(path.read_text())
    run(config, args.stage, path, args)


if __name__ == '__main__':
    main()
