"""Shared interpretation of RatGTEx stage configuration."""

def tissues(config):
    return config['tissues']


def datasets(config):
    return list(dict.fromkeys(d for members in tissues(config).values() for d in members))


def write_config_lists(config, directory):
    """Export selected dataset and tissue IDs beside the main configuration."""
    for filename, names in [('datasets.txt', datasets(config)), ('tissues.txt', tissues(config))]:
        (directory / filename).write_text(''.join(f'{name}\n' for name in sorted(names, key=str.casefold)))


def phenotype_config(config, names, root, *, splicing_group=None, cross_modality=False):
    version = root / config['version']
    phenotyping = dict(config['pantry']['phenotyping'])
    producer_options = phenotyping.pop('modality_groups', {})
    phenotyping.update(
        ref_genome=str(root / config['ref_genome']),
        ref_anno=str(root / config['ref_anno']),
        intermediate_ref_dir=str(version / 'ref'),
        cross_modality=cross_modality,
        modality_groups={},
    )
    for modality, spec in config['modalities'].items():
        files = [f'{modality}.bed.gz', f'{modality}.bed.gz.tbi']
        if spec['grouped']:
            files.append(f'{modality}.phenotype_groups.txt')
        producer = spec['producer']
        phenotyping['modality_groups'].setdefault(
            producer, dict(producer_options.get(producer, {}), files=[]))['files'].extend(files)

    if 'RNA_editing' in phenotyping['modality_groups']:
        editing = phenotyping['modality_groups']['RNA_editing']
        editing['edit_sites_bed'] = str(root / editing['edit_sites_bed'])
        editing['files'].extend(['RNA_editing.site_to_phenotype.tsv', 'RNA_editing.site_qc.tsv'])

    manifest = {'datasets': {}, 'phenotyping': phenotyping}
    samples = version / 'samples'
    for name in names:
        members = tissues(config).get(name, [name])
        settings = config['datasets'][members[0]]
        # The combined FASTQ map has absolute paths and can have mixed endedness.
        options = {
            'fastq_dir': str(root / settings['fastq_path']) if members == [name] else '/',
            'fastq_map': str(samples / f'fastq_map-{name}.txt'),
            'read_length': settings['read_length'],
        }
        if members == [name] and 'paired_end' in settings:
            options['paired_end'] = settings['paired_end']
        manifest['datasets'][name] = {'samples_file': str(samples / f'rat_ids-{name}.txt'), 'phenotyping': options}
    if splicing_group and 'splicing' in phenotyping['modality_groups']:
        manifest['splicing_groups'] = {splicing_group: list(names)}
    return manifest


def tissue_config(config, names, root, *, splicing_group):
    version = root / config['version']
    manifest = phenotype_config(config, names, root, splicing_group=splicing_group,
                                cross_modality=config['cross_modality'])
    pheast = dict(config['pantry'].get('pheast', {}))
    pheast.update(
        chromosomes=[f'chr{chrom}' for chrom in config['genotypes']['chromosomes']],
        modalities={m: {'grouped': s['grouped']} for m, s in config['modalities'].items()},
    )
    if config['cross_modality']:
        pheast['modalities']['cross_modality'] = {'grouped': True}
    pheast['analyses'] = {
        'qtl': {'files': ['{modality}.cis_qtl.txt.gz', '{modality}.cis_independent_qtl.txt.gz']},
        'twas': {'files': ['{modality}.tar.bz2']},
    }
    manifest['pheast'] = pheast
    for name, dataset in manifest['datasets'].items():
        dataset['pheast'] = {'geno_prefix': str(version / 'geno' / name / 'geno')}
    return manifest
