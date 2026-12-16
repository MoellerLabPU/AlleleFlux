"""dN/dS (non-synonymous to synonymous substitution ratio) rules.

dN/dS compares each mouse's earlier (ancestral) and later (derived) sample at
significant sites, and asks whether the codons whose majority base changed
changed the protein more or less often than chance would.

The unit of work is a **cell**: a scope plus one group (see ``dnds_scope`` and
``build_dnds_scopes`` in common.smk, ``dnds_cells`` in dynamic_targets.smk).

* With a within-group test feeding dN/dS the scope is the timepoint pair, so a
  group that sits in several comparisons of that pair is ONE cell; its
  significant sites are the union of its sites in those comparisons' tables.
* With a between-group test the scope is the comparison.

Two rules:

``dnds_from_timepoints``
    one job per mouse of a cell: reads the cell's results table(s), works on
    every genome with significant sites, writes one folder per genome and a
    per-genome status table.  The command owns all site filtering, including
    the "no significant site" early exit.
``dnds_rollup``
    one job per cell: gathers its mice into four tables (``dnds_rollup_tables``).

Layout: ``dnds_analysis/<scope>/<group>/<mouse>/`` per mouse and
``dnds_analysis/<scope>/<group>/dnds_<table>_<scope>_<group>.tsv`` per cell.
"""

import re


def dnds_table_test_type():
    """The ``test_type`` word the results table uses for the configured dN/dS test.

    Mixed-model and CMH rows are written ``LMM`` and ``CMH`` in the per-site
    summary; every other test keeps its configured name.

    Example: ``single_sample_tTest`` -> ``single_sample_tTest``;
    ``cmh_across_time`` -> ``CMH``.
    """
    if DN_DS_TEST_TYPE in ("lmm", "lmm_across_time"):
        return "LMM"
    if DN_DS_TEST_TYPE in ("cmh", "cmh_across_time"):
        return "CMH"
    return DN_DS_TEST_TYPE


def dnds_scope_timepoints(scope):
    """The timepoint pair (``EARLIER_LATER``) of a dN/dS scope.

    Looked up in ``DNDS_SCOPES``; every comparison of a scope shares it.
    Example: ``"pre_post-fat_control"`` (between-group scope) -> ``"pre_post"``.
    """
    return DNDS_SCOPES[scope][0][0]


def dnds_cell_subjects(scope, group):
    """The mice of one cell: those of ``group`` sampled at both timepoints."""
    return [
        subject_id
        for subject_id, _, _ in parse_metadata_for_timepoint_pairs(
            dnds_scope_timepoints(scope), group
        )
    ]


def dnds_mouse_samples(scope, group, subject_id):
    """``(ancestral_sample_id, derived_sample_id)`` of one mouse of a cell.

    Raises ``ValueError`` when the mouse is not one of the cell's paired mice
    (a target asked for a mouse the sheet does not pair in this group).

    Example: m1 of group fat, sampled s1 at pre and s2 at post -> ``("s1", "s2")``.
    """
    for subject, ancestral, derived in parse_metadata_for_timepoint_pairs(
        dnds_scope_timepoints(scope), group
    ):
        if subject == str(subject_id):
            return ancestral, derived
    raise ValueError(
        f"No sample pair for mouse {subject_id} of group {group} in dN/dS scope {scope}"
    )


def dnds_cache_files(scope, group):
    """The cache files a cell's jobs read from: declared so a missing or stale
    cache re-runs the cache job instead of failing inside the command.

    The union, over every comparison of the scope that lists ``group``, of
    that comparison's cache files at its own two timepoints (no witness
    caches: dN/dS reads none).  A superset of what one mouse's job opens.
    """
    files = set()
    for timepoints, groups_label, treatment, control in DNDS_SCOPES[scope]:
        if str(group) in (treatment, control):
            files.update(
                allele_freq_cache_files_for_comparison(
                    timepoints, groups_label, witness_timepoints=False
                )
            )
    return sorted(files)


def dnds_strain_turnover_dir():
    """The strain-turnover folder when that step is on, else ``None``."""
    if config["analysis"].get("use_strain_turnover", False):
        return os.path.join(OUTDIR, "strain_turnover")
    return None


# Only the run's own scopes and groups: nothing else can be read as a cell.
_DNDS_WILDCARDS = dict(
    scope="|".join(re.escape(scope) for scope in DNDS_SCOPES),
    group="|".join(re.escape(group) for group in group_values),
)


rule dnds_from_timepoints:
    """dN/dS of one mouse of one cell, for every genome with significant sites."""
    input:
        # Every input is a function, looked up only when a dN/dS job is
        # planned: a run with dN/dS off never reads the ``dnds:`` settings, so a
        # mistyped value there cannot stop it.
        significant_sites=lambda wildcards: dnds_site_tables(
            wildcards.scope, wildcards.group
        ),
        caches=lambda wildcards: dnds_cache_files(wildcards.scope, wildcards.group),
        prodigal_fasta=config["input"]["prodigal_path"],
    output:
        # Sentinel marker (see common.smk), touched only after the command
        # succeeds: an interrupted job does not erase existing results.
        sentinel=dnds_sentinel("{scope}", "{group}", "{subject_id}"),
    wildcard_constraints:
        scope=_DNDS_WILDCARDS["scope"],
        group=_DNDS_WILDCARDS["group"],
    params:
        p_value_column=lambda wildcards: config["dnds"]["p_value_column"],
        p_value_threshold=lambda wildcards: config["statistics"]["p_value_threshold"],
        test_type=lambda wildcards: dnds_table_test_type(),
        # Within-group test: the cell's group picks its own sites out of the
        # table(s).  Between-group test: the sites belong to the comparison.
        group_flag=lambda wildcards: (
            f"--group-analyzed {wildcards.group}" if DNDS_WITHIN_GROUP else ""
        ),
        ancestral_sample=lambda wildcards: dnds_mouse_samples(
            wildcards.scope, wildcards.group, wildcards.subject_id
        )[0],
        derived_sample=lambda wildcards: dnds_mouse_samples(
            wildcards.scope, wildcards.group, wildcards.subject_id
        )[1],
        # The two timepoint labels name the mouse's cache files.
        ancestral_timepoint=lambda wildcards: comparison_timepoints(
            dnds_scope_timepoints(wildcards.scope)
        )[0],
        derived_timepoint=lambda wildcards: comparison_timepoints(
            dnds_scope_timepoints(wildcards.scope)
        )[1],
        # The allele-frequency cache (QC-passing samples, site-filtered): the two
        # samples' counts come from here, never from raw profiles.
        cache_dir=os.path.join(REUSE_DIR, "allele_freq_cache"),
        outdir=lambda wildcards: os.path.dirname(
            dnds_sentinel(wildcards.scope, wildcards.group, wildcards.subject_id)
        ),
        log_level=config.get("log_level", "INFO"),
    retries: get_retries("dnds_from_timepoints")
    resources:
        time=get_time("dnds_from_timepoints"),
        runtime=get_runtime("dnds_from_timepoints"),
        mem_mb=get_mem_mb("dnds_from_timepoints"),
    threads: get_threads("dnds_from_timepoints")
    shell:
        """
        alleleflux-dnds-from-timepoints \
            --significant_sites {input.significant_sites} \
            --p_value_column {params.p_value_column} \
            --p_value_threshold {params.p_value_threshold} \
            --test-type {params.test_type} \
            {params.group_flag} \
            --ancestral_sample_id {params.ancestral_sample} \
            --derived_sample_id {params.derived_sample} \
            --cache_dir {params.cache_dir} \
            --ancestral_timepoint {params.ancestral_timepoint} \
            --derived_timepoint {params.derived_timepoint} \
            --prodigal_fasta {input.prodigal_fasta} \
            --outdir {params.outdir} \
            --prefix {wildcards.subject_id} \
            --cpus {threads} \
            --log-level {params.log_level}
        touch {output.sentinel}
        """


rule dnds_rollup:
    """One cell's per-mouse dN/dS results gathered into four tables."""
    input:
        # Every mouse of the cell must have finished.
        sentinels=lambda wildcards: [
            dnds_sentinel(wildcards.scope, wildcards.group, subject_id)
            for subject_id in dnds_cell_subjects(wildcards.scope, wildcards.group)
        ],
        # The strain words are copied onto the rows, so the strain tables must
        # exist first.  Every tested genome's table (the step's own target
        # list): the cell's genomes are known only once its jobs have run.
        strain_tables=lambda wildcards: generate_strain_turnover_targets(),
    output:
        mouse_genome=dnds_rollup_tables("{scope}", "{group}")["mouse_genome"],
        mouse_gene=dnds_rollup_tables("{scope}", "{group}")["mouse_gene"],
        genome=dnds_rollup_tables("{scope}", "{group}")["genome"],
        mouse_genome_global=dnds_rollup_tables("{scope}", "{group}")["mouse_genome_global"],
    wildcard_constraints:
        scope=_DNDS_WILDCARDS["scope"],
        group=_DNDS_WILDCARDS["group"],
    params:
        cell_dir=lambda wildcards: os.path.dirname(
            dnds_rollup_tables(wildcards.scope, wildcards.group)["genome"]
        ),
        subjects=lambda wildcards: " ".join(
            dnds_cell_subjects(wildcards.scope, wildcards.group)
        ),
        metadata=config["input"]["metadata_path"],
        timepoints=lambda wildcards: dnds_scope_timepoints(wildcards.scope),
        strain_flag=lambda wildcards: (
            f"--strain_turnover_dir {dnds_strain_turnover_dir()}"
            if dnds_strain_turnover_dir()
            else ""
        ),
    retries: get_retries("dnds_rollup")
    resources:
        time=get_time("dnds_rollup"),
        runtime=get_runtime("dnds_rollup"),
        mem_mb=get_mem_mb("dnds_rollup"),
    threads: 1
    shell:
        """
        alleleflux-dnds-rollup \
            --cell_dir {params.cell_dir} \
            --subjects {params.subjects} \
            --metadata {params.metadata} \
            --group {wildcards.group} \
            --timepoints {params.timepoints} \
            {params.strain_flag} \
            --out_mouse_genome {output.mouse_genome} \
            --out_mouse_gene {output.mouse_gene} \
            --out_genome {output.genome} \
            --out_mouse_genome_global {output.mouse_genome_global}
        """
