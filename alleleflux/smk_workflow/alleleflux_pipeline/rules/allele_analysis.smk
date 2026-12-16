"""Allele frequency analysis rules.

Two-stage flow:
1. ``allele_freq_cache`` — runs once per (MAG, single timepoint) and writes a
   Parquet cache file with per-sample allele frequencies for that timepoint.
   Now group-independent (2B refactor): reused across ALL (timepoint_combination,
   group_combination) pairs that include that timepoint.
2. ``allele_analysis`` — runs once per (MAG, timepoint_combination, group_combination)
   and computes the per-combination diff/aggregate outputs from the two (or one,
   for single data) cache files.

Cache job reduction (example with 8 timepoints and 6 group pairs):
  Before 2B: 8 unique timepoints × 6 gr_combos = 48 cache-write jobs
  After  2B: 8 unique timepoints × 1            =  8 cache-write jobs
"""


def _allele_analysis_cache_input(wildcards):
    """Resolve the per-timepoint (group-independent) cache paths for one combination."""
    if DATA_TYPE == "longitudinal":
        tps = wildcards.timepoints.split("_")
    else:
        tps = [wildcards.timepoints]
    return [
        get_allele_freq_cache_path(
            mag_wildcard=wildcards.mag,
            timepoint_wildcard=tp,
        )
        for tp in tps
    ]


rule allele_freq_cache:
    input:
        # The QC "done" marker of THIS timepoint: the job waits for that QC
        # run, whichever comparison asked for the cache.  The marker (an output
        # of the qc rule) is the dependency rather than the per-genome table,
        # as in pairwise_ani: the table is not the declared output of any rule,
        # and it exists as soon as the marker does (the QC step writes one for
        # every genome of the run, header-only when it has no sample here).
        qc_done=lambda wildcards: qc_sentinel(wildcards.timepoint),
    output:
        cache=os.path.join(
            OUTDIR,
            "allele_freq_cache",
            "{timepoint}",
            "{mag}_{timepoint}_allele_frequency.parquet",
        ),
        # Written by the same command, next to the parquet: one row per sample,
        # what the site-depth filter removed.  Declared so site_depth_filter_summary
        # can depend on it.
        sidecar=os.path.join(
            OUTDIR,
            "allele_freq_cache",
            "{timepoint}",
            "{mag}_{timepoint}_allele_frequency_site_depth_filter.tsv",
        ),
    params:
        data_type=DATA_TYPE,
        # This genome's QC table at this timepoint (group-independent).
        qc_file=lambda wildcards: get_timepoint_qc_file(
            wildcards.mag, wildcards.timepoint
        ),
        # For longitudinal data the script keeps the QC rows of this timepoint
        # (all of them: the table holds one timepoint); single-timepoint QC
        # tables carry no time column, so --timepoint is not passed.
        timepoint_arg=lambda wildcards: (
            f"--timepoint {wildcards.timepoint}"
            if DATA_TYPE == "longitudinal"
            else ""
        ),
        # Per-site depth filter flags.  This command is the only one that
        # reads profiles after QC, so the filter is applied once, here; every
        # other consumer (pairwise ANI, baseline presence, ...) reads the
        # filtered cache.
        site_filter_args=SITE_DEPTH_FILTER_ARGS,
    # --allow_empty in the command below: the list of cache files is fixed from
    # the eligibility tables, before any QC table is read.  Under the cohort
    # baseline scope it holds every tested genome at every witness timepoint,
    # and a genome can have no QC-passing sample at one of them; that job then
    # writes a zero-row cache and a header-only sidecar instead of failing, so
    # both declared outputs exist.  A genome at a timepoint of a comparison it
    # is eligible in always has passing samples (eligibility counted them).
    threads: get_threads("allele_freq_cache")
    retries: get_retries("allele_freq_cache")
    resources:
        mem_mb=get_mem_mb("allele_freq_cache"),
        time=get_time("allele_freq_cache"),
        runtime=get_runtime("allele_freq_cache"),
    shell:
        """
        alleleflux-cache-allele-freq \
            --magID {wildcards.mag} \
            --qc_file {params.qc_file} \
            {params.timepoint_arg} \
            --data_type {params.data_type} \
            {params.site_filter_args} \
            --allow_empty \
            --output_path {output.cache} \
            --cpus {threads}
        """


rule allele_analysis:
    input:
        cache_files=_allele_analysis_cache_input,
        eligibility_table=os.path.join(
            OUTDIR,
            "eligibility_table_{timepoints}-{groups}.tsv",
        ),
        # Permuted (null) run: depend on the per-pair sheet so it is built before
        # this rule relabels the reused cache (generate mode only; [] otherwise).
        permuted_md=lambda wildcards: permuted_metadata_input(wildcards.groups),
    output:
        allele_freq=os.path.join(
            OUTDIR,
            "allele_analysis",
            "allele_analysis_{timepoints}-{groups}",
            (
                "{mag}_allele_frequency_single.parquet"
                if DATA_TYPE == "single"
                else "{mag}_allele_frequency_changes_mean.parquet"
            ),
        ),
        allele_freq_no_zero_diff=os.path.join(
            OUTDIR,
            "allele_analysis",
            "allele_analysis_{timepoints}-{groups}",
            (
                "{mag}_allele_frequency_no_constant.parquet"
                if DATA_TYPE == "single"
                else "{mag}_allele_frequency_changes_no_zero-diff.parquet"
            ),
        ) if not config["quality_control"].get("disable_zero_diff_filtering", False) else [],
    params:
        outDir=os.path.join(
            OUTDIR,
            "allele_analysis",
            "allele_analysis_{timepoints}-{groups}",
        ),
        disable_zero_diff_filtering=(
            "--disable_zero_diff_filtering"
            if config["quality_control"].get("disable_zero_diff_filtering", False)
            else ""
        ),
        # Off by default — the per-subject {mag}_allele_frequency_changes.parquet
        # is not consumed by any downstream rule and the .copy() that builds
        # it adds ~150 GB of transient memory on large MAGs.  Set
        # ``analysis.save_archival_changes: true`` in the config to enable.
        save_archival_changes=(
            "--save_archival_changes"
            if config.get("analysis", {}).get("save_archival_changes", False)
            else ""
        ),
        data_type=DATA_TYPE,
        groups_arg=lambda wildcards: "--groups " + " ".join(wildcards.groups.split("_")),
        # Permuted (null) run: relabel the reused cache from the per-pair sheet.
        # Empty string for a normal run (no behaviour change).
        permuted_metadata=lambda wildcards: permuted_metadata_flag(wildcards.groups),
    threads: 1
    retries: get_retries("allele_analysis")
    resources:
        mem_mb=get_mem_mb("allele_analysis"),
        time=get_time("allele_analysis"),
        runtime=get_runtime("allele_analysis"),
    shell:
        """
        alleleflux-allele-freq \
            --magID {wildcards.mag} \
            --cache_files {input.cache_files} \
            --data_type {params.data_type} \
            --output_dir {params.outDir} \
            {params.groups_arg} \
            {params.permuted_metadata} \
            {params.disable_zero_diff_filtering} \
            {params.save_archival_changes}
        """


localrules:
    site_depth_filter_summary,


rule site_depth_filter_summary:
    """Run-once rollup of every cache sidecar: one run-level table (one row per
    sample x MAG x timepoint) and a per-MAG x timepoint rollup with the fraction
    of covered positions the site-depth filter removed.  Reads a few small TSVs,
    so it runs on the head node (localrules)."""
    input:
        # Every sidecar this run's cache jobs write (checkpoint-dependent, hence
        # an input function); the rule waits for all of them.
        lambda wildcards: generate_allele_freq_cache_sidecar_targets(),
    output:
        summary=os.path.join(OUTDIR, "site_depth_filter", "site_depth_filter_summary.tsv"),
        by_mag=os.path.join(OUTDIR, "site_depth_filter", "site_depth_filter_summary_by_mag.tsv"),
    params:
        cache_dir=os.path.join(REUSE_DIR, "allele_freq_cache"),
    shell:
        """
        alleleflux-site-filter-summary \
            --cache_dir {params.cache_dir} \
            --output {output.summary}
        """
