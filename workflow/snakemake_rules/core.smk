"""
This part of the workflow expects input files
            sequences = "data/sequences.fasta"
            metadata = "data/metadata.tsv"
"""
from augur.subsample import get_referenced_files


def get_cds(build_name):
    """CDSs translated by Nextclade and reconstructed by augur ancestral for a build."""
    cds = config["cds"][build_name]
    return [cds] if isinstance(cds, str) else cds


def get_build_gene(build_name):
    """CDS whose region is used for single-gene builds."""
    if build_name == "genome":
        raise ValueError("The genome build is not restricted to a single CDS")
    cds = get_cds(build_name)
    if len(cds) != 1:
        raise InvalidConfigError(f"config.cds.{build_name} must specify a single CDS for a non-genome build")
    return cds[0]


rule index_sequences:
    """
    Creating an index of sequence composition for filtering.
    """
    input:
        sequences="results/{a_or_b}/sequences.fasta",
    output:
        sequence_index=build_dir
        + "/{a_or_b}/sequence_index.tsv",
    log:
        "logs/index_sequences_{a_or_b}.txt"
    benchmark:
        "benchmarks/index_sequences_{a_or_b}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur index \
            --sequences {input.sequences} \
            --output {output.sequence_index}
        """


rule get_nextclade_dataset:
    """
    Fetching the latest Nextclade dataset, which provides the reference
    sequence and genome annotation for the workflow
    """
    output:
        dataset=directory(build_dir + "/{a_or_b}/nextclade_dataset"),
    log:
        "logs/get_nextclade_dataset_{a_or_b}.txt"
    benchmark:
        "benchmarks/get_nextclade_dataset_{a_or_b}.txt"
    params:
        ds_name=lambda w: config["nextclade_dataset"][w.a_or_b],
    shell:
        r"""
        exec &> >(tee {log:q})

        nextclade3 dataset get -n {params.ds_name:q} --output-dir {output.dataset}
        """


rule gene_dataset:
    """
    Restricting the Nextclade dataset to the region of a single CDS for
    single-gene builds
    """
    input:
        dataset=rules.get_nextclade_dataset.output.dataset,
    output:
        dataset=directory(build_dir + "/{a_or_b}/{gene}_dataset"),
    log:
        "logs/gene_dataset_{a_or_b}_{gene}.txt"
    benchmark:
        "benchmarks/gene_dataset_{a_or_b}_{gene}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        python scripts/nextclade_dataset.py \
            --dataset {input.dataset} \
            --cds {wildcards.gene} \
            --output-dir {output.dataset}
        """


rule subsample:
    input:
        sequences="results/{a_or_b}/sequences.fasta",
        metadata="results/{a_or_b}/metadata.tsv",
        sequence_index=rules.index_sequences.output,
        config="results/{a_or_b}/{build_name}/{resolution}/subsample_config.yaml",
        referenced_files=lambda w: get_referenced_files(f"results/{w.a_or_b}/{w.build_name}/{w.resolution}/subsample_config.yaml"),
    output:
        sequences=build_dir + "/{a_or_b}/{build_name}/{resolution}/subsampled.fasta",
    log:
        "logs/subsample_{a_or_b}_{build_name}_{resolution}.txt",
    benchmark:
        "benchmarks/subsample_{a_or_b}_{build_name}_{resolution}.txt",
    params:
        strain_id=config["strain_id_field"],
    shell:
        r"""
        exec &> >(tee {log:q})

        augur subsample \
            --sequences {input.sequences} \
            --sequence-index {input.sequence_index} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id} \
            --config {input.config} \
            --output-sequences {output.sequences}
        """

rule combine_samples:
    input:
        subsamples=lambda w: (
            [rules.subsample.output.sequences]
            # potentially add sequences sampled to include maximum escape sequences
            + (
                [
                    f"{build_dir}/{w.a_or_b}/{w.build_name}/{w.resolution}/filtered_{antibody}_{scoretype}.fasta"
                    for antibody in config["f_dms_antibodies"]
                    for scoretype in ["total_escape", "max_escape"]
                ]
                if w.build_name in config["enrich_antibody_escape"]
                else []
            )
        ),
    output:
        sequences=build_dir + "/{a_or_b}/{build_name}/{resolution}/filtered.fasta",
    log:
        "logs/combine_samples_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/combine_samples_{a_or_b}_{build_name}_{resolution}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        cat {input.subsamples} | seqkit rmdup > {output}
        """


rule filter_for_f_antibody_escape:
    """
    Do the quality filtering applied to each sequence set before subsampling
    """
    input:
        sequences="results/{a_or_b}/sequences.fasta",
        metadata="results/{a_or_b}/metadata.tsv",
        exclude=config["exclude"],
    output:
        sequences=build_dir + "/{a_or_b}/{build_name}/{resolution}/pre_subsample/filtered_for_alignment.fasta",
    log:
        "logs/filter_for_f_antibody_escape_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/filter_for_f_antibody_escape_{a_or_b}_{build_name}_{resolution}.txt"
    params:
        min_coverage=lambda w: f'{w.build_name.split("-")[0]}_coverage>{config["filter_for_f_antibody_escape"]["min_coverage"][w.build_name]}',
        strain_id=config["strain_id_field"],
        min_date=lambda w: config["filter_for_f_antibody_escape"]["resolutions"][w.resolution]["min_date"],
    shell:
        r"""
        exec &> >(tee {log:q})

        augur filter \
            --sequences {input.sequences} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id} \
            --exclude {input.exclude} \
            --exclude-where 'qc.overallStatus=bad' \
            --min-date {params.min_date} \
            --output {output.sequences} \
            --query '({params.min_coverage}) & missing_data<1000'
        """


rule align_pre_subsample_sequences:
    """
    Aligning all pre-subsampled quality-filtered sequences
    """
    input:
        sequences=rules.filter_for_f_antibody_escape.output.sequences,
        dataset=rules.get_nextclade_dataset.output.dataset,
    output:
        alignment=build_dir + "/{a_or_b}/{build_name}/{resolution}/pre_subsample/sequences.aligned.fasta",
        translations=directory(build_dir + "/{a_or_b}/{build_name}/{resolution}/pre_subsample/translations"),
        translations_done=build_dir + "/{a_or_b}/{build_name}/{resolution}/pre_subsample/translations.done",
    params:
        # only F translations are needed to score antibody escape
        genes="F",
    threads: 8
    log:
        "logs/align_pre_subsample_sequences_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/align_pre_subsample_sequences_{a_or_b}_{build_name}_{resolution}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        nextclade3 run -j {threads}\
            {input.sequences} \
            -D {input.dataset} \
            --output-fasta {output.alignment} \
            --cds-selection {params.genes} \
            --output-translations "{output.translations}/{{cds}}.fasta" && touch {output.translations_done}
        """


rule score_pre_subsample_f_proteins:
    """
    Computing F protein DMS scores for pre-subsampled sequences
    """
    input:
        translations_done=rules.align_pre_subsample_sequences.output.translations_done,
        dms_scores=config["f_dms_data"],
    output:
        scores=build_dir + "/{a_or_b}/{build_name}/{resolution}/pre_subsample/f_protein_scores.tsv",
    log:
        "logs/score_pre_subsample_f_proteins_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/score_pre_subsample_f_proteins_{a_or_b}_{build_name}_{resolution}.txt"
    params:
        f_sequences=lambda w: build_dir + f"/{w.a_or_b}/{w.build_name}/{w.resolution}/pre_subsample/translations/F.fasta",
        dms_antibodies=lambda w: " ".join(shlex.quote(ab) for ab in config["f_dms_antibodies"]),
        only_positive_escape=config["dms_only_positive_escape"],
    shell:
        r"""
        exec &> >(tee {log:q})

        python scripts/score_f_sequences.py fasta \
            --sequences {params.f_sequences} \
            --dms-scores {input.dms_scores} \
            --output {output.scores} \
            --dms-antibodies {params.dms_antibodies} \
            --only-positive-escape {params.only_positive_escape}
        """


rule add_f_scores_to_pre_subsample_metadata:
    """
    Adding F protein scores to pre-subsampled metadata
    """
    input:
        original_metadata="results/{a_or_b}/metadata.tsv",
        f_scores=rules.score_pre_subsample_f_proteins.output.scores,
    output:
        enhanced_metadata=build_dir + "/{a_or_b}/{build_name}/{resolution}/pre_subsample/metadata_with_scores.tsv",
    log:
        "logs/add_f_scores_to_pre_subsample_metadata_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/add_f_scores_to_pre_subsample_metadata_{a_or_b}_{build_name}_{resolution}.txt"
    params:
        strain_id=config["strain_id_field"],
    shell:
        r"""
        exec &> >(tee {log:q})

        python scripts/merge_f_scores.py \
            --metadata {input.original_metadata} \
            --scores {input.f_scores} \
            --output {output.enhanced_metadata} \
            --strain-id-field {params.strain_id}
        """


rule enrich_antibody_escape:
    """
    Get sequences with high antibody escape to add to tree via custom filtering rule.
    """
    wildcard_constraints:
        antibody="|".join(re.escape(antibody) for antibody in config["f_dms_antibodies"]),
        scoretype="total_escape|max_escape",
    input:
        sequences="results/{a_or_b}/sequences.fasta",
        metadata=rules.add_f_scores_to_pre_subsample_metadata.output.enhanced_metadata,
    output:
        sequences=build_dir + "/{a_or_b}/{build_name}/{resolution}/filtered_{antibody}_{scoretype}.fasta"
    log:
        "logs/enrich_antibody_escape_{a_or_b}_{build_name}_{resolution}_{antibody}_{scoretype}.txt"
    benchmark:
        "benchmarks/enrich_antibody_escape_{a_or_b}_{build_name}_{resolution}_{antibody}_{scoretype}.txt"
    params:
        strain_id=config["strain_id_field"],
        escape_col=lambda w: f"{w.antibody}_{w.scoretype}",
        nseqs=lambda w: config["enrich_antibody_escape"][w.build_name]["nseqs_per_antibody_scoretype"],
        group_by=lambda w: " ".join(shlex.quote(g) for g in config["enrich_antibody_escape"][w.build_name]["group_by"]),
        max_identical_f_prot_muts=lambda w: config["enrich_antibody_escape"][w.build_name]["max_identical_f_prot_muts"],
        max_identical_max_escape_mut=lambda w: config["enrich_antibody_escape"][w.build_name]["max_identical_max_escape_mut"],
    shell:
        r"""
        exec &> >(tee {log:q})

        python scripts/enrich_antibody_escape.py \
            --input-sequences {input.sequences} \
            --metadata {input.metadata} \
            --output-sequences {output.sequences} \
            --strain-id {params.strain_id} \
            --escape-col {params.escape_col} \
            --nseqs {params.nseqs} \
            --group-by {params.group_by} \
            --max-identical-f-prot-muts {params.max_identical_f_prot_muts} \
            --max-identical-max-escape-mut {params.max_identical_max_escape_mut}
        """


rule genome_align:
    """
    Aligning sequences to the reference and translating CDSs with Nextclade
    """
    input:
        sequences=rules.combine_samples.output.sequences,
        dataset=rules.get_nextclade_dataset.output.dataset,
    output:
        alignment=build_dir + "/{a_or_b}/{build_name}/{resolution}/sequences.aligned.fasta",
        translations=directory(build_dir + "/{a_or_b}/{build_name}/{resolution}/translations"),
    params:
        genes=lambda w: ",".join(get_cds(w.build_name)),
    threads: 4
    log:
        "logs/genome_align_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/genome_align_{a_or_b}_{build_name}_{resolution}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        nextclade3 run -j {threads}\
            {input.sequences} \
            -D {input.dataset} \
            --output-fasta {output.alignment} \
            --cds-selection {params.genes:q} \
            --output-translations "{output.translations}/{{cds}}.fasta"
        """


# cut out the G-Gene for alignment refinement
rule cut:
    input:
        oldalignment=rules.genome_align.output.alignment,
        dataset=rules.get_nextclade_dataset.output.dataset,
    output:
        slicedalignment=build_dir
        + "/{a_or_b}/{build_name}/{resolution}/{gene}_slicedalignment.fasta",
    log:
        "logs/cut_{a_or_b}_{build_name}_{resolution}_{gene}.txt"
    benchmark:
        "benchmarks/cut_{a_or_b}_{build_name}_{resolution}_{gene}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        python scripts/cut.py \
            --oldalignment {input.oldalignment} \
            --slicedalignment {output.slicedalignment} \
            --nextclade-dataset {input.dataset} \
            --gene {wildcards.gene}
        """


# align the G gene with mafft
rule realign:
    input:
        slicedalignment=rules.cut.output.slicedalignment,
        dataset=rules.gene_dataset.output.dataset,
    output:
        realigned=build_dir + "/{a_or_b}/{build_name}/{resolution}/{gene}_aligned.fasta",
    log:
        "logs/realign_{a_or_b}_{build_name}_{resolution}_{gene}.txt"
    benchmark:
        "benchmarks/realign_{a_or_b}_{build_name}_{resolution}_{gene}.txt"
    threads: 2
    shell:
        r"""
        exec &> >(tee {log:q})

        augur align --nthreads {threads} \
            --sequences {input.slicedalignment} \
            --nextclade-dataset {input.dataset} \
            --remove-reference \
            --output {output.realigned}
        """


rule hybrid_align:
    input:
        original=rules.genome_align.output.alignment,
        G_alignment=build_dir + "/{a_or_b}/{build_name}/{resolution}/G_aligned.fasta",
        dataset=rules.get_nextclade_dataset.output.dataset,
    output:
        hybrid_alignment=build_dir
        + "/{a_or_b}/{build_name}/{resolution}/hybrid_alignment.fasta",
    log:
        "logs/hybrid_align_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/hybrid_align_{a_or_b}_{build_name}_{resolution}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        python scripts/align_for_tree.py \
            --realign {input.G_alignment} \
            --original {input.original} \
            --nextclade-dataset {input.dataset} \
            --gene G \
            --output {output.hybrid_alignment}
        """


def get_alignment(w):
    if w.build_name == "genome":
        return rules.hybrid_align.output.hybrid_alignment
    else:
        gene = get_build_gene(w.build_name)
        return (
            build_dir
            + f"/{w.a_or_b}/{w.build_name}/{w.resolution}/{gene}_aligned.fasta"
        )


def get_dataset(w):
    """Nextclade dataset matching the coordinates of the build's alignment."""
    if w.build_name == "genome":
        return build_dir + f"/{w.a_or_b}/nextclade_dataset"
    else:
        gene = get_build_gene(w.build_name)
        return build_dir + f"/{w.a_or_b}/{gene}_dataset"


rule tree:
    """
    Building tree
    """
    input:
        alignment=get_alignment,
    output:
        tree=build_dir + "/{a_or_b}/{build_name}/{resolution}/tree_raw.nwk",
    log:
        "logs/tree_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/tree_{a_or_b}_{build_name}_{resolution}.txt"
    threads: 2
    shell:
        r"""
        exec &> >(tee {log:q})

        augur tree \
            --alignment {input.alignment} \
            --output {output.tree} \
            --tree-builder-args '-ninit 10 -n 4 -czb' \
            --nthreads {threads}
        """


def _get_clock_rate_arg(wildcards):
    """
    Fix the clock rate of builds that config.refine.clock_rates sets a rate for.

    The single-gene builds have too little temporal signal to estimate a rate
    at the shorter resolutions, so they all use the rate of their all-time
    build. Builds without a configured rate estimate their own.
    """
    rates = config["refine"].get("clock_rates", {}).get(wildcards.build_name)
    if not rates:
        return ""
    return f"--clock-rate {rates[wildcards.a_or_b]}"


rule refine:
    """
    Refining tree with TreeTime
      - estimate timetree
      - use {params.coalescent} coalescent timescale
      - fix the clock rate of the builds config.refine.clock_rates lists
      - remove tips that deviate from the molecular clock
      - export the fitted substitution model for rule ancestral
    """
    input:
        tree=rules.tree.output.tree,
        alignment=get_alignment,
        metadata="results/{a_or_b}/metadata.tsv",
    output:
        tree=build_dir + "/{a_or_b}/{build_name}/{resolution}/tree.nwk",
        node_data=build_dir + "/{a_or_b}/{build_name}/{resolution}/branch_lengths.json",
        model=build_dir + "/{a_or_b}/{build_name}/{resolution}/substitution_model.json",
    log:
        "logs/refine_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/refine_{a_or_b}_{build_name}_{resolution}.txt"
    params:
        coalescent=config["refine"]["coalescent"],
        clock_filter_iqd=config["refine"]["clock_filter_iqd"],
        confidence="--confidence" if config["refine"]["confidence"] else "",
        strain_id=config["strain_id_field"],
        divergence_units=config["refine"]["divergence_units"],
        clock_rate=_get_clock_rate_arg,
    threads: 4
    shell:
        r"""
        exec &> >(tee {log:q})

        treetime1 timetree \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id} \
            --date-column date \
            --coalescent {params.coalescent} \
            {params.confidence} \
            {params.clock_rate} \
            --clock-filter {params.clock_filter_iqd} \
            --prune-filtered-tips \
            --divergence-units {params.divergence_units} \
            --output-tree-nwk {output.tree} \
            --output-node-data {output.node_data} \
            --output-model {output.model} \
            --jobs {threads} \
            --verbosity info \
            --no-progress
        """


def _get_build_distance_map_config(wildcards):
    build_gene = config["cds_distance_map"][wildcards.build_name]
    distance_config = distance_map_config[
        (distance_map_config["a_or_b"] == wildcards.a_or_b)
        & (distance_map_config["build_name"] == build_gene)
        & (distance_map_config["resolution"] == wildcards.resolution)
    ]
    if distance_config.shape[0] > 0:
        return distance_config
    else:
        return None

def _get_distance_comparisons_by_lineage_and_segment(wildcards):
    config = _get_build_distance_map_config(wildcards)
    return " ".join(config.loc[:, "compare_to"].values)


def _get_distance_attributes_by_lineage_and_segment(wildcards):
    config = _get_build_distance_map_config(wildcards)
    return " ".join(config.loc[:, "attribute"].values)


def _get_distance_maps_by_lineage_and_segment(wildcards):
    distance_config = _get_build_distance_map_config(wildcards)
    if wildcards.build_name != "G":
        build_gene = config["cds_distance_map"][wildcards.build_name]
        return [
            f"config/distance_maps/{build_gene}/{distance_map}.json"
            for distance_map in distance_config.loc[:, "distance_map"].values
        ]
    else:
        return ""


rule distances:
    input:
        tree=rules.refine.output.tree,
        distance_maps = _get_distance_maps_by_lineage_and_segment,
        translations=build_dir + "/{a_or_b}/{build_name}/{resolution}/ancestral_translations",
    output:
        distances= build_dir + "/{a_or_b}/{build_name}/{resolution}/distances.json"
    params:
        genes=lambda w: config["cds_distance_map"][w.build_name],
        alignments=lambda w, input: f"{input.translations}/{config['cds_distance_map'][w.build_name]}_withInternalNodes.fasta",
        comparisons=_get_distance_comparisons_by_lineage_and_segment,
        attribute_names=_get_distance_attributes_by_lineage_and_segment,
    log:
        "logs/distances_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/distances_{a_or_b}_{build_name}_{resolution}.txt"
    resources:
        mem_mb=8000,
        time="00:30:00",
    shell:
        r"""
        exec &> >(tee {log:q})

        augur distance \
            --alignment {params.alignments} \
            --tree {input.tree} \
            --gene-names {params.genes} \
            --compare-to {params.comparisons} \
            --attribute-name {params.attribute_names} \
            --map {input.distance_maps} \
            --output {output.distances}
        """


rule ancestral:
    """
    Reconstructing ancestral sequences and mutations with TreeTime
      - reusing the substitution model fitted by rule refine
      - reconstructing amino acid sequences from Nextclade translations
      - reporting mutations relative to the dataset reference
    """
    input:
        tree=rules.refine.output.tree,
        alignment=get_alignment,
        translations=rules.genome_align.output.translations,
        dataset=get_dataset,
        model=rules.refine.output.model,
    output:
        node_data=build_dir + "/{a_or_b}/{build_name}/{resolution}/muts.json",
        translations=directory(build_dir + "/{a_or_b}/{build_name}/{resolution}/ancestral_translations"),
        root_node_data=temp(build_dir + "/{a_or_b}/{build_name}/{resolution}/muts_relative_to_root.json"),
    params:
        method=config["ancestral"]["method"],
        genes=lambda w: get_cds(w.build_name),
    threads: 4
    log:
        "logs/ancestral_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/ancestral_{a_or_b}_{build_name}_{resolution}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        treetime1 ancestral \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --annotation {input.dataset}/genome_annotation.gff3 \
            --cds-selection {params.genes:q} \
            --model-file {input.model} \
            --branch-length-unit years \
            --translations "{input.translations}/{{cds}}.fasta" \
            --allow-missing-sequences \
            --method-anc {params.method} \
            --output-translations "{output.translations}/{{cds}}_withInternalNodes.fasta" \
            --output-node-data {output.root_node_data} \
            --jobs {threads} \
            --verbosity info \
            --no-progress

        python scripts/set_root_to_reference.py \
            --node-data {output.root_node_data} \
            --tree {input.tree} \
            --nextclade-dataset {input.dataset} \
            --output {output.node_data}
        """


rule compute_f_scores_node_data:
    """
    Computing F protein antibody escape scores for all tree nodes
    """
    input:
        tree_newick=rules.refine.output.tree,
        aa_muts=rules.ancestral.output.node_data,
        f_scores=config["f_dms_data"],
    output:
        f_scores_node_data=build_dir + "/{a_or_b}/{build_name}/{resolution}/f_scores.json"
    params:
        gene="F",
        f_antibodies=lambda w: " ".join(shlex.quote(ab) for ab in config["f_dms_antibodies"]),
        only_positive_escape=config["dms_only_positive_escape"],
    log:
        "logs/compute_f_scores_node_data_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/compute_f_scores_node_data_{a_or_b}_{build_name}_{resolution}.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        python scripts/score_f_sequences.py tree \
            --tree-newick {input.tree_newick} \
            --aa-muts {input.aa_muts} \
            --gene {params.gene} \
            --dms-scores {input.f_scores} \
            --dms-antibodies {params.f_antibodies} \
            --only-positive-escape {params.only_positive_escape} \
            --output {output.f_scores_node_data}
        """


rule traits:
    input:
        tree=rules.refine.output.tree,
        metadata="results/{a_or_b}/metadata.tsv",
    output:
        node_data=build_dir + "/{a_or_b}/{build_name}/{resolution}/traits.json",
    log:
        "logs/traits_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/traits_{a_or_b}_{build_name}_{resolution}.txt"
    params:
        columns=config["traits"]["columns"],
        strain_id=config["strain_id_field"],
    shell:
        r"""
        exec &> >(tee {log:q})

        augur traits \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id} \
            --output {output.node_data} \
            --columns {params.columns} \
            --confidence
        """

rule frequencies:
    input:
        tree = rules.refine.output.tree,
        metadata = "results/{a_or_b}/metadata.tsv"
    output:
        frequencies = build_dir + "/{a_or_b}/{build_name}/{resolution}/frequencies.json"
    log:
        "logs/frequencies_{a_or_b}_{build_name}_{resolution}.txt"
    benchmark:
        "benchmarks/frequencies_{a_or_b}_{build_name}_{resolution}.txt"
    params:
        min_date_arg = lambda w: f"--min-date {config['frequencies']['resolutions'][w.resolution]['min_date']}",
    shell:
        r"""
        exec &> >(tee {log:q})

        augur frequencies \
            --tree {input.tree} \
            --method kde \
            --metadata-id-columns accession \
            {params.min_date_arg} \
            --metadata {input.metadata} \
            --output {output.frequencies}
        """
