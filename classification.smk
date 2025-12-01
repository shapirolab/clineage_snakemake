# classification steps of pipeline
#   Metaphlan3 
#   --------
#   Kraken2
#   Bracken


################################################################################
######## METAPHLAN3 CLASSIFICATION #############################################
################################################################################
rule build_metaphlan3_database:
    output: 
        join(config['metaphlan3']['database_dir'], config['metaphlan3']['database_version'] + ".tar")
    params: 
        database_version = config['metaphlan3']['database_version'],
        db_outdir = config['metaphlan3']['database_dir']
    singularity: "docker://quay.io/biocontainers/metaphlan:3.0.14--pyhb7b1952_0"
    shell: """
        metaphlan --install --index {params.database_version} --bowtie2db {params.db_outdir}
        cat {params.database_version} > {params.db_outdir}/mpa_latest
    """

rule metaphlan3:
    input:
        r1 = rules.trim_galore.output[0],
        r2 = rules.trim_galore.output[1],
        db = join(config['metaphlan3']['database_dir'], config['metaphlan3']['database_version'] + ".tar")
    output:
        join(outdir, "04_classification/metaphlan3/results/{sample}.txt")
    params:
        bowtie2out = join(outdir, "04_classification/metaphlan3/bowtie2files", "{sample}.out"),
        bowtie2out_folder = join(outdir, '04_classification/metaphlan3/bowtie2files/bowtie2files'),
        db_dir = config['metaphlan3']['database_dir']
    threads: 4
    resources: 
        mem = 16, 
        time = 24
    singularity: "docker://quay.io/biocontainers/metaphlan:3.0.14--pyhb7b1952_0"
    benchmark: join("/biom_data/metagenomic_pipeline_v2/new_samples_20220418/benchmark", "04_classification/metaphlan_{sample}.tsv")
    shell: """
        # need to remove bowtie2 outfile if it exists already
        rm -f {params.bowtie2out}
        # create directory if it doesnt exist
        mkdir -p {params.bowtie2out_folder}

        metaphlan {input.r1},{input.r2} --nproc {threads} --input_type fastq \
            --bowtie2db {params.db_dir} --bowtie2out {params.bowtie2out} -o {output}
    """

rule merge_tables:
    input:
        expand(join(outdir, "04_classification/metaphlan3/results/{sample}.txt"), sample=sample_list)
    output:
        t1 = join(outdir, "04_classification/metaphlan3/merged_abundance_table.txt"),
    params:
        results_dir = join(outdir, "04_classification/metaphlan3/results")
    singularity: "docker://quay.io/biocontainers/metaphlan:3.0.14--pyhb7b1952_0"
    shell: """  
        merge_metaphlan_tables.py  {params.results_dir}/*.txt > {output.t1}
    """

rule merge_tables_species:
    input:
        t1 = join(outdir, "04_classification/metaphlan3/merged_abundance_table.txt"),
    output:
        t2 = join(outdir, "04_classification/metaphlan3/merged_abundance_table_species.txt"),
    shell: """  
        grep -E "s__|clade" {input.t1} | sed 's/^.*s__//g' | cut -f2 --complement | sed -e 's/clade_name/species/g' > {output.t2}
    """

################################################################################
######## KRAKEN2 CLASSIFICATION ################################################
################################################################################
# add bracken to extra files if running it
extra_run_list =[]
if config['kraken2']['run_bracken']:
    extra_run_list.append('bracken')
    extra_run_list.append('krakenonly_processed')
    downstream_processing_input = expand(join(outdir, "04_classification/kraken2/classification/{sample}.krak_bracken_species.report"), sample=sample_list)
else:
    downstream_processing_input = expand(join(outdir, "04_classification/kraken2/classification/{sample}.krak.report"), sample=sample_list)


rule create_taxonomy_array:
    input:
        join(config['kraken2']['database_dir'], 'taxo.k2d')
    output:
        join(config['kraken2']['database_dir'], 'taxonomy_array.tsv')
    params: 
        db = config['kraken2']['database_dir'],
        improve_taxonomy_script = join(workflow.basedir, 'kraken2_scripts', 'improve_taxonomy.py')
    singularity: 'library://doronzor/metagenomics/anytree:latest'
    shell: """
        python {params.improve_taxonomy_script} {params.db}
    """

# copy over scripts and taxonomy_array
# so that the R script works properly
# darn you, singularity for making me do this dumb thing
rule copy_files_processing:
    input: 
        tax_array = join(config['kraken2']['database_dir'], 'taxonomy_array.tsv')
    output:
        join(outdir, '04_classification/kraken2/taxonomy_array.tsv'),
        join(outdir, '04_classification/kraken2/scripts/post_classification_workflow.R')
    params:
        scriptdir = join(workflow.basedir, 'kraken2_scripts'),
        outdir = join(outdir, '04_classification/kraken2/')
    shell: """
    cp -r {params.scriptdir}/* {params.outdir}/scripts
    cp {input.tax_array} {params.outdir}
    """

rule kraken:
    input:
        r1 = rules.trim_galore.output[0],
        r2 = rules.trim_galore.output[1],
    output:
        krak = join(outdir, "04_classification/kraken2/classification/{sample}.krak"),
        krak_report = join(outdir, "04_classification/kraken2/classification/{sample}.krak.report")
    params:
        db = config['kraken2']['database_dir'],
        paired_string = '--paired',
        confidence_threshold = config['kraken2']['confidence_threshold']
    threads: 4
    resources:
        mem=16,
        time=6
    singularity: "docker://quay.io/biocontainers/kraken2:2.1.2--pl5262h7d875b9_0"
    benchmark: join("/biom_data/metagenomic_pipeline_v2/new_samples_20220418/benchmark", "04_classification/kraken2_{sample}.tsv")
    shell: """
        time kraken2 --db {params.db} --threads {threads} --output {output.krak} \
        --report {output.krak_report} {params.paired_string} {input.r1} {input.r2} \
        --confidence {params.confidence_threshold} --use-names
        """

rule bracken:
    input:
        krak_report = join(outdir, "04_classification/kraken2/classification/{sample}.krak.report"),
        krak = join(outdir, "04_classification/kraken2/classification/{sample}.krak")
    output:
        join(outdir, "04_classification/kraken2/classification/{sample}.krak_bracken_species.report"),
    params:
        db = config['kraken2']['database_dir'],
        readlen = config['kraken2']['readlen'],
        level = config['kraken2']['taxonomic_level'],
        threshold = 10,
        outspec = join(outdir, "04_classification/kraken2/classification/{sample}.krak.report.bracken"),
    threads: 1
    benchmark: join("/biom_data/metagenomic_pipeline_v2/new_samples_20220418/benchmark", "04_classification/bracken2_{sample}.tsv")
    resources:
        mem = 16,
        time = 1
    singularity: "docker://quay.io/biocontainers/bracken:2.6.1--py38hed8969a_0"
    shell: """
        bracken -d {params.db} -i {input.krak_report} -o {params.outspec} -r {params.readlen} \
        -l {params.level} -t {params.threshold}
        """

rule downstream_processing_bracken:
    input:
        expand(join(outdir, "04_classification/kraken2/classification/{sample}.krak_bracken_species.report"), sample=sample_list),
        tax_array = join(outdir, '04_classification/kraken2/taxonomy_array.tsv'),
        script_test = join(outdir, '04_classification/kraken2/scripts/post_classification_workflow.R')
    params:
        sample_reads = config["sample_table"],
        sample_groups = config['kraken2']["sample_groups_file"],
        workflow_outdir = outdir,
        result_dir = join(outdir, '04_classification/kraken2/processed_results_bracken'),
        use_bracken_report = config['kraken2']['run_bracken'],
        remove_chordata = config['kraken2']['remove_chordata']
    singularity: "shub://bhattlab/kraken2_classification:kraken2_processing"
    output:
        join(outdir, '04_classification/kraken2/processed_results_bracken/plots/classified_taxonomy_barplot_species.pdf')
    script:
        '../kraken2_scripts/post_classification_workflow.R'

rule downstream_processing_krakenonly:
    input:
        downstream_processing_input,
        tax_array = join(outdir, '04_classification/kraken2/taxonomy_array.tsv'),
        script_test = join(outdir, '04_classification/kraken2/scripts/post_classification_workflow.R')
    params:
        sample_reads = config["sample_table"],
        sample_groups = config['kraken2']["sample_groups_file"],
        workflow_outdir = outdir,
        result_dir = join(outdir, '04_classification/kraken2/processed_results_krakenonly'),
        use_bracken_report = False,
        remove_chordata = config['kraken2']['remove_chordata']
    singularity: "shub://bhattlab/kraken2_classification:kraken2_processing"
    output:
        join(outdir, '04_classification/kraken2/processed_results_krakenonly/plots/classified_taxonomy_barplot_species.pdf')
    script:
        '../kraken2_scripts/post_classification_workflow.R'

# remove these copied files now
rule remove_files_processing:
    input: 
        rules.downstream_processing_bracken.output
    output:
        join(outdir, "04_classification/kraken2/kraken2_processing_completed.txt")
    params:
        workflow_outdir = outdir
    shell: """
    rm -rf {params.workflow_outdir}/scripts
    rm -f {params.workflow_outdir}/taxonomy_array.tsv
    touch {output}
    """
