# assembly steps: using metaSPAdes with the read error correction step separate
# and then will default to uncorrected reads if that fails. 

# helper functions to build command for assembly so we can use singularity
def get_spades_reads_command(reads):
    if len(reads) == 3: #paired plus orphans
        return("-1 {0} -2 {1} -s {2}".format(reads[0], reads[1], reads[2]))
    elif len(reads) == 2: #paired
        return("-1 {0} -2 {1}".format(reads[0], reads[1]))
    elif len(reads) == 1: #single-ended
        return("-12 {0}".format(reads[0]))

################################################################################
######## SPADES ASSEMBLY #######################################################
################################################################################
rule spades_read_correction:
    input: rules.trim_galore.output
    output: join(outdir, "03_assembly/{sample}/corrected/corrected.yaml")
    singularity: "docker://quay.io/biocontainers/spades:3.15.3--h95f258a_1"
    params:
        timeout = config['spades']['read_correction_timeout'],
        outdir = join(outdir, "03_assembly/{sample}/"),
        reads_command = get_spades_reads_command(list(rules.trim_galore.output))
    threads: 4
    resources:
        time = lambda wildcards, attempt: 24 * attempt,
        mem = lambda wildcards, attempt: 150 * attempt
    shell: """
        timeout {params.timeout} spades.py \
        {params.reads_command} \
        --meta \
        --only-error-correction \
        -o {params.outdir} \
        -m {resources.mem} \
        -t {threads} || true

        # if it reaches timeout and output files are empty, simply use the 
        # uncorrected reads in the next step
        if [ ! -s {output} ]; then 
            echo ' !!!!!!! '
            echo 'SPADES READ ERROR CORRECTION TIMED OUT, PROCEEDING WITH UNCORRECTED READS'
            echo ' !!!!!!! '

            echo '- "left reads":' > {output}
            echo '  - "{input[0]}"' >> {output}
            echo '  "number": !!int "1"' >> {output}
            echo '  "orientation": "fr"' >> {output}
            echo '  "right reads":' >> {output}
            echo '  - "{input[1]}"' >> {output}
            echo '  "single reads":' >> {output}
            echo '  - "{input[2]}"' >> {output}
            echo '  "type": "paired-end"' >> {output}
        fi
    """

# set desired output based on the config file
if config['spades']['use_output'] == 'contigs':
    spades_output = 'contigs.fasta'
elif config['spades']['use_output'] == 'scaffolds': 
    spades_output = 'scaffolds.fasta'

rule assembly:
    input: rules.spades_read_correction.output
    output: join(outdir, "03_assembly/{sample}/", spades_output)
    singularity: "docker://quay.io/biocontainers/spades:3.15.3--h95f258a_1"
    params:
        outdir = join(outdir, "03_assembly/{sample}/")
    threads: 6
    resources:
        time = lambda wildcards, attempt: 24 * attempt,
        mem = lambda wildcards, attempt: 150 * attempt
    shell: """
        spades.py \
        --dataset {input} \
        --meta \
        --only-assembler \
        -o {params.outdir} \
        -m {resources.mem} \
        -t {threads}
    """

rule quast_spades:
    input:
        rules.assembly.output
    output:
        join(outdir, "03_assembly/{sample}/quast/report.tsv")
    singularity: "docker://quay.io/biocontainers/quast:5.0.2--py37pl5321hfecc14a_6"
    params:
        min_contig = config['quast_min_contig'],
        outdir = join(outdir, "03_assembly/{sample}/quast")
    threads: 1
    resources:
        mem=8,
        time=1
    shell: """
        export PYTHONIOENCODING=UTF-8
        export LANG=UTF-8
        metaquast.py \
        -o {params.outdir} \
        --threads {threads} \
        --min-contig {params.min_contig} \
        --max-ref-number 0 \
        {input}
        cp {params.outdir}/combined_reference/report.tsv {params.outdir} || true
        """

rule combine_spades_quast_reports_R:
    input:
        expand(join(outdir, "03_assembly/{sample}/quast/report.tsv"), sample=sample_list),
    output:
        join(outdir, "03_assembly/quast_report_merged.tsv")
    singularity: "docker://r-base"
    params:
        sample_names = sample_list,
        assembly_dir = join(outdir, "03_assembly/"),
        spades_output = config['spades']['use_output']
    script: "combine_quast_reports.R"

