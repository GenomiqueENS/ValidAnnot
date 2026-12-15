nextflow.enable.dsl = 2

def resolveScriptsDir() {
  def configured = params.scripts_dir ? params.scripts_dir.toString() : projectDir.toString()
  def configuredDir = new File(configured)
  def projectDirFile = new File(projectDir.toString())
  def sentinel = "retrieve_files_from_ensembl_nextflow.py"

  if (new File(configuredDir, sentinel).exists()) {
    return configuredDir.canonicalPath
  }

  if (new File(projectDirFile, sentinel).exists()) {
    log.warn "params.scripts_dir='${configured}' not found on this machine; fallback to projectDir='${projectDirFile.canonicalPath}'"
    return projectDirFile.canonicalPath
  }

  throw new IllegalArgumentException(
    "Cannot find '${sentinel}' in params.scripts_dir='${configured}' nor projectDir='${projectDirFile.canonicalPath}'. " +
    "Set --scripts_dir to a valid nextflow scripts directory."
  )
}

process RETRIEVE_ENSEMBL {
    tag "${organism}_ens${version}"
    errorStrategy { task.attempt <= task.maxRetries ? 'retry' : 'ignore' }
    maxRetries 3

    publishDir "${params.outdir}", mode: 'copy', saveAs: { filename ->
      filename.startsWith('results/') ? filename.substring('results/'.length()) : null
    }

    input:
    tuple val(organism), val(version), val(etype), val(chronly), val(filenb), path(retrieve_script)

    output:
    tuple val(organism), val(version), val(chronly), val(filenb),
          path("results/gff3/${organism}_ens${version}.gff.gz"),
          path("results/gtf/${organism}_ens${version}.gtf.gz"),
          path("results/dna_fasta/${organism}_ens${version}.fa.gz")

    script:
    """
    mkdir -p results/{gff3,gtf,dna_fasta,cdna_fasta,ncrna_fasta,biomart,log}

    ${params.python} "${retrieve_script}" \
      -o "${organism}" -e "${version}" -t "${etype}" -f all \
      --ftp-timeout ${params.ftp_timeout} \
      --output-root results \
      --log-file results/log/retrieve_${organism}_ens${version}.log -v
    """
}

process MODIFY_GFF {
    tag "${organism}_ens${version}"
  errorStrategy { task.attempt <= task.maxRetries ? 'retry' : 'ignore' }
  maxRetries 2

    publishDir "${params.outdir}", mode: 'copy', saveAs: { filename ->
      filename.startsWith('results/') ? filename.substring('results/'.length()) : null
    }

    input:
    tuple val(organism), val(version), val(chronly), val(filenb), path(raw_gff), path(raw_gtf), path(raw_dna), path(modify_script)

    output:
    tuple val(organism), val(version), val(chronly), val(filenb), path(raw_gff), path(raw_gtf), path(raw_dna), path("results/gff3/*${organism}_ens${version}_sgdb.gff")

    script:
    """
    mkdir -p results/gff3 results/log

    if [[ "${chronly}" == "y" ]]; then
      OUT_GFF="results/gff3/only_chr_${organism}_ens${version}_sgdb.gff"
    else
      OUT_GFF="results/gff3/${organism}_ens${version}_sgdb.gff"
    fi

    ${params.python} "${modify_script}" \
      -o "${organism}" -e "${version}" -c "${chronly}" \
      --input-gff "${raw_gff}" \
      --output-gff "\$OUT_GFF" \
      --log-file results/log/modify_gff_${organism}_ens${version}.log -v
    """
}

process SELECT_FASTA {
    tag "${organism}_ens${version}"
  errorStrategy { task.attempt <= task.maxRetries ? 'retry' : 'ignore' }
  maxRetries 2

    publishDir "${params.outdir}", mode: 'copy', saveAs: { filename ->
      filename.startsWith('results/') ? filename.substring('results/'.length()) : null
    }

    input:
    tuple val(organism), val(version), val(chronly), val(filenb), path(raw_gff), path(raw_gtf), path(raw_dna), path(sgdb_gff), path(select_fasta_script)

    output:
    tuple val(organism), val(version), path("results/dna_fasta/sgdb*${organism}_ens${version}.fa")

    script:
    """
    mkdir -p results/dna_fasta results/log

    if [[ "${chronly}" == "y" ]]; then
      OUT_FASTA="results/dna_fasta/sgdb_only_chr_${organism}_ens${version}.fa"
    else
      OUT_FASTA="results/dna_fasta/sgdb_${organism}_ens${version}.fa"
    fi

    ${params.python} "${select_fasta_script}" \
      -o "${organism}" -e "${version}" -c "${chronly}" \
      --input-gff "${sgdb_gff}" \
      --input-fasta "${raw_dna}" \
      --output-fasta "\$OUT_FASTA" \
      --log-file results/log/select_fasta_${organism}_ens${version}.log -v
    """
}

process SELECT_GTF {
    tag "${organism}_ens${version}"
  errorStrategy { task.attempt <= task.maxRetries ? 'retry' : 'ignore' }
  maxRetries 2

    publishDir "${params.outdir}", mode: 'copy', saveAs: { filename ->
      filename.startsWith('results/') ? filename.substring('results/'.length()) : null
    }

    input:
    tuple val(organism), val(version), val(chronly), val(filenb), path(raw_gff), path(raw_gtf), path(raw_dna), path(sgdb_gff), path(select_gtf_script)

    output:
    tuple val(organism), val(version), val(chronly), path(raw_gff), path(sgdb_gff), path(raw_gtf), path("results/gtf/sgdb*${organism}_ens${version}.gtf")

    script:
    """
    mkdir -p results/gtf results/log

    if [[ "${chronly}" == "y" ]]; then
      OUT_GTF="results/gtf/sgdb_only_chr_${organism}_ens${version}.gtf"
    else
      OUT_GTF="results/gtf/sgdb_${organism}_ens${version}.gtf"
    fi

    ${params.python} "${select_gtf_script}" \
      -o "${organism}" -e "${version}" -c "${chronly}" \
      --input-gff "${sgdb_gff}" \
      --input-gtf "${raw_gtf}" \
      --output-gtf "\$OUT_GTF" \
      --log-file results/log/select_gtf_${organism}_ens${version}.log -v
    """
}

process REPORT_ANNOTATION {
    tag "${organism}_ens${version}"
  errorStrategy { task.attempt <= task.maxRetries ? 'retry' : 'ignore' }
  maxRetries 2

    publishDir "${params.outdir}", mode: 'copy', saveAs: { filename ->
      filename.startsWith('results/') ? filename.substring('results/'.length()) : null
    }

    input:
    tuple val(organism), val(version), val(chronly), path(raw_gff), path(sgdb_gff), path(raw_gtf), path(sgdb_gtf), path(report_script)

    output:
    tuple val(organism), val(version), path("results/reports/annotation_summary_${organism}_ens${version}.txt"), path("results/reports/annotation_summary_${organism}_ens${version}.json")

    script:
    """
    mkdir -p results/reports

    ${params.python} "${report_script}" \
      --organism "${organism}" \
      --ensemblversion "${version}" \
      --chronly "${chronly}" \
      --raw-gff "${raw_gff}" \
      --filtered-gff "${sgdb_gff}" \
      --raw-gtf "${raw_gtf}" \
      --filtered-gtf "${sgdb_gtf}" \
      --output-txt "results/reports/annotation_summary_${organism}_ens${version}.txt" \
      --output-json "results/reports/annotation_summary_${organism}_ens${version}.json"
    """
}

process QUERY_BIOMART {
    tag "${organism}_ens${version}"
  errorStrategy { task.attempt <= task.maxRetries ? 'retry' : 'ignore' }
  maxRetries 4

    publishDir "${params.outdir}", mode: 'copy', saveAs: { filename ->
      filename.startsWith('results/') ? filename.substring('results/'.length()) : null
    }

    input:
    tuple val(organism), val(version), val(etype), val(chronly), val(filenb), path(biomart_script)

    output:
    tuple val(organism), val(version), path("results/biomart/*.tsv")

    script:
    """
    mkdir -p results/biomart results/log

    ${params.python} "${biomart_script}" \
      -o "${organism}" -e "${version}" -f "${filenb}" \
      --host "${params.biomart_host}" \
      --engine "${params.biomart_engine}" \
      --timeout ${params.biomart_timeout} \
      --output-root results/biomart \
      --log-file results/log/biomart_${organism}_ens${version}.log -v
    """
}

workflow {
  def scriptsDir = resolveScriptsDir()
  def retrieve_script = file("${scriptsDir}/retrieve_files_from_ensembl_nextflow.py")
  def modify_script = file("${scriptsDir}/modify_ensembl_gff_nextflow.py")
  def select_fasta_script = file("${scriptsDir}/select_ensembl_fasta_from_gffid_ensembl_nextflow.py")
  def select_gtf_script = file("${scriptsDir}/select_ensembl_gtfid_from_ensembl_gffid_nextflow.py")
  def report_script = file("${scriptsDir}/report_annotation_summary.py")
  def biomart_script = file("${scriptsDir}/query_ensembl_bioservices_nextflow.py")

  samples_ch = channel
    .fromPath(params.samples_tsv)
    .splitCsv(header: true, sep: '\t')
    .map { row ->
      tuple(
        row.organism as String,
        row.ensembl_version as String,
        (row.type ?: params.default_type) as String,
        (row.chronly ?: params.default_chronly) as String,
        (row.filenb ?: params.default_filenb) as String
      )
    }

    retrieve_in = samples_ch.map { organism, version, etype, chronly, filenb ->
      tuple(organism, version, etype, chronly, filenb, retrieve_script)
    }

    retrieved = RETRIEVE_ENSEMBL(retrieve_in)

    modify_in = retrieved.map { organism, version, chronly, filenb, raw_gff, raw_gtf, raw_dna ->
      tuple(organism, version, chronly, filenb, raw_gff, raw_gtf, raw_dna, modify_script)
    }

    modified = MODIFY_GFF(modify_in)

    select_fasta_in = modified.map { organism, version, chronly, filenb, raw_gff, raw_gtf, raw_dna, sgdb_gff ->
      tuple(organism, version, chronly, filenb, raw_gff, raw_gtf, raw_dna, sgdb_gff, select_fasta_script)
    }

    select_gtf_in = modified.map { organism, version, chronly, filenb, raw_gff, raw_gtf, raw_dna, sgdb_gff ->
      tuple(organism, version, chronly, filenb, raw_gff, raw_gtf, raw_dna, sgdb_gff, select_gtf_script)
    }

    SELECT_FASTA(select_fasta_in)
    selected_gtf = SELECT_GTF(select_gtf_in)

    biomart_in = samples_ch.map { organism, version, etype, chronly, filenb ->
      tuple(organism, version, etype, chronly, filenb, biomart_script)
    }

    report_in = selected_gtf.map { organism, version, chronly, raw_gff, sgdb_gff, raw_gtf, sgdb_gtf ->
      tuple(organism, version, chronly, raw_gff, sgdb_gff, raw_gtf, sgdb_gtf, report_script)
    }
    if (!params.skip_biomart) {
      QUERY_BIOMART(biomart_in)
    }
    REPORT_ANNOTATION(report_in)
}
