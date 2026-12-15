# ValidAnnot - Nextflow workflow

This document describes the ValidAnnot Nextflow workflow.
All Nextflow files are in the `nextflow/` directory.

## 1. Workflow files

- `main.nf`: DSL2 pipeline definition
- `nextflow.config`: default configuration (parameters, local execution, reports)

## 2. Pipeline input

The pipeline reads a TSV file with a header line (default `../validannot-nextflow-test/input/organisms.tsv`).

Columns:

- `organism` (required)
- `ensembl_version` (required)
- `type` (optional, default `generic`)
- `chronly` (optional, default `y`)
- `filenb` (optional, default `1`)

Minimal example:

```tsv
organism	ensembl_version	type	chronly	filenb
Macaca_fascicularis	116	generic	y	1
```

## 3. Processes

The workflow orchestrates 6 processes:

1. `RETRIEVE_ENSEMBL`
   - script: `retrieve_files_from_ensembl_nextflow.py`
   - role: download from Ensembl (gff3/gtf/dna/cdna/ncrna)

2. `MODIFY_GFF`
   - script: `modify_ensembl_gff_nextflow.py`
   - role: produce the SGDB-style GFF (`*_sgdb.gff`)

3. `SELECT_FASTA`
   - script: `select_ensembl_fasta_from_gffid_ensembl_nextflow.py`
   - role: extract FASTA sequences according to the SGDB GFF

4. `SELECT_GTF`
   - script: `select_ensembl_gtfid_from_ensembl_gffid_nextflow.py`
   - role: filter the GTF according to the SGDB GFF

5. `QUERY_BIOMART`
   - script: `query_ensembl_bioservices_nextflow.py`
   - role: BioMart annotation
   - recommended backend: `--biomart_engine http`
   - can be skipped with `--skip_biomart true`

6. `REPORT_ANNOTATION`
   - script: `report_annotation_summary.py`
   - role: quantitative GFF/GTF summary (text + JSON)

## 4. Parameters

Declared in `nextflow.config`:

- `samples_tsv` (default: `../validannot-nextflow-test/input/organisms.tsv`)
- `scripts_dir` (default: `.`)
- `outdir` (default: `../validannot-nextflow-test/results_nxf`)
- `python` (default: `python3`)
- `container_image` (default: `validannot-nextflow:py3`)
- `default_type` (default: `generic`)
- `default_chronly` (default: `y`)
- `default_filenb` (default: `1`)
- `biomart_host` (default: `www.ensembl.org`)
- `biomart_engine` (default: `http`)
- `biomart_timeout` (default: `180`)
- `ftp_timeout` (default: `120`)
- `skip_biomart` (default: `false`)

## 5. Running

### 5.0 Running on a server

Copy `launch.sh` and `launch.config` to the parent directory of `nextflow/`.
The script requires Nextflow and Docker on the server, plus the
`validannot-nextflow:py3` image. Give absolute paths for the work directory,
the input TSV and the results directory:

```bash
bash launch.sh /local/path/validannot-work /path/to/organisms.tsv /path/to/results
```

The work directory holds the Nextflow cache and `work/`; keep it to resume a
run by adding `-resume`. Choose a local directory that Docker can access to
avoid network-storage problems. Existing outputs and reports in the results
directory may be overwritten: use a new directory for a new test.
Extra Nextflow options can follow the three paths, for example
`--skip_biomart true`. If Nextflow is not in `PATH`, set `NEXTFLOW_BIN`.

### 5.0a Containers (recommended for portability)

Containers avoid Python environment differences (for example a missing `biopython`).

- the `standard` profile enables Docker by default
- `-profile docker` is not needed for a standard run
- the `validannot-nextflow:py3` image must exist on the machine (build it once)

Build the image:

```bash
docker build -t validannot-nextflow:py3 -f nextflow/container/Dockerfile nextflow/container
```

Run with Docker:

```bash
nextflow run main.nf --python python3
```

Run with Singularity (from the local Docker image):

```bash
singularity build nextflow/container/validannot-nextflow_py3.sif docker-daemon://validannot-nextflow:py3
nextflow run main.nf -profile singularity --container_image /absolute/path/to/nextflow/container/validannot-nextflow_py3.sif --python python3
```

Disable containers (use the host environment):

```bash
nextflow run main.nf -profile host
```

### 5.1 Preview (no execution)

```bash
cd /tmp
NXF_HOME=/tmp/validannot_nxf_home nextflow run /path/to/nextflow/main.nf \
  -preview \
  -w /tmp/validannot_nxf_work \
  --samples_tsv /path/to/input/organisms.tsv \
  --outdir /path/to/results_nxf \
  --python /usr/bin/python3 \
  --scripts_dir /path/to/nextflow \
  --biomart_engine http
```

### 5.2 Full run (macaque example)

```bash
cd /tmp
NXF_HOME=/tmp/validannot_nxf_home nextflow run /path/to/nextflow/main.nf \
  -w /tmp/validannot_nxf_work \
  --samples_tsv /path/to/input/organisms_macaque.tsv \
  --outdir /path/to/results_nxf_macaque \
  --python /usr/bin/python3 \
  --scripts_dir /path/to/nextflow \
  --biomart_engine http
```

### 5.3 Resuming after an error

Add `-resume` to the same command.

### 5.4 Handling failing species

Each step retries failed tasks up to its usual limit, then lets the other
species continue. Dependent steps do not run for a task without output;
parallel branches may already have produced partial files. The trace file
`nf-reports/trace.txt` shows the step and organism of failed attempts
(`FAILED`), including those that were retried. The pipeline exits with a
non-zero code if at least one task was ignored. Global configuration errors
can still stop the run.

## 6. Outputs

`publishDir` publishes into `outdir`:

- `gff3/`
- `gtf/`
- `dna_fasta/`
- `biomart/`
- `reports/` (GFF/GTF annotation summary)
- `nf-reports/` (timeline/report/trace/dag)

The `annotation_summary` report contains:

- the full list of kept and excluded sequence ids for the GFF and the GTF
- a classification of those ids (`chromosome`, `region`, `scaffold`) with a `rule` column
- an exploration of `transcript_id` metadata, for the GFF only
- the full list of kept features for the GFF and the GTF
- a transcript_id-aware reclassification in the GFF that moves gene-like elements carrying a `transcript_id` to transcript-like

For the GTF, ids and `transcript_id` values are not explored: `transcript_id`
is expected on non-gene features and must not inflate the transcript count.
Only the `transcript` feature is counted.

Example output files (macaque):

- `results_nxf_macaque/gff3/Macaca_fascicularis_ens116.gff.gz`
- `results_nxf_macaque/gff3/only_chr_Macaca_fascicularis_ens116_sgdb.gff`
- `results_nxf_macaque/gtf/Macaca_fascicularis_ens116.gtf.gz`
- `results_nxf_macaque/gtf/sgdb_only_chr_Macaca_fascicularis_ens116.gtf`
- `results_nxf_macaque/dna_fasta/Macaca_fascicularis_ens116.fa.gz`
- `results_nxf_macaque/dna_fasta/sgdb_only_chr_Macaca_fascicularis_ens116.fa`
- `results_nxf_macaque/biomart/mfascicularis_ens116.tsv`
- `results_nxf_macaque/reports/annotation_summary_Macaca_fascicularis_ens116.txt`
- `results_nxf_macaque/reports/annotation_summary_Macaca_fascicularis_ens116.json`

## 7. Troubleshooting

### 7.1 Nextflow lock error on a network filesystem

Symptom:

- `Can't open cache DB ... supports file locks`

Solution:

- launch from a local directory (for example `/tmp`)
- set a local `NXF_HOME` (for example `/tmp/validannot_nxf_home`)
- set `-w` to a local directory (for example `/tmp/validannot_nxf_work`)

### 7.2 FTP timeout during RETRIEVE_ENSEMBL

Symptom:

- `Retrieval failed: timed out`

Common causes:

- slow network or filtered FTP connections
- too many parallel FTP connections

Solutions:

- increase `--ftp_timeout` (for example `300`)
- keep a local cache/work directory (`/tmp`)
- the workflow already limits `RETRIEVE_ENSEMBL` to one FTP job at a time and retries automatically

For GFF3 and GTF files, the pipeline first looks for a name ending with the
requested release number. If none matches, it looks for a complete file of the
organism whose name contains a different number. It ignores known partial
variants (for example `chromosome` or `primary_assembly`), emits a warning and
stops if several candidates are possible. For example, Ensembl release 116
contains `Caenorhabditis_elegans.WBcel235.63.gff3.gz`. The output name keeps
`ens116`, the queried release directory, not the number in the remote file
name. Check the warning and the origin of the files before use.

### 7.3 Scripts not found at run time

Symptom:

- `can't open file ... retrieve_files_from_ensembl_nextflow.py`

Cause:

- `scripts_dir` points to the wrong directory (often the launch directory)

Solution:

- pass `--scripts_dir /absolute/path/to/nextflow`

Special case seen on a macOS network share:

- Python error `[Errno 57] Socket is not connected` on a `*_nextflow.py` script

Workarounds:

- rerun with `-resume` (completed steps are not replayed)
- prefer a local clone of the repository to run Nextflow, then publish results to the share
- the workflow copies the Python scripts into each work directory before running, to limit dependence on the share

### 7.4 Unstable BioMart with bioservices

Recommendation:

- use `--biomart_engine http` (default)
- keep `bioservices` only as a legacy fallback

## 8. Requirements

- Nextflow 24.10 or newer
- Python 3
- Python package `biopython`
- Python package `bioservices`, only with `--biomart_engine bioservices`

Recommended alternative:

- use `-profile docker` or `-profile singularity` with the image from `nextflow/container/Dockerfile` to embed the Python dependencies

Quick install:

```bash
python3 -m pip install biopython bioservices
```
