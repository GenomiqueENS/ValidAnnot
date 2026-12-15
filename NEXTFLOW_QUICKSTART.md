# ValidAnnot - Nextflow Quickstart

Short procedure to run the Nextflow workflow.
See `NEXTFLOW_WORKFLOW.md` for full details (processes, parameters, troubleshooting).

Containers (`-profile docker` or `-profile singularity`) are the most portable option.

1. Prepare the input TSV (macaque example):
```tsv
organism	ensembl_version	type	chronly	filenb
Macaca_fascicularis	116	generic	y	1
```
2. Save it, for example as `input/organisms_macaque.tsv`.
3. Run from `/tmp` (avoids file-lock problems on network filesystems):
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
4. After an interruption, rerun the same command with `-resume`.
4b. Docker variant (Python dependencies embedded):
```bash
docker build -t validannot-nextflow:py3 -f /path/to/nextflow/container/Dockerfile /path/to/nextflow/container

NXF_HOME=/tmp/validannot_nxf_home nextflow run /path/to/nextflow/main.nf \
  -profile docker \
  -w /tmp/validannot_nxf_work \
  --samples_tsv /path/to/input/organisms_macaque.tsv \
  --outdir /path/to/results_nxf_macaque \
  --scripts_dir /path/to/nextflow \
  --python python3 \
  --biomart_engine http
```
5. Quick check of the outputs:
```bash
find /path/to/results_nxf_macaque -maxdepth 3 -type f | sort
```
6. Reports and annotation summary (under the output directory):
- `nf-reports/report.html`
- `nf-reports/timeline.html`
- `nf-reports/trace.txt`
- `reports/annotation_summary_Macaca_fascicularis_ens116.txt`
- `reports/annotation_summary_Macaca_fascicularis_ens116.json`
