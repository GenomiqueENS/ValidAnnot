# ValidAnnot container image

This image packages Python dependencies required by the Nextflow pipeline.

Included Python packages:
- biopython

BioMart access in this pipeline uses the `http` engine by default (`--biomart_engine http`), so `bioservices` is not required in the container image.

Build locally (recommended on restricted servers):

```bash
docker build --network=host --progress=plain --no-cache -t validannot-nextflow:py3 -f nextflow/container/Dockerfile nextflow/container
```

If your host does not require `--network=host`, you can use:

```bash
docker build -t validannot-nextflow:py3 -f nextflow/container/Dockerfile nextflow/container
```

Optional Singularity image build from Docker daemon image:

```bash
singularity build nextflow/container/validannot-nextflow_py3.sif docker-daemon://validannot-nextflow:py3
```
