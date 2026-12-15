#!/bin/bash
set -euo 'pipefail'
shopt -s 'nullglob'

export SNAKEMAKE_GOOGLEBATCH_PROJECT="canceropole-infra"
export GOOGLE_CLOUD_PROJECT="canceropole-infra"
export SNAKEMAKE_GOOGLEBATCH_REGION="europe-west9"

IN_CREDENTIALS="${HOME}/.config/gcloud/application_default_credentials.json"

docker run -it \
    -v "${IN_CREDENTIALS}":/config/gcloud/application_default_credentials.json:ro \
    -v "${PWD}/..:/home/t_dayris/Documents/Devs/tmp/tmp/bigr_pipelines_updated/" \
    -e GOOGLE_APPLICATION_CREDENTIALS=/config/gcloud/application_default_credentials.json \
    -e SNAKEMAKE_GOOGLEBATCH_PROJECT="${SNAKEMAKE_GOOGLEBATCH_PROJECT}" \
    -e GOOGLE_CLOUD_PROJECT="${GOOGLE_CLOUD_PROJECT}" \
    -e SNAKEMAKE_GOOGLEBATCH_REGION="${SNAKEMAKE_GOOGLEBATCH_REGION}" \
    snakemake-conda-apptainer:0.17-local \
    python3 /home/t_dayris/Documents/Devs/tmp/tmp/bigr_pipelines_updated/bigr_pipelines/run.py \
    -p local -c /home/t_dayris/Documents/Devs/tmp/tmp/bigr_pipelines_updated/bigr_pipelines/genomes_download/config/config.yaml
